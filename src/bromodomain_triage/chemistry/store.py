"""Compound registry: the single write point for curated structures.

:class:`CompoundRegistry` owns ``data/compounds.sqlite`` (same SQLite
discipline as the ledger; design decision #7). The single public entry
point through which every structure entering the project passes is
:meth:`CompoundRegistry.curate` (module-level convenience:
:func:`curate_structure`). It

1. validates alias/provenance fields (fail atomically listing every
   violation — spec: "Library provenance");
2. standardises the source form once (``standardise.standardise_structure``);
3. applies the stereo guard fail-closed: if the assigned-stereocentre
   count after the pipeline is below the count before, registration
   raises :class:`StereoLossError` naming the input and the counts and
   NOTHING is stored (spec: "Stereochemistry is never silently lost").
   The guard protects the *parent's* stereochemistry: "before" is counted
   on the pre-tautomerisation parent (after salt stripping and
   uncharging), so both counts describe the same retained species and a
   stripped counterion's stereocentres — legitimately removed by the
   spec-mandated salt stripping — never trip the guard (review finding
   D2);
4. in one atomic transaction writes the compound record (or reuses the
   existing one — a new source form for the same parent never creates a
   second compound), the alias row, and the advisory alert flags
   (``alerts.match_alerts``);
5. returns the parent's ``compound_id`` (RDKit default InChIKey).

Re-submitting an already-registered ``source_form`` is idempotent when
the provenance tuple ``(source_kind, library_or_catalogue, plate, well)``
matches a stored row (composite unique index, migration 0002 +
check inside the write transaction): it returns the existing
``compound_id`` without writing anything. The same source form arriving
with *different* provenance — e.g. an in-house plate/well submission
after a vendor registration of the identical string (review finding D1)
— is appended as a SECOND alias row for the same compound: aliases are
append-only provenance records and no provenance is ever discarded.
(``note`` is not part of the provenance identity; a resubmission
differing only in note stays idempotent on the first record — the newly
supplied note is not recorded, and when it differs from the stored one a
WARNING is logged naming the source form and both notes so the drop is
never silent, review finding G2.) If any
stored alias for the source form names a ``compound_id`` inconsistent
with the freshly computed standardisation (e.g. after an RDKit/medchem
bump), :class:`StandardisationDriftError` is raised naming both keys and
NOTHING is written (review finding D3) — drift must never silently
return a stale id.

Alerts are advisory only: this module exposes no deletion or exclusion
API (design decision #5), and ``compound.mol_weight`` is stored so
downstream capabilities can apply the "<300 Da" advisory rule.
"""

from __future__ import annotations

import logging
import sqlite3
import uuid
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from pathlib import Path

from rdkit.Chem import Descriptors

from .alerts import match_alerts
from .errors import (
    ChemistryError,
    RegistryValidationError,
    StandardisationDriftError,
    StereoLossError,
)
from .schema import (
    DEFAULT_REGISTRY_PATH,
    SCHEMA_VERSION,
    SOURCE_KINDS,
    _utcnow,
    connect,
)
from .standardise import stereo_counts, standardise_structure

_logger = logging.getLogger(__name__)

__all__ = [
    "CompoundRegistry",
    "curate_structure",
    "validate_alias",
]


def validate_alias(alias: Mapping[str, object]) -> list[str]:
    """Write-path validation for one alias/provenance record.

    Pure function returning human-readable violations (empty = valid),
    mirroring the ledger's ``validate_row`` convention. Rules (spec
    "Library provenance"; design decision #3): ``source_form``,
    ``source_kind`` and ``library_or_catalogue`` are mandatory; every
    alias needs a non-empty ``library_or_catalogue``; an ``in_house``
    alias additionally requires both ``plate`` and ``well``.
    """
    violations: list[str] = []
    source_form = alias.get("source_form")
    if not isinstance(source_form, str) or not source_form.strip():
        violations.append("source_form is required (non-empty string)")
    source_kind = alias.get("source_kind")
    if source_kind not in SOURCE_KINDS:
        violations.append(
            f"source_kind must be one of {SOURCE_KINDS}, got {source_kind!r}"
        )
    library = alias.get("library_or_catalogue")
    if not isinstance(library, str) or not library.strip():
        violations.append(
            "library_or_catalogue is required for every alias (non-empty string)"
        )
    if source_kind == "in_house":
        missing = [
            field
            for field in ("plate", "well")
            if not isinstance(alias.get(field), str) or not str(alias.get(field)).strip()
        ]
        if missing:
            violations.append(
                "in-house compounds require plate and well; missing: "
                + ", ".join(missing)
            )
    for field in ("plate", "well", "note"):
        value = alias.get(field)
        if value is not None and not isinstance(value, str):
            violations.append(f"{field} must be a string, got {value!r}")
    return violations


def _provenance_key(value: object) -> str:
    """Normalise one provenance field for the alias-identity comparison.

    The alias uniqueness index (migration 0002) uses ``IFNULL(x, '')``;
    this mirrors it: ``None`` maps to ``""`` so an omitted plate/well and
    an empty string identify the same provenance. ``note`` is deliberately
    not part of the provenance identity — re-submitting identical
    provenance with a new note stays idempotent.
    """
    return "" if value is None else str(value)


class CompoundRegistry:
    """Compound registry bound to an initialized SQLite file.

    Open with :func:`~.schema.init_db` first; the constructor raises
    :class:`ChemistryError` on a missing, unreadable, or un-migrated file
    (never a raw ``sqlite3`` error), exactly like the ledger. Usable as a
    context manager.
    """

    def __init__(self, path: str | Path = DEFAULT_REGISTRY_PATH) -> None:
        path = Path(path)
        if not path.exists():
            raise ChemistryError(
                f"compound registry {path} does not exist; call init_db(path) first"
            )
        self._path = path
        try:
            self._conn = connect(path)
        except sqlite3.Error as exc:
            raise ChemistryError(
                f"compound registry {path} is not a valid SQLite database"
                " (or is unreadable); call init_db(path) first"
            ) from exc
        try:
            applied = {
                row[0] for row in self._conn.execute("SELECT version FROM schema_migrations")
            }
        except sqlite3.Error as exc:
            self._conn.close()
            raise ChemistryError(
                f"compound registry {path} is not initialized; call init_db(path) first"
            ) from exc
        if SCHEMA_VERSION not in applied:
            self._conn.close()
            raise ChemistryError(
                f"compound registry {path} has unsupported schema version(s)"
                f" {sorted(applied)}; expected {SCHEMA_VERSION} — run the migration"
                " entry point init_db(path)"
            )

    # -- lifecycle ---------------------------------------------------------

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> CompoundRegistry:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    # -- writes ------------------------------------------------------------

    def curate(
        self,
        source_form: str,
        *,
        source_kind: str,
        library_or_catalogue: str,
        plate: str | None = None,
        well: str | None = None,
        note: str | None = None,
    ) -> str:
        """Standardise ``source_form`` and register it; return compound_id.

        The single write path for structures (design goal #1). Idempotent
        for re-submitted source forms with identical provenance; the same
        source form with different provenance is appended as a second
        alias row (append-only, D1); on the idempotent path a supplied
        ``note`` is not recorded (``note`` is outside the provenance
        identity, decision #3) and a WARNING is logged naming both notes
        whenever it differs from the stored one, so the drop is visible
        (G2); collapses salt/tautomer/protonation variants of one parent
        to one compound; fails closed on
        stereochemistry loss (guard compares the pre-tautomerisation
        parent, D2), on provenance violations, and on standardisation
        drift of an already-registered source form (D3); alert flags are
        advisory annotation, never a removal.
        """
        alias = {
            "source_form": source_form,
            "source_kind": source_kind,
            "library_or_catalogue": library_or_catalogue,
            "plate": plate,
            "well": well,
            "note": note,
        }
        violations = validate_alias(alias)
        if violations:
            raise RegistryValidationError(
                "curate rejected; nothing stored:\n"
                + "\n".join(f"- {v}" for v in violations)
            )

        # --- standardise exactly once, then the stereo guard (all before the
        # write transaction, so a failure here cannot leave anything stored)
        result = standardise_structure(source_form)
        # "Before" is the pre-tautomerisation parent (Cleanup → largest
        # fragment → uncharge): both counts describe the same retained
        # species, and a counterion's stereocentres removed by the
        # spec-mandated salt stripping do not count as a stereo loss (D2).
        before = stereo_counts(result.pre_tautomer_mol)
        after = stereo_counts(result.parent_mol)
        if after.assigned < before.assigned:
            raise StereoLossError(
                f"standardisation dropped assigned stereocentres for input"
                f" {source_form!r}: assigned before={before.assigned},"
                f" assigned after={after.assigned} (unassigned"
                f" before={before.unassigned}, after={after.unassigned});"
                " registration failed, nothing stored"
            )
        mol_weight = Descriptors.MolWt(result.parent_mol)
        alerts = match_alerts(result.parent_mol)

        with self._write_tx():
            existing = self._conn.execute(
                "SELECT compound_id, source_kind, library_or_catalogue,"
                " plate, well, note FROM alias WHERE source_form = ?",
                (source_form,),
            ).fetchall()
            if existing:
                # D3: a stored alias whose compound_id differs from the
                # freshly computed standardisation id means the pipeline
                # drifted (e.g. an RDKit/medchem bump changed the canonical
                # tautomer). Surface that loudly instead of returning an
                # id inconsistent with the current standardisation;
                # nothing is stored.
                stored_ids = {row["compound_id"] for row in existing}
                if stored_ids != {result.inchikey}:
                    raise StandardisationDriftError(
                        f"source form {source_form!r} is registered as"
                        f" compound {sorted(stored_ids)}, but the current"
                        f" standardisation yields {result.inchikey};"
                        " nothing stored"
                    )
                # D1 (design decision #3): the provenance identity is
                # (source_form, source_kind, library_or_catalogue, plate,
                # well). Re-submitting the identical provenance is
                # idempotent; the same source form with any provenance
                # field differing falls through and is appended as a
                # second alias row for the same compound.
                match = next(
                    (
                        row
                        for row in existing
                        if row["source_kind"] == source_kind
                        and row["library_or_catalogue"] == library_or_catalogue
                        and _provenance_key(row["plate"])
                        == _provenance_key(plate)
                        and _provenance_key(row["well"])
                        == _provenance_key(well)
                    ),
                    None,
                )
                if match is not None:
                    # G2 (design decision #3): ``note`` is deliberately
                    # outside the provenance identity, so a note supplied
                    # with an idempotent resubmission cannot be appended
                    # (it is outside the unique index too) and is NOT
                    # recorded — aliases are append-only and the first
                    # record stands. Make the drop visible instead of
                    # silent: when a supplied note differs from the stored
                    # one, log a WARNING naming the source form and both
                    # notes. Nothing supplied or the identical note means
                    # nothing was dropped, so no signal fires.
                    if note is not None and (note or "") != (match["note"] or ""):
                        _logger.warning(
                            "curate: source form %r is already registered with"
                            " identical provenance; the supplied note %r differs"
                            " from the stored note %r and is not recorded (note"
                            " is outside the alias provenance identity; aliases"
                            " are append-only — design decision #3)",
                            source_form,
                            note,
                            match["note"],
                        )
                    return result.inchikey
            self._conn.execute(
                "INSERT OR IGNORE INTO compound (compound_id, parent_smiles,"
                " mol_weight, stereo_assigned_before, stereo_unassigned_before,"
                " stereo_assigned_after, stereo_unassigned_after, registered_at)"
                " VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    result.inchikey,
                    result.parent_smiles,
                    mol_weight,
                    before.assigned,
                    before.unassigned,
                    after.assigned,
                    after.unassigned,
                    _utcnow(),
                ),
            )
            self._conn.execute(
                "INSERT INTO alias (id, compound_id, source_form, source_kind,"
                " library_or_catalogue, plate, well, note, registered_at)"
                " VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    uuid.uuid4().hex,
                    result.inchikey,
                    source_form,
                    source_kind,
                    library_or_catalogue,
                    plate,
                    well,
                    note,
                    _utcnow(),
                ),
            )
            for catalogue, filter_name in alerts:
                self._conn.execute(
                    "INSERT OR IGNORE INTO alert (compound_id, catalogue,"
                    " filter_name) VALUES (?, ?, ?)",
                    (result.inchikey, catalogue, filter_name),
                )
        return result.inchikey

    # -- reads -------------------------------------------------------------

    def get_compound(self, compound_id: str) -> dict[str, object] | None:
        row = self._conn.execute(
            "SELECT * FROM compound WHERE compound_id = ?", (compound_id,)
        ).fetchone()
        return dict(row) if row is not None else None

    def get_aliases(self, compound_id: str) -> list[dict[str, object]]:
        """All source-form aliases of a compound, in registration order."""
        rows = self._conn.execute(
            "SELECT * FROM alias WHERE compound_id = ? ORDER BY registered_at, rowid",
            (compound_id,),
        ).fetchall()
        return [dict(row) for row in rows]

    def get_alerts(self, compound_id: str) -> list[dict[str, object]]:
        """Advisory alert flags of a compound (catalogue + filter name)."""
        rows = self._conn.execute(
            "SELECT * FROM alert WHERE compound_id = ?"
            " ORDER BY catalogue, filter_name",
            (compound_id,),
        ).fetchall()
        return [dict(row) for row in rows]

    def count_compounds(self) -> int:
        return self._conn.execute("SELECT COUNT(*) FROM compound").fetchone()[0]

    def inhouse_compound_ids_on_skeleton(self, skeleton: str) -> list[str]:
        """Compound ids on one InChIKey SKELETON that carry in-house
        provenance.

        ``skeleton`` is the first InChIKey block (the 14-char
        connectivity hash — block 2 encodes stereochemistry and
        protonation, so every stereoisomer of one connectivity shares
        the skeleton). Returns the registered compound ids whose
        ``alias`` table rows include at least one
        ``source_kind="in_house"`` alias AND whose id starts with the
        skeleton. The egress guard refuses when this is non-empty: a
        stereo-stripped sketch of an in-house chiral fragment keeps the
        skeleton but not the compound id, so identity-only matching
        would let "structures derived from" a confidential compound
        escape (review finding F3 of add-inhouse-screen-ingest).
        """
        rows = self._conn.execute(
            "SELECT DISTINCT compound_id FROM alias"
            " WHERE source_kind = ? AND substr(compound_id, 1, 14) = ?"
            " ORDER BY compound_id",
            ("in_house", skeleton),
        ).fetchall()
        return [row[0] for row in rows]

    # -- internals ---------------------------------------------------------

    @contextmanager
    def _write_tx(self) -> Iterator[None]:
        """One serialized write transaction, mirroring ``Ledger._write_tx``.

        ``BEGIN IMMEDIATE`` … ``COMMIT`` under WAL's write lock so the
        idempotency check and the inserts cannot interleave with a second
        registry handle; sqlite errors are wrapped as
        :class:`ChemistryError`, and a failure at the implicit COMMIT is
        rolled back explicitly so the handle stays usable.
        """
        try:
            self._conn.execute("BEGIN IMMEDIATE")
            with self._conn:
                yield
        except ChemistryError:
            raise
        except sqlite3.Error as exc:
            if self._conn.in_transaction:
                self._conn.rollback()
            raise ChemistryError(f"write transaction failed: {exc}") from exc


def curate_structure(
    source_form: str,
    *,
    source_kind: str,
    library_or_catalogue: str,
    plate: str | None = None,
    well: str | None = None,
    note: str | None = None,
    registry_path: str | Path = DEFAULT_REGISTRY_PATH,
) -> str:
    """Single public entry point for curating a structure (design goal #1).

    Opens the registry at ``registry_path`` (initialized via
    :func:`init_db`), curates ``source_form`` — salt stripping,
    neutralisation, tautomer canonicalisation, largest-fragment selection,
    exactly once — and returns the parent's InChIKey ``compound_id``.
    """
    with CompoundRegistry(registry_path) as registry:
        return registry.curate(
            source_form,
            source_kind=source_kind,
            library_or_catalogue=library_or_catalogue,
            plate=plate,
            well=well,
            note=note,
        )
