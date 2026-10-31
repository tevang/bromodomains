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
   NOTHING is stored (spec: "Stereochemistry is never silently lost");
4. in one atomic transaction writes the compound record (or reuses the
   existing one — a new source form for the same parent never creates a
   second compound), the alias row, and the advisory alert flags
   (``alerts.match_alerts``);
5. returns the parent's ``compound_id`` (RDKit default InChIKey).

Re-submitting an already-registered ``source_form`` is idempotent
(``UNIQUE`` constraint + check inside the write transaction): it returns
the existing ``compound_id`` without writing anything.

Alerts are advisory only: this module exposes no deletion or exclusion
API (design decision #5), and ``compound.mol_weight`` is stored so
downstream capabilities can apply the "<300 Da" advisory rule.
"""

from __future__ import annotations

import sqlite3
import uuid
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from pathlib import Path

from rdkit.Chem import Descriptors

from .alerts import match_alerts
from .errors import ChemistryError, RegistryValidationError, StereoLossError
from .schema import (
    DEFAULT_REGISTRY_PATH,
    SCHEMA_VERSION,
    SOURCE_KINDS,
    _utcnow,
    connect,
)
from .standardise import _parse_structure, stereo_counts, standardise_structure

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
        for re-submitted source forms; collapses salt/tautomer/protonation
        variants of one parent to one compound; fails closed on
        stereochemistry loss and on provenance violations; alert flags are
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
        before = stereo_counts(self._parse_only(source_form))
        result = standardise_structure(source_form)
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
                "SELECT compound_id FROM alias WHERE source_form = ?",
                (source_form,),
            ).fetchone()
            if existing is not None:
                return existing["compound_id"]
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

    # -- internals ---------------------------------------------------------

    @staticmethod
    def _parse_only(source_form: str):
        """Parse the source form for the pre-standardisation stereo count.

        Reuses the standardiser's parser so unparseable input raises
        :class:`~.errors.StandardisationError` identically on either code
        path.
        """
        return _parse_structure(source_form)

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
