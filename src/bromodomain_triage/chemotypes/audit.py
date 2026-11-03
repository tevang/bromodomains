"""Store-backed justification audit (normative anchor a; tasks 2.1/2.2).

Halt-on-contradiction rule 1 of the capability: for every motif, *every*
justification entry must resolve to a retained record in the COMMITTED structure
evidence store (``data/structures/structure_evidence.jsonl``), the motif SMARTS must
match that record's ligand after chemistry-curation standardisation
(``standardise_structure(...).parent_mol``), the record must carry
``contacts_kac_asn=true``, AND — the "no invented positions" anchor (F4) — that
SAME record must carry the justification's exact ``kac_asn_position``,
``ligand_instance`` and ``target_domain_id``. Any contradiction fails the audit
hard, listing every violation.

Offline: the default store path is ``__file__``-anchored; there is no network I/O.
"""

from __future__ import annotations

import sys
from pathlib import Path

from rdkit import Chem

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, Library, load_library
from bromodomain_triage.structures import store as structure_store

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_STRUCTURE_STORE = REPO_ROOT / "data" / "structures" / "structure_evidence.jsonl"


class AuditError(RuntimeError):
    """Raised when any motif justification contradicts the committed store."""


def audit_library(
    library: Library | None = None,
    store_path: str | Path = DEFAULT_STRUCTURE_STORE,
) -> None:
    """Audit every justification of every motif against the committed store.

    Raises :class:`AuditError` listing every violation found (normative anchor a).
    Returns ``None`` on success.
    """

    library = library if library is not None else load_library(LIBRARY_PATH)
    records = structure_store.read_records(store_path)
    by_key: dict[tuple[str, str], list[dict]] = {}
    for record in records:
        by_key.setdefault((str(record.get("pdb_id")), str(record.get("ccd"))), []).append(record)

    errors: list[str] = []
    for motif in library.motifs:
        pattern = Chem.MolFromSmarts(motif.smarts)
        if pattern is None:
            errors.append(f"motif {motif.id!r}: SMARTS not RDKit-parseable: {motif.smarts!r}")
            continue
        for just in motif.justification:
            key = (just.pdb_id, just.ccd)
            label = f"motif {motif.id!r} justification {just.pdb_id}/{just.ccd}"
            rows = by_key.get(key)
            if not rows:
                errors.append(f"{label}: no structure-store record with this pdb_id/ccd")
                continue
            good_rows = [r for r in rows if r.get("smiles")]
            if not good_rows:
                errors.append(f"{label}: store record has no resolved ligand SMILES")
                continue
            if not any(r.get("retained") for r in good_rows):
                errors.append(f"{label}: no retained store record (all retained=false)")
                continue
            if not any(r.get("contacts_kac_asn") is True for r in good_rows):
                errors.append(f"{label}: no record with contacts_kac_asn=true")
                continue
            anchors = [
                r
                for r in good_rows
                if r.get("retained") and r.get("contacts_kac_asn") is True
            ]
            smarts_hits = [
                r
                for r in anchors
                if standardise_structure(str(r["smiles"])).parent_mol.HasSubstructMatch(
                    pattern
                )
            ]
            if not smarts_hits:
                errors.append(
                    f"{label}: motif SMARTS matches no retained kac-contact ligand "
                    f"after standardisation"
                )
                continue
            # F4 ("no invented positions"): the anchor record the justification
            # resolves to must carry the justification's EXACT claimed position,
            # ligand instance and target domain — a pdb_id/ccd + SMARTS match
            # alone is not enough.
            def _position(value: object) -> int | None:
                try:
                    return None if value is None else int(value)  # type: ignore[arg-type]
                except (TypeError, ValueError):
                    return None

            if not any(
                _position(r.get("kac_asn_position")) == just.kac_asn_position
                and str(r.get("ligand_instance")) == just.ligand_instance
                and str(r.get("target_domain_id")) == just.target_domain_id
                for r in smarts_hits
            ):
                errors.append(
                    f"{label}: claimed kac_asn_position={just.kac_asn_position} "
                    f"ligand_instance={just.ligand_instance!r} "
                    f"target_domain_id={just.target_domain_id!r} match no retained "
                    f"kac-contact SMARTS-matching store record"
                )

    if errors:
        raise AuditError("motif library audit failed:\n" + "\n".join(f"  - {e}" for e in errors))


def main(argv: list[str] | None = None) -> int:
    """CLI entry: ``python -m bromodomain_triage.chemotypes.audit``."""

    try:
        library = load_library(LIBRARY_PATH)
        audit_library(library)
    except Exception as exc:  # CLI reports any failure
        print(f"AUDIT FAILED: {exc}", file=sys.stderr)
        return 1
    print(f"AUDIT OK: {len(library.motifs)} motifs, all justifications verified against the store")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
