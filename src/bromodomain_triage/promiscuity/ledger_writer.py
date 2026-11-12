"""Batch-atomic ledger replay for public non-bromodomain observations."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.ledger import Ledger

from .models import PromiscuityValidationError
from .observations import observation_provenance_ref, validate_observations

AGENT = "promiscuity-assessment"
REPLAY_RUN_ID = "replay-promiscuity-observed-binding-v1"


@dataclass
class ObservedBindingWriteReport:
    written_ids: list[str] = field(default_factory=list)
    skipped: list[dict] = field(default_factory=list)


def write_observed_binding_rows(
    records: Sequence[Mapping[str, object]],
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    run_id: str = REPLAY_RUN_ID,
    config_hash: str | None = None,
    code_version: str = "bromodomain_triage.promiscuity v1",
) -> ObservedBindingWriteReport:
    """Replay validated records as ordinary, non-seeded structural poses.

    Validation and existing-row comparisons finish before the canonical
    one-batch append. No new evidence/provenance kind is introduced and no
    target-contact assertion is manufactured.
    """

    records = list(records)
    errors = validate_observations(records)
    if errors:
        raise PromiscuityValidationError("non-bromodomain replay rejected:\n" + "\n".join(errors))
    report = ObservedBindingWriteReport()
    rows: list[dict] = []
    for record in records:
        provenance_ref = observation_provenance_ref(record)
        existing = ledger.query({
            "evidence_type": "structural_pose",
            "provenance_kind": "pdb_id",
            "provenance_ref": provenance_ref,
        }, include_superseded=True)
        infra_note = (
            f"binding_context=non_bromodomain taxonomy_version={record['taxonomy_version']}"
            f" class_id={record['target_class_id']} group_id={record['unrelated_group_id']}"
            f" observation_hash={record['observation_hash']} observation_id={record['observation_id']}"
        )
        expected_identity = {
            "compound_id": record["compound_id"],
            "target_domain_id": record["target_domain_id"],
            "target_sequence": record["target_sequence"],
            "measured_on": record["target_domain_id"],
            "assay_observable": "modelled ligand in selected polymer entity",
            "infra_note": infra_note,
        }
        current = [row for row in existing if row.get("superseded_by") is None]
        if len(current) > 1:
            raise PromiscuityValidationError(f"{provenance_ref}: ambiguous existing ledger provenance")

        def same_observation(row):
            return all(row.get(field) == value for field, value in expected_identity.items())

        if current and same_observation(current[0]):
            reason = "already_ledgered"
        elif any(same_observation(row) for row in existing):
            # A stale candidate whose exact observation remains in history must
            # never resurrect beside its corrected successor.  This also covers
            # a successor whose provenance/key no longer matches this old query.
            reason = "superseded" if not current else "corrected_current_present"
        elif existing:
            raise PromiscuityValidationError(f"{provenance_ref}: existing row contradicts observation")
        else:
            reason = None
        if reason is not None:
            report.skipped.append({
                "observation_id": record["observation_id"],
                "provenance_ref": provenance_ref,
                "reason": reason,
            })
            continue
        compound_id = registry.curate(
            str(record["source_smiles"]),
            source_kind="pdb",
            library_or_catalogue=f"PDB/CCD:{record['ccd']}",
            note=f"pdb_id={record['pdb_id']};entity={record['nonpolymer_entity_id']}",
        )
        if compound_id != record["compound_id"]:
            raise PromiscuityValidationError(f"{provenance_ref}: registry parent identity mismatch")
        rows.append({
            "compound_id": compound_id,
            "target_domain_id": record["target_domain_id"],
            "target_sequence": record["target_sequence"],
            "assay_method": "crystallographic pose",
            "assay_observable": "modelled ligand in selected polymer entity",
            "outcome": "active",
            "measured_on": record["target_domain_id"],
            "evidence_type": "structural_pose",
            "confidence_reason": (
                f"public PDB entry {record['pdb_id']} contains the selected modelled "
                "ligand and polymer entity; the curated target-class rationale is "
                "context only and does not assert ligand-residue contacts"
            ),
            "provenance_kind": "pdb_id",
            "provenance_ref": provenance_ref,
            "infra_note": infra_note,
            "agent": AGENT,
            "run_id": run_id,
            "config_hash": config_hash,
            "code_version": code_version,
        })
    if rows:
        report.written_ids = ledger.append(rows)
    return report


__all__ = ["AGENT", "REPLAY_RUN_ID", "ObservedBindingWriteReport", "write_observed_binding_rows"]
