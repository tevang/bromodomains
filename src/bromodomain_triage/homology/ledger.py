"""Batch-atomic, idempotent ``inferred_by_homology`` evidence writing."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger.errors import LedgerError

from .artefacts import (
    CALIBRATION_RULE_VERSION,
    UNCALIBRATED_REASON,
    validate_transfer_record,
)

AGENT = "pocket-homology-transfer"
EVIDENCE_TYPE = "inferred_by_homology"


@dataclass
class HomologyLedgerWriteReport:
    written_ids: list[str] = field(default_factory=list)
    skipped: list[dict[str, str]] = field(default_factory=list)


def _g(value: object) -> str:
    """The design-mandated round-trip-safe fixed-precision rendering."""
    return format(float(value), ".17g")


def _tokens(row: Mapping[str, object]) -> dict[str, str]:
    result = {}
    for token in str(row.get("infra_note") or "").split():
        if "=" in token:
            key, value = token.split("=", 1)
            result[key] = value
    return result


def build_inferred_ledger_row(
    source_row: Mapping[str, object],
    transfer_record: Mapping[str, Any],
    *,
    agent: str = AGENT,
    run_id: str,
    config_hash: str | None = None,
    code_version: str | None = None,
) -> dict[str, object]:
    """Copy a direct measurement's observation onto its claimed domain.

    The direct source row is never edited. Its id and original provenance are
    explicit links, while the complete metrics/differences remain in the
    content-hashed transfer artefact referenced by ``infra_note``.
    """
    validate_transfer_record(transfer_record)
    source_id = source_row.get("id")
    if not isinstance(source_id, str) or not source_id:
        raise LedgerError("homology inference requires a stored source-row id")
    if source_row.get("evidence_type") != "direct_measurement":
        raise LedgerError("homology inference source must be a direct_measurement row")
    source_domain = transfer_record["source_target"]["target_domain_id"]
    claimed_domain = transfer_record["claimed_target"]["target_domain_id"]
    if source_row.get("measured_on") != source_domain or source_row.get("target_domain_id") != source_domain:
        raise LedgerError(
            f"source row {source_id} domain does not match transfer source {source_domain}"
        )
    if source_row.get("target_sequence") != transfer_record["source_target"]["domain_sequence"]:
        raise LedgerError(f"source row {source_id} sequence contradicts the transfer source")
    if source_row.get("value") is None or source_row.get("units") is None:
        raise LedgerError(f"source row {source_id} lacks its original continuous observable")

    sequence = transfer_record["sequence"]
    structure = transfer_record["structure"]
    calibration_id = transfer_record.get("calibration_id")
    tokens = [
        f"transfer_record={transfer_record['record_hash']}",
        f"transfer_rule={transfer_record['transfer_rule_version']}",
        f"sequence_rule={transfer_record['sequence_rule_version']}",
        f"structure_rule={transfer_record['structure_rule_version']}",
        f"whole_domain_rule={transfer_record['whole_domain_rule_version']}",
        f"alignment_rule={transfer_record.get('family_alignment_rule_version', 'famsa-family-v1')}",
        f"projection_rule={transfer_record.get('pocket_projection', {}).get('rule_version', 'reference-column-projection-v1')}",
        f"calibration_rule={CALIBRATION_RULE_VERSION}",
        f"calibration_id={calibration_id or 'uncalibrated'}",
        f"source_row_id={source_id}",
        f"I_seq={_g(sequence['identity_I_seq'])}",
        f"c_seq={_g(sequence['coverage_c_seq'])}",
        f"S_seq={_g(sequence['component_S_seq'])}",
        f"RMSD_bb={_g(structure['rmsd_backbone_angstrom'])}",
        f"RMSD_sc={_g(structure['rmsd_sidechain_angstrom'])}",
        f"c_bb={_g(structure['coordinate_coverage_bb'])}",
        f"c_sc={_g(structure['coordinate_coverage_sc'])}",
        f"S_struct={_g(structure['component_S_struct'])}",
        f"transfer_similarity={_g(transfer_record['transfer_similarity'])}",
        f"difference_count={transfer_record['difference_count']}",
    ]
    return {
        "compound_id": source_row["compound_id"],
        "target_domain_id": claimed_domain,
        "target_sequence": transfer_record["claimed_target"]["domain_sequence"],
        "assay_method": source_row["assay_method"],
        "assay_observable": source_row["assay_observable"],
        "outcome": source_row["outcome"],
        "value": source_row["value"],
        "units": source_row["units"],
        "threshold_value": source_row.get("threshold_value"),
        "threshold_comparator": source_row.get("threshold_comparator"),
        "measured_on": source_domain,
        "transfer_distance": _g(transfer_record["transfer_distance"]),
        "evidence_type": EVIDENCE_TYPE,
        "confidence_reason": (
            transfer_record["confidence_reason"] if calibration_id
            else UNCALIBRATED_REASON
        ),
        "confidence_value": transfer_record.get("confidence_value"),
        "provenance_kind": source_row["provenance_kind"],
        "provenance_ref": source_row["provenance_ref"],
        "infra_note": " ".join(tokens),
        "agent": agent,
        "run_id": run_id,
        "config_hash": config_hash,
        "code_version": code_version,
    }


def _identity(source_row: Mapping[str, object], record: Mapping[str, Any]) -> tuple[str, str, str]:
    return (
        str(source_row.get("id") or ""),
        record["claimed_target"]["target_domain_id"],
        record["transfer_rule_version"],
    )


def _reconcile_existing(
    candidate: Mapping[str, object],
    existing: Sequence[Mapping[str, object]],
) -> str | None:
    """Return an idempotent skip reason, or reject contradictory history."""
    identity = _tokens(candidate)
    matches = [
        row for row in existing
        if all(_tokens(row).get(key) == identity.get(key) for key in (
            "source_row_id", "transfer_rule",
        ))
    ]
    if not matches:
        return None
    if len({_tokens(row).get("transfer_record") for row in matches}) != 1:
        raise LedgerError(
            "the same source-row/claimed-domain/transfer-rule identity links to conflicting "
            f"transfer records: source_row_id={identity['source_row_id']}"
        )
    live = [row for row in matches if row.get("superseded_by") is None]
    if len(live) > 1:
        raise LedgerError(
            "homology idempotency identity has multiple live rows: "
            f"source_row_id={identity['source_row_id']} "
            f"claimed_domain={candidate['target_domain_id']} "
            f"transfer_rule={identity['transfer_rule']}"
        )
    row = live[0] if live else matches[-1]
    row_tokens = _tokens(row)
    if row_tokens.get("transfer_record") != identity.get("transfer_record"):
        raise LedgerError(
            "the same source-row/claimed-domain/transfer-rule identity already links to a "
            f"different transfer record: existing row id={row['id']}"
        )
    compare_fields = (
        "compound_id", "target_domain_id", "target_sequence", "assay_method",
        "assay_observable", "outcome", "value", "units", "threshold_value",
        "threshold_comparator", "measured_on", "transfer_distance", "evidence_type",
        "confidence_reason", "confidence_value", "provenance_kind", "provenance_ref",
        "infra_note",
    )
    differences = [field for field in compare_fields if row.get(field) != candidate.get(field)]
    if differences:
        raise LedgerError(
            f"stored homology inference row id={row['id']} contradicts deterministic content: "
            + ", ".join(differences)
        )
    return "superseded" if row.get("superseded_by") is not None else "already_ledgered"


def write_homology_inferences(
    requests: Sequence[Mapping[str, object]],
    ledger: Ledger,
    *,
    agent: str = AGENT,
    run_id: str,
    config_hash: str | None = None,
    code_version: str | None = None,
) -> HomologyLedgerWriteReport:
    """Write all new inferences in one transaction; retain weak/high-distance rows.

    Each request is ``{"source_row": <stored direct row>, "transfer_record":
    <immutable record>}``. Idempotency includes superseded history and ignores
    run metadata, so an identical replay never resurrects or duplicates rows.
    """
    report = HomologyLedgerWriteReport()
    rows: list[dict[str, object]] = []
    batch: dict[tuple[str, str, str], dict[str, object]] = {}
    existing_cache: dict[str, list[dict[str, object]]] = {}

    for index, request in enumerate(requests):
        source_row = request.get("source_row")
        record = request.get("transfer_record")
        if not isinstance(source_row, Mapping) or not isinstance(record, Mapping):
            raise LedgerError(f"request {index}: source_row and transfer_record mappings are required")
        candidate = build_inferred_ledger_row(
            source_row,
            record,
            agent=agent,
            run_id=run_id,
            config_hash=config_hash,
            code_version=code_version,
        )
        identity = _identity(source_row, record)
        incumbent = batch.get(identity)
        if incumbent is not None:
            if incumbent != candidate:
                raise LedgerError(
                    "duplicate in-batch homology identity has different deterministic content: "
                    f"{identity}"
                )
            report.skipped.append({
                "source_row_id": identity[0],
                "claimed_target_domain_id": identity[1],
                "transfer_record": str(record["record_hash"]),
                "reason": "duplicate_in_batch",
            })
            continue

        claimed_domain = str(candidate["target_domain_id"])
        if claimed_domain not in existing_cache:
            existing_cache[claimed_domain] = ledger.query(
                {"evidence_type": EVIDENCE_TYPE, "target_domain_id": claimed_domain},
                include_superseded=True,
            )
        reason = _reconcile_existing(candidate, existing_cache[claimed_domain])
        if reason is not None:
            report.skipped.append({
                "source_row_id": identity[0],
                "claimed_target_domain_id": identity[1],
                "transfer_record": str(record["record_hash"]),
                "reason": reason,
            })
            continue
        batch[identity] = candidate
        rows.append(candidate)

    if rows:
        report.written_ids = ledger.append(rows)
    return report
