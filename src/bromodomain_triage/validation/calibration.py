"""Read-only calibration comparisons over existing validated real artifacts."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

from bromodomain_triage.homology.artefacts import (
    read_json,
    read_jsonl,
    validate_calibration_status,
    validate_transfer_record,
)
from bromodomain_triage.homology.calibration import ORGANISMS as PAIRED_ORGANISMS
from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.persistence import sha256_file

from .models import (
    CalibrationComparison,
    CalibrationExclusions,
    CalibrationReport,
)

CALIBRATION_FILENAME = "calibration_status.json"
TRANSFER_FILENAME = "transfer_records.jsonl"


def _is_candida_transfer(transfer: Mapping[str, object]) -> bool:
    source = transfer["source_target"]
    claimed = transfer["claimed_target"]
    assert isinstance(source, Mapping) and isinstance(claimed, Mapping)
    return {
        source.get("organism"), claimed.get("organism"),
    } == set(PAIRED_ORGANISMS)


def _comparison_without_paired_observations(
    transfer: Mapping[str, object],
) -> CalibrationComparison:
    """Expose a real Candida transfer without inventing its absent paired library."""
    source = transfer["source_target"]
    claimed = transfer["claimed_target"]
    assert isinstance(source, Mapping) and isinstance(claimed, Mapping)
    return CalibrationComparison(
        pair_id=f"transfer:{transfer['record_hash']}", library_id=None,
        source_target_domain_id=str(source["target_domain_id"]),
        claimed_target_domain_id=str(claimed["target_domain_id"]),
        status="unavailable", unavailable_reason="no_real_paired_observations",
        paired_definitive_count=None, agreement_numerator=None, agreement_denominator=None,
        observed_hit_call_agreement=None,
        transfer_similarity=transfer["transfer_similarity"],
        calibrated_confidence=transfer["confidence_value"],
        calibration_id=transfer["calibration_id"],
        exclusions=CalibrationExclusions(),
    )


def _exclusions(candidate: Mapping[str, object]) -> CalibrationExclusions:
    return CalibrationExclusions(
        unpaired=int(candidate.get("unpaired_compound_count", 0)),
        inconclusive=int(candidate.get("paired_inconclusive_compound_count", 0)),
        threshold_missing=int(candidate.get("threshold_missing_compound_count", 0)),
        mismatched_library=int(candidate.get("mismatched_library_observation_count", 0)),
        mismatched_domain=int(candidate.get("mismatched_domain_observation_count", 0)),
    )


def _linked_transfer(
    candidate: Mapping[str, object], transfers: Sequence[Mapping[str, object]],
) -> Mapping[str, object] | None:
    source = candidate["source_target_domain_id"]
    claimed = candidate["claimed_target_domain_id"]
    linked = [
        row for row in transfers
        if row["source_target"]["target_domain_id"] == source
        and row["claimed_target"]["target_domain_id"] == claimed
    ]
    if len(linked) > 1:
        raise ContractError(f"ambiguous domain-linked transfer records for calibration pair {candidate['pair_id']}")
    if not linked:
        return None
    transfer = linked[0]
    if transfer["transfer_similarity"] != candidate["similarity"]:
        raise ContractError(f"transfer similarity contradicts paired candidate {candidate['pair_id']}")
    scale = transfer.get("confidence_scale")
    if scale is not None:
        expected = (
            candidate["library_id"], source, claimed,
        )
        observed = (
            scale["library_id"], scale["source_target_domain_id"],
            scale["claimed_target_domain_id"],
        )
        if observed != expected:
            raise ContractError(f"calibrated confidence scope contradicts pair {candidate['pair_id']}")
    return transfer


def comparison_from_validated_candidate(
    candidate: Mapping[str, object], transfers: Sequence[Mapping[str, object]],
) -> CalibrationComparison:
    """Adapt one already measured candidate; this function never creates observations."""
    denominator = int(candidate["paired_definitive_count"])
    numerator = int(candidate["agreement_numerator"])
    reasons = []
    if denominator == 0:
        reasons.append("zero_paired_definitive_observations")
    transfer = _linked_transfer(candidate, transfers)
    if transfer is None:
        reasons.append("no_applicable_transfer_record")
    status = "measured" if not reasons else "unavailable"
    unavailable_reason = ";".join(reasons) if reasons else None
    return CalibrationComparison(
        pair_id=str(candidate["pair_id"]), library_id=str(candidate["library_id"]),
        source_target_domain_id=str(candidate["source_target_domain_id"]),
        claimed_target_domain_id=str(candidate["claimed_target_domain_id"]),
        status=status, unavailable_reason=unavailable_reason,
        paired_definitive_count=denominator,
        agreement_numerator=numerator, agreement_denominator=denominator,
        observed_hit_call_agreement=candidate["agreement"],
        transfer_similarity=transfer["transfer_similarity"] if transfer is not None else None,
        calibrated_confidence=transfer["confidence_value"] if transfer is not None else None,
        calibration_id=transfer["calibration_id"] if transfer is not None else None,
        exclusions=_exclusions(candidate),
    )


def report_calibration(homology_dir: str | Path) -> CalibrationReport:
    """Report the exact committed calibration state and real domain-linked transfers."""
    directory = Path(homology_dir)
    status_path = directory / CALIBRATION_FILENAME
    transfer_path = directory / TRANSFER_FILENAME
    status = read_json(status_path, validate_calibration_status)
    transfers = read_jsonl(transfer_path, validate_transfer_record)
    input_hashes = {
        CALIBRATION_FILENAME: sha256_file(status_path),
        TRANSFER_FILENAME: sha256_file(transfer_path),
    }
    candidates = status.get("candidates", [])
    if not isinstance(candidates, list):
        raise ContractError("calibration candidates must be a list when present")
    if status["status"] == "calibrated" and not candidates:
        raise ContractError("calibrated status lacks its measured real status candidates")
    if status["status"] == "awaiting_paired_screen" and candidates:
        raise ContractError("awaiting calibration cannot contain paired-screen candidates")

    # Awaiting status has no measured pairs. A real Candida transfer is still
    # enumerated below with null observation-side fields; human-only transfers
    # such as the committed ATAD2-to-CREBBP record are out of scope.
    comparisons = [
        comparison_from_validated_candidate(candidate, transfers)
        for candidate in sorted(candidates, key=lambda row: str(row["pair_id"]))
    ]
    candidate_domains = {
        (candidate["source_target_domain_id"], candidate["claimed_target_domain_id"])
        for candidate in candidates
    }
    for transfer in sorted(
        (row for row in transfers if _is_candida_transfer(row)),
        key=lambda row: str(row["record_hash"]),
    ):
        domains = (
            transfer["source_target"]["target_domain_id"],
            transfer["claimed_target"]["target_domain_id"],
        )
        if domains not in candidate_domains:
            comparisons.append(_comparison_without_paired_observations(transfer))
    return CalibrationReport(
        status=str(status["status"]), reason=str(status["reason"]),
        input_hashes=input_hashes,
        comparisons=tuple(sorted(comparisons, key=lambda row: row.pair_id)),
    )


__all__ = [
    "CALIBRATION_FILENAME", "TRANSFER_FILENAME", "comparison_from_validated_candidate",
    "report_calibration",
]
