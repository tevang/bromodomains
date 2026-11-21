"""Strict, structure-free contracts for offline validation artifacts.

Validation documents use stable evidence/content identities only.  Local SQLite
UUIDs, run paths, query coordinates and query-side structures never belong in a
scientific conclusion or in a public validation result.
"""
from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.models import (
    VersionedDocument,
    canonical_json,
    content_key,
    fingerprint,
)
from bromodomain_triage.orchestration.persistence import (
    atomic_write_json,
    assert_safe_document,
)

VALIDATION_SCHEMA_VERSION = 1
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
TARGET_RE = re.compile(r"^[A-Z0-9]+:[1-9][0-9]*-[1-9][0-9]*$")
INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
UUID_RE = re.compile(
    r"(?<![0-9a-f])(?:[0-9a-f]{32}|[0-9a-f]{8}-[0-9a-f]{4}-[1-5][0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12})(?![0-9a-f])",
    re.IGNORECASE,
)
REQUIRED_REAL_PHASES = (
    "acquisition", "curation", "inference", "feedback", "assessment", "citation_resolution",
)
CONCLUSION_OUTCOMES = frozenset({
    "independently_reproduced", "single_record_retrieval",
    "lost_multiroute_or_threshold_dependent", "new_holdout_only",
    "not_assessable_execution_failure",
})
ATAD2_STATES = frozenset({
    "survives_via_other_evidence", "not_reached_without_held_out_row",
    "not_in_baseline", "not_assessable_execution_failure",
})


def _text(value: object, name: str, *, identity: bool = False) -> None:
    if not isinstance(value, str) or not value.strip():
        raise ContractError(f"{name} must be a non-empty string")
    if identity:
        if value.startswith(("/", "\\")) or re.match(r"^[A-Za-z]:[\\/]", value):
            raise ContractError(f"{name} must not be an absolute path")
        if UUID_RE.search(value):
            raise ContractError(f"{name} must not contain an environment-local UUID")


def _sha(value: object, name: str) -> None:
    if not isinstance(value, str) or not SHA256_RE.fullmatch(value):
        raise ContractError(f"{name} must be a SHA-256 hex digest")


def _hashes(value: Mapping[str, str], name: str, *, required: bool = True) -> None:
    if required and not value:
        raise ContractError(f"{name} must not be empty")
    for key, digest in value.items():
        _text(key, f"{name} key", identity=True)
        if Path(key).is_absolute() or ".." in Path(key).parts:
            raise ContractError(f"{name} keys must be safe relative artifact identities")
        _sha(digest, f"{name}.{key}")


def _integer(value: object, name: str, *, minimum: int = 0) -> None:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ContractError(f"{name} must be an integer >= {minimum}")


def _fraction(value: object, name: str) -> None:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0.0 <= value <= 1.0:
        raise ContractError(f"{name} must be a finite fraction in [0,1]")


@dataclass(frozen=True, kw_only=True)
class ValidationDocument(VersionedDocument):
    """Shared fail-closed serialization for every public validation document."""

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.schema_version != VALIDATION_SCHEMA_VERSION:
            raise ContractError("unsupported validation schema version")
        assert_safe_document(self.to_dict())

    def canonical_json(self) -> str:
        return canonical_json(self.to_dict())

    def write_json(self, path: str | Path) -> Path:
        return atomic_write_json(path, self.to_dict(), safe=True, mode=0o644)


@dataclass(frozen=True, kw_only=True)
class EvidenceKey(ValidationDocument):
    evidence_type: str
    provenance_kind: str
    provenance_ref: str
    compound_id: str
    target_domain_id: str

    def __post_init__(self) -> None:
        for name in ("evidence_type", "provenance_kind", "provenance_ref"):
            _text(getattr(self, name), name, identity=True)
        if not INCHIKEY_RE.fullmatch(self.compound_id):
            raise ContractError("compound_id must be a standardized InChIKey")
        if not TARGET_RE.fullmatch(self.target_domain_id):
            raise ContractError("target_domain_id must be <UniProt>:<start>-<end>")
        super().__post_init__()

    @classmethod
    def from_row(cls, row: Mapping[str, object]):
        return cls(**content_key(row))

    def as_dict(self) -> dict[str, str]:
        return {key: getattr(self, key) for key in (
            "evidence_type", "provenance_kind", "provenance_ref", "compound_id", "target_domain_id",
        )}


@dataclass(frozen=True, kw_only=True)
class EvidenceSelector(EvidenceKey):
    """One current row and its explicitly supported censor adapter."""

    adapter_id: str

    def __post_init__(self) -> None:
        _text(self.adapter_id, "adapter_id", identity=True)
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class ArtifactBinding(ValidationDocument):
    stage: str
    artifact_hashes: dict[str, str]

    def __post_init__(self) -> None:
        if self.stage not in {
            "baseline", "holdout", "ablation", "calibration", "regression", "negative_controls",
        }:
            raise ContractError(f"unknown artifact-binding stage {self.stage!r}")
        _hashes(self.artifact_hashes, f"{self.stage} artifact_hashes")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class ExecutionLineage(ValidationDocument):
    stage: str
    status: str
    completed_phases: tuple[str, ...]
    input_hashes: dict[str, str]
    artifact_hashes: dict[str, str]
    snapshot_id: str = ""
    failure_reason: str | None = None

    def __post_init__(self) -> None:
        if self.stage not in {"baseline", "holdout", "ablation"}:
            raise ContractError("execution lineage stage must be baseline, holdout, or ablation")
        if self.status not in {"completed", "failed"}:
            raise ContractError("execution lineage requires completed or failed status")
        _hashes(self.input_hashes, "lineage input_hashes")
        _hashes(self.artifact_hashes, "lineage artifact_hashes", required=self.status == "completed")
        if len(set(self.completed_phases)) != len(self.completed_phases):
            raise ContractError("execution lineage phases must be unique")
        required = (
            ("assessment", "citation_resolution") if self.stage == "ablation" else REQUIRED_REAL_PHASES
        )
        if self.status == "completed":
            if not set(required).issubset(self.completed_phases):
                raise ContractError(f"completed {self.stage} lineage lacks required real phases")
            _sha(self.snapshot_id, "lineage snapshot_id")
            if self.failure_reason is not None:
                raise ContractError("completed lineage cannot carry a failure reason")
        else:
            _text(self.failure_reason, "lineage failure_reason", identity=True)
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class ConclusionIdentity(ValidationDocument):
    conclusion_id: str
    conclusion_kind: str
    hit: str
    claim_kind: str
    subject_compound_id: str
    route_kind: str
    evidence_compound_id: str | None = None
    target_domain_id: str | None = None

    def __post_init__(self) -> None:
        _text(self.conclusion_id, "conclusion_id", identity=True)
        if self.conclusion_kind not in {"tier", "target_association"}:
            raise ContractError("unknown conclusion_kind")
        _text(self.hit, "hit", identity=True)
        _text(self.claim_kind, "claim_kind", identity=True)
        if not INCHIKEY_RE.fullmatch(self.subject_compound_id):
            raise ContractError("subject_compound_id must be a standardized InChIKey")
        if self.route_kind not in {"exact_subject", "analogue_context", "not_applicable"}:
            raise ContractError("unknown route_kind")
        if self.conclusion_kind == "target_association":
            if self.route_kind == "not_applicable":
                raise ContractError("target association requires exact or analogue route")
            if not self.evidence_compound_id or not INCHIKEY_RE.fullmatch(self.evidence_compound_id):
                raise ContractError("target association requires an evidence-compound InChIKey")
            if not self.target_domain_id or not TARGET_RE.fullmatch(self.target_domain_id):
                raise ContractError("target association requires an exact target domain")
            expected = "exact_subject" if self.evidence_compound_id == self.subject_compound_id else "analogue_context"
            if self.route_kind != expected:
                raise ContractError("route_kind contradicts subject/evidence compound identity")
        elif self.evidence_compound_id is not None or self.target_domain_id is not None or self.route_kind != "not_applicable":
            raise ContractError("tier conclusion cannot carry target-association identity fields")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class ConclusionComparison(ValidationDocument):
    identity: ConclusionIdentity
    baseline_present: bool
    holdout_present: bool
    outcome: str
    baseline_evidence_keys: tuple[EvidenceKey, ...] = ()
    surviving_evidence_keys: tuple[EvidenceKey, ...] = ()
    baseline_tier: str | None = None
    holdout_tier: str | None = None
    baseline_rank: int | None = None
    holdout_rank: int | None = None

    def __post_init__(self) -> None:
        if self.outcome not in CONCLUSION_OUTCOMES:
            raise ContractError(f"unknown conclusion outcome {self.outcome!r}")
        if not self.baseline_present and not self.holdout_present:
            raise ContractError("comparison must exist on at least one side")
        if self.outcome == "not_assessable_execution_failure" and self.holdout_present:
            raise ContractError("execution failure cannot assert holdout conclusions")
        if self.outcome == "single_record_retrieval" and len(self.baseline_evidence_keys) != 1:
            raise ContractError("single-record retrieval requires exactly one baseline evidence key")
        if self.outcome == "independently_reproduced":
            if not self.baseline_present or not self.holdout_present or not self.surviving_evidence_keys:
                raise ContractError("independent reproduction requires both sides and surviving evidence")
        if self.outcome == "new_holdout_only" and (self.baseline_present or not self.holdout_present):
            raise ContractError("new_holdout_only requires an absent baseline and present holdout")
        if self.outcome in {
            "single_record_retrieval", "lost_multiroute_or_threshold_dependent",
            "not_assessable_execution_failure",
        }:
            if not self.baseline_present or self.holdout_present or self.surviving_evidence_keys:
                raise ContractError(f"{self.outcome} requires baseline-only evidence with no survivors")
        if self.identity.conclusion_kind == "tier":
            for present, tier, rank in (
                (self.baseline_present, self.baseline_tier, self.baseline_rank),
                (self.holdout_present, self.holdout_tier, self.holdout_rank),
            ):
                if present and (tier not in {"A", "B", "C", "D"} or rank is None):
                    raise ContractError("present tier conclusions require tier and rank")
                if not present and (tier is not None or rank is not None):
                    raise ContractError("absent tier conclusions cannot retain tier/rank values")
                if rank is not None:
                    _integer(rank, "conclusion rank", minimum=1)
        elif any(value is not None for value in (
            self.baseline_tier, self.holdout_tier, self.baseline_rank, self.holdout_rank,
        )):
            raise ContractError("target-association comparison cannot carry tier/rank values")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class Atad2Comparison(ValidationDocument):
    hit: str
    target_domain_id: str
    status: str
    baseline_conclusion_ids: tuple[str, ...]
    surviving_conclusion_ids: tuple[str, ...]
    exact_subject_conclusion_ids: tuple[str, ...] = ()
    analogue_conclusion_ids: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        _text(self.hit, "ATAD2 hit", identity=True)
        if not TARGET_RE.fullmatch(self.target_domain_id):
            raise ContractError("ATAD2 comparison requires an exact target domain")
        if self.status not in ATAD2_STATES:
            raise ContractError("unknown ATAD2 comparison status")
        for ids in (
            self.baseline_conclusion_ids, self.surviving_conclusion_ids,
            self.exact_subject_conclusion_ids, self.analogue_conclusion_ids,
        ):
            if len(set(ids)) != len(ids):
                raise ContractError("ATAD2 conclusion IDs must be unique")
            for value in ids:
                _text(value, "ATAD2 conclusion ID", identity=True)
        if not set(self.surviving_conclusion_ids).issubset(self.baseline_conclusion_ids):
            raise ContractError("ATAD2 survivors must be baseline conclusions")
        if self.status == "survives_via_other_evidence" and not self.surviving_conclusion_ids:
            raise ContractError("ATAD2 survival requires at least one surviving route")
        if self.status != "survives_via_other_evidence" and self.surviving_conclusion_ids:
            raise ContractError("non-surviving ATAD2 status cannot list surviving routes")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class ConclusionReport(ValidationDocument):
    selector: EvidenceSelector
    comparisons: tuple[ConclusionComparison, ...]
    atad2: Atad2Comparison

    def __post_init__(self) -> None:
        ids = [row.identity.conclusion_id for row in self.comparisons]
        if len(ids) != len(set(ids)):
            raise ContractError("conclusion report contains duplicate stable identities")
        by_id = {row.identity.conclusion_id: row for row in self.comparisons}
        if any(value not in by_id for value in self.atad2.baseline_conclusion_ids):
            raise ContractError("ATAD2 aggregate references an absent comparison")
        if any(value not in by_id for value in self.atad2.surviving_conclusion_ids):
            raise ContractError("ATAD2 surviving route references an absent comparison")
        for key in (key for row in self.comparisons for key in row.surviving_evidence_keys):
            if key.as_dict() == self.selector.as_dict():
                raise ContractError("selected evidence appears in surviving conclusion keys")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class CalibrationExclusions(ValidationDocument):
    unpaired: int | None = None
    inconclusive: int | None = None
    threshold_missing: int | None = None
    mismatched_library: int | None = None
    mismatched_domain: int | None = None

    def __post_init__(self) -> None:
        for name in ("unpaired", "inconclusive", "threshold_missing", "mismatched_library", "mismatched_domain"):
            value = getattr(self, name)
            if value is not None:
                _integer(value, f"calibration exclusion {name}")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class CalibrationComparison(ValidationDocument):
    pair_id: str
    library_id: str | None
    source_target_domain_id: str
    claimed_target_domain_id: str
    status: str
    unavailable_reason: str | None
    paired_definitive_count: int | None = None
    agreement_numerator: int | None = None
    agreement_denominator: int | None = None
    observed_hit_call_agreement: float | None = None
    transfer_similarity: float | None = None
    calibrated_confidence: float | None = None
    calibration_id: str | None = None
    exclusions: CalibrationExclusions = CalibrationExclusions()

    def __post_init__(self) -> None:
        _text(self.pair_id, "pair_id", identity=True)
        if self.library_id is not None:
            _text(self.library_id, "library_id", identity=True)
        for name in ("source_target_domain_id", "claimed_target_domain_id"):
            if not TARGET_RE.fullmatch(getattr(self, name)):
                raise ContractError(f"{name} must be an exact target domain")
        if self.status not in {"measured", "unavailable", "failed"}:
            raise ContractError("unknown calibration comparison status")
        for name in ("paired_definitive_count", "agreement_numerator", "agreement_denominator"):
            value = getattr(self, name)
            if value is not None:
                _integer(value, name)
        for name in ("observed_hit_call_agreement", "transfer_similarity", "calibrated_confidence"):
            value = getattr(self, name)
            if value is not None:
                _fraction(value, name)
        if self.agreement_denominator is not None and self.paired_definitive_count != self.agreement_denominator:
            raise ContractError("paired-definitive and agreement denominators differ")
        if self.paired_definitive_count is not None and self.library_id is None:
            raise ContractError("paired-screen counts require an observed library identity")
        if self.agreement_numerator is not None and self.agreement_denominator is not None:
            if self.agreement_numerator > self.agreement_denominator:
                raise ContractError("agreement numerator exceeds denominator")
            expected = self.agreement_numerator / self.agreement_denominator if self.agreement_denominator else None
            if self.observed_hit_call_agreement != expected:
                raise ContractError("observed agreement contradicts numerator/denominator")
        if self.status == "measured":
            if self.unavailable_reason is not None or self.agreement_denominator is None:
                raise ContractError("measured comparison needs a denominator and no unavailable reason")
        else:
            _text(self.unavailable_reason, "calibration unavailable_reason", identity=True)
        if self.calibrated_confidence is not None:
            _text(self.calibration_id, "calibration_id", identity=True)
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class CalibrationReport(ValidationDocument):
    status: str
    reason: str
    input_hashes: dict[str, str]
    comparisons: tuple[CalibrationComparison, ...] = ()

    def __post_init__(self) -> None:
        if self.status not in {"awaiting_paired_screen", "calibrated", "failed"}:
            raise ContractError("unknown calibration report status")
        _text(self.reason, "calibration reason", identity=True)
        _hashes(self.input_hashes, "calibration input_hashes")
        if len({row.pair_id for row in self.comparisons}) != len(self.comparisons):
            raise ContractError("calibration pair IDs must be unique")
        if self.status == "calibrated" and not any(row.status == "measured" for row in self.comparisons):
            raise ContractError("calibrated report requires a measured real pair")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class RegressionPin(ValidationDocument):
    hit: str
    rank: int
    tier: str

    def __post_init__(self) -> None:
        _text(self.hit, "regression hit", identity=True)
        _integer(self.rank, "regression rank", minimum=1)
        if self.tier not in {"A", "B", "C", "D"}:
            raise ContractError("regression tier must be A, B, C, or D")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class DriftReason(ValidationDocument):
    hit: str
    rule_version: str
    input_set_id: str
    old_rank: int | None
    new_rank: int | None
    old_tier: str | None
    new_tier: str | None
    reason: str

    def __post_init__(self) -> None:
        for name in ("hit", "rule_version", "input_set_id", "reason"):
            _text(getattr(self, name), name, identity=True)
        for name in ("old_rank", "new_rank"):
            value = getattr(self, name)
            if value is not None:
                _integer(value, name, minimum=1)
        for name in ("old_tier", "new_tier"):
            value = getattr(self, name)
            if value is not None and value not in {"A", "B", "C", "D"}:
                raise ContractError("drift tiers must be A, B, C, D, or null")
        if self.old_rank == self.new_rank and self.old_tier == self.new_tier:
            raise ContractError("drift reason must describe an actual old/new change")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class RegressionFixture(ValidationDocument):
    rule_version: str
    input_set_id: str
    pins: tuple[RegressionPin, ...]
    drift_reasons: tuple[DriftReason, ...] = ()

    def __post_init__(self) -> None:
        _text(self.rule_version, "regression rule_version", identity=True)
        _text(self.input_set_id, "regression input_set_id", identity=True)
        if len(self.pins) != 8 or {pin.hit for pin in self.pins} != {
            "Plate 4 B5", "Plate 4 E6", "Plate 5 F8", "Plate 1 E7",
            "Plate 11 D6", "Plate 5 E9", "Plate 2 B8", "Plate 4 F6",
        }:
            raise ContractError("regression fixture must contain exactly the eight real hit names")
        if sorted(pin.rank for pin in self.pins) != list(range(1, 9)) or len({pin.hit for pin in self.pins}) != 8:
            raise ContractError("regression pins require unique hit names and ranks 1 through 8")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class RegressionFinding(ValidationDocument):
    hit: str
    code: str
    expected_rank: int | None
    observed_rank: int | None
    expected_tier: str | None
    observed_tier: str | None
    reason: str

    def __post_init__(self) -> None:
        for name in ("hit", "code", "reason"):
            _text(getattr(self, name), name, identity=True)
        for name in ("expected_rank", "observed_rank"):
            value = getattr(self, name)
            if value is not None:
                _integer(value, name, minimum=1)
        for name in ("expected_tier", "observed_tier"):
            value = getattr(self, name)
            if value is not None and value not in {"A", "B", "C", "D"}:
                raise ContractError("finding tiers must be A, B, C, D, or null")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class RegressionResult(ValidationDocument):
    fixture_fingerprint: str
    findings: tuple[RegressionFinding, ...] = ()
    applied_drift_reasons: tuple[DriftReason, ...] = ()
    passed: bool = True

    def __post_init__(self) -> None:
        _sha(self.fixture_fingerprint, "regression fixture_fingerprint")
        if self.passed == bool(self.findings):
            raise ContractError("regression passed flag contradicts findings")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class NegativeControlCheck(ValidationDocument):
    hit: str
    observed_tier: str
    failures: tuple[str, ...] = ()
    promiscuity_flag: str = ""
    recurrence_citation_count: int = 0
    qualifying_sets: tuple[str, ...] = ()
    passed: bool = True

    def __post_init__(self) -> None:
        _text(self.hit, "negative-control hit", identity=True)
        if self.observed_tier not in {"A", "B", "C", "D"}:
            raise ContractError("negative-control tier must be A, B, C, or D")
        _integer(self.recurrence_citation_count, "recurrence_citation_count")
        if self.passed == bool(self.failures):
            raise ContractError("negative-control passed flag contradicts failures")
        for reason in self.failures:
            _text(reason, "negative-control failure", identity=True)
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class NegativeControlResult(ValidationDocument):
    checks: tuple[NegativeControlCheck, ...]
    ablation_f8_tier: str
    passed: bool = True

    def __post_init__(self) -> None:
        if {check.hit for check in self.checks} != {"Plate 2 B8", "Plate 4 F6", "Plate 5 F8"} or len(self.checks) != 3:
            raise ContractError("negative controls require exactly B8, F6, and F8")
        if self.ablation_f8_tier not in {"A", "B", "C", "D"}:
            raise ContractError("ablation F8 tier must be A, B, C, or D")
        expected = all(check.passed for check in self.checks) and self.ablation_f8_tier == "C"
        if self.passed != expected:
            raise ContractError("negative-control overall status contradicts checks/ablation")
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class ValidationGate(ValidationDocument):
    name: str
    passed: bool
    reason: str

    def __post_init__(self) -> None:
        if self.name not in {
            "baseline_regression", "held_out_execution", "atad2_comparison",
            "negative_controls", "report_integrity",
        }:
            raise ContractError("unknown validation gate")
        _text(self.reason, "validation gate reason", identity=True)
        super().__post_init__()


@dataclass(frozen=True, kw_only=True)
class ValidationResult(ValidationDocument):
    selector: EvidenceSelector
    baseline: ExecutionLineage
    holdout: ExecutionLineage
    ablation: ExecutionLineage
    conclusions: tuple[ConclusionComparison, ...]
    atad2: Atad2Comparison
    calibration: CalibrationReport
    regression: RegressionResult
    negative_controls: NegativeControlResult
    artifacts: tuple[ArtifactBinding, ...]
    gates: tuple[ValidationGate, ...]
    passed: bool = True

    def __post_init__(self) -> None:
        if (self.baseline.stage, self.holdout.stage, self.ablation.stage) != ("baseline", "holdout", "ablation"):
            raise ContractError("overall result has incorrect real-stage identities")
        if self.holdout.status == "completed" and self.holdout.snapshot_id == self.baseline.snapshot_id:
            raise ContractError("holdout snapshot must differ from the baseline snapshot")
        if self.holdout.status == "failed":
            if self.atad2.status != "not_assessable_execution_failure" or any(
                row.outcome != "not_assessable_execution_failure" for row in self.conclusions
            ):
                raise ContractError("failed holdout cannot contain scientific survival/loss classifications")
        elif self.atad2.status == "not_assessable_execution_failure" or any(
            row.outcome == "not_assessable_execution_failure" for row in self.conclusions
        ):
            raise ContractError("completed holdout cannot contain execution-failure comparisons")
        if len({row.identity.conclusion_id for row in self.conclusions}) != len(self.conclusions):
            raise ContractError("overall result has duplicate conclusion identities")
        required_bindings = {"baseline", "holdout", "ablation", "calibration", "regression", "negative_controls"}
        if {row.stage for row in self.artifacts} != required_bindings or len(self.artifacts) != len(required_bindings):
            raise ContractError("overall result lacks unique required-stage artifact bindings")
        expected_gate_decisions = {
            "baseline_regression": self.baseline.status == "completed" and self.regression.passed,
            "held_out_execution": self.holdout.status == "completed",
            "atad2_comparison": self.atad2.status != "not_assessable_execution_failure",
            "negative_controls": self.negative_controls.passed and self.ablation.status == "completed",
            "report_integrity": self.calibration.status != "failed",
        }
        if {gate.name for gate in self.gates} != set(expected_gate_decisions) or len(self.gates) != 5:
            raise ContractError("overall result requires exactly five named independent gates")
        for gate in self.gates:
            if gate.passed != expected_gate_decisions[gate.name]:
                raise ContractError(f"contradictory {gate.name} gate decision")
        expected_passed = all(expected_gate_decisions.values())
        if self.passed != expected_passed:
            raise ContractError("overall passed flag contradicts independent gates")
        super().__post_init__()


__all__ = [
    "ATAD2_STATES", "CONCLUSION_OUTCOMES", "INCHIKEY_RE", "REQUIRED_REAL_PHASES",
    "SHA256_RE", "TARGET_RE", "VALIDATION_SCHEMA_VERSION", "ArtifactBinding",
    "Atad2Comparison", "CalibrationComparison", "CalibrationExclusions", "CalibrationReport",
    "ConclusionComparison", "ConclusionIdentity", "ConclusionReport", "DriftReason", "EvidenceKey",
    "EvidenceSelector", "ExecutionLineage", "NegativeControlCheck", "NegativeControlResult",
    "RegressionFinding", "RegressionFixture", "RegressionPin", "RegressionResult",
    "ValidationDocument", "ValidationGate", "ValidationResult", "canonical_json", "fingerprint",
]
