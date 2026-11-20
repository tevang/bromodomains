"""Hash-bound curator decisions and content-invalidation gates."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

from bromodomain_triage.orchestration.errors import ContractError

from .models import (
    CitationRecord,
    ExtractionCandidate,
    LiteratureDocument,
    RetractionCheck,
    SourceDocument,
    _iso,
    _nonempty,
    _sha256,
    fingerprint,
)
from .queue import QueueEvent, ReviewQueue
from .structures import StandardizedStructure, StructureVerification
from .targets import TargetAssayBinding, TargetResolutionContext

DECISION_STATES = frozenset({"approved", "rejected", "needs_correction"})


@dataclass(frozen=True)
class CuratorChecklist(LiteratureDocument):
    source_snapshot_and_locations: bool
    target_assay_outcome_threshold: bool
    engine_identity_and_output: bool
    structure_verification: bool
    citation_retrieved: bool
    retraction_checked: bool

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (
            "source_snapshot_and_locations", "target_assay_outcome_threshold",
            "engine_identity_and_output", "structure_verification",
            "citation_retrieved", "retraction_checked",
        ):
            if not isinstance(getattr(self, name), bool):
                raise ContractError(f"curator checklist {name} must be boolean")

    @property
    def complete(self) -> bool:
        return all((
            self.source_snapshot_and_locations,
            self.target_assay_outcome_threshold,
            self.engine_identity_and_output,
            self.structure_verification,
            self.citation_retrieved,
            self.retraction_checked,
        ))


@dataclass(frozen=True)
class ReviewEvidence(LiteratureDocument):
    """Exact evidence identities a curator approved, not mutable gate states."""

    candidate_key: str
    candidate_fingerprint: str
    source_snapshot_fingerprint: str
    source_content_sha256: str
    source_location_fingerprint: str
    target_resolution_fingerprint: str
    target_assay_fingerprints: tuple[str, ...]
    engine_name: str
    engine_version: str
    engine_revision: str
    engine_manifest_sha256: str
    engine_run_id: str
    raw_output_sha256: str
    structure_verification_fingerprint: str
    citation_fingerprint: str
    retraction_check_fingerprint: str
    evidence_fingerprint: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (
            "candidate_key", "candidate_fingerprint", "source_snapshot_fingerprint",
            "source_content_sha256", "source_location_fingerprint", "target_resolution_fingerprint",
            "engine_manifest_sha256",
            "raw_output_sha256", "structure_verification_fingerprint", "citation_fingerprint",
            "retraction_check_fingerprint",
        ):
            _sha256(getattr(self, name), f"review evidence {name}")
        if not self.target_assay_fingerprints:
            raise ContractError("review evidence needs exact target/assay binding fingerprints")
        for value in self.target_assay_fingerprints:
            _sha256(value, "target/assay binding fingerprint")
        if tuple(sorted(set(self.target_assay_fingerprints))) != self.target_assay_fingerprints:
            raise ContractError("target/assay binding fingerprints must be sorted and unique")
        for name in ("engine_name", "engine_version", "engine_revision", "engine_run_id"):
            _nonempty(getattr(self, name), f"review evidence {name}")
        expected = fingerprint({**self.to_dict(), "evidence_fingerprint": ""})
        if self.evidence_fingerprint and self.evidence_fingerprint != expected:
            raise ContractError("review evidence fingerprint drift")
        object.__setattr__(self, "evidence_fingerprint", expected)

    @classmethod
    def from_records(
        cls,
        candidate: ExtractionCandidate,
        source: SourceDocument,
        standardized: StandardizedStructure,
        target_resolution: TargetResolutionContext,
        bindings: tuple[TargetAssayBinding, ...],
        verification: StructureVerification,
        citation: CitationRecord,
        retraction: RetractionCheck,
    ) -> "ReviewEvidence":
        if not candidate.binds_source(source):
            raise ContractError("review candidate does not bind the admitted source snapshot")
        if target_resolution.candidate_key != candidate.content_key:
            raise ContractError("review target resolution does not bind the extracted candidate")
        if not bindings or any(not binding.binds(candidate) for binding in bindings):
            raise ContractError("review target/assay binding is missing or stale")
        if standardized.candidate_key != candidate.content_key or not verification.binds(candidate, standardized):
            raise ContractError("review structure verification is missing or stale")
        # Rendering is the retrieved-only citation integrity check; the prose is
        # deliberately not copied into the hash-bound review record.
        citation.render(source)
        if not retraction.binds(source):
            raise ContractError("review retraction check does not bind the source version")
        return cls(
            candidate_key=candidate.content_key,
            candidate_fingerprint=candidate.fingerprint,
            source_snapshot_fingerprint=source.snapshot_fingerprint,
            source_content_sha256=source.content_sha256,
            source_location_fingerprint=candidate.location.fingerprint,
            target_resolution_fingerprint=target_resolution.fingerprint,
            target_assay_fingerprints=tuple(sorted({binding.binding_fingerprint for binding in bindings})),
            engine_name=candidate.engine_name,
            engine_version=candidate.engine_version,
            engine_revision=candidate.engine_revision,
            engine_manifest_sha256=candidate.engine_manifest_sha256,
            engine_run_id=candidate.engine_run_id,
            raw_output_sha256=candidate.raw_output_sha256,
            structure_verification_fingerprint=verification.verification_fingerprint,
            citation_fingerprint=citation.fingerprint,
            retraction_check_fingerprint=retraction.check_fingerprint,
        )

    def matches(self, other: "ReviewEvidence") -> bool:
        return self.evidence_fingerprint == other.evidence_fingerprint


@dataclass(frozen=True)
class ReviewDecision(LiteratureDocument):
    candidate_key: str
    status: str
    curator_id: str
    decided_at: str
    rationale: str
    evidence: ReviewEvidence
    checklist: CuratorChecklist
    decision_id: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        _sha256(self.candidate_key, "review candidate_key")
        if self.candidate_key != self.evidence.candidate_key:
            raise ContractError("review decision candidate/evidence identity mismatch")
        if self.status not in DECISION_STATES:
            raise ContractError("review decision must be approved, rejected or needs_correction")
        _nonempty(self.curator_id, "curator_id")
        _nonempty(self.rationale, "review rationale")
        _iso(self.decided_at, "review decided_at")
        if self.status == "approved" and not self.checklist.complete:
            raise ContractError("approval requires every individual curator confirmation")
        expected = fingerprint(self.logical_record())
        if self.decision_id and self.decision_id != expected:
            raise ContractError("review decision ID drift")
        object.__setattr__(self, "decision_id", expected)

    def logical_record(self) -> dict[str, object]:
        """Decision identity excludes wall-clock time and local queue/row IDs."""
        return {
            "schema_version": self.schema_version,
            "candidate_key": self.candidate_key,
            "status": self.status,
            "curator_id": self.curator_id,
            "rationale": self.rationale,
            "evidence": self.evidence.to_dict(),
            "checklist": self.checklist.to_dict(),
        }

    def logical_payload(self) -> dict[str, object]:
        return {"decision": self.logical_record(), "decision_id": self.decision_id}

    @classmethod
    def from_logical_payload(cls, payload: Mapping[str, object], *, decided_at: str) -> "ReviewDecision":
        if set(payload) != {"decision", "decision_id"} or not isinstance(payload["decision"], Mapping):
            raise ContractError("review decision queue payload is malformed")
        record = dict(payload["decision"])
        if "decided_at" in record or "decision_id" in record:
            raise ContractError("review decision logical payload contains non-logical fields")
        try:
            return cls.from_dict({
                **record, "decided_at": decided_at, "decision_id": str(payload["decision_id"]),
            })
        except (TypeError, ValueError) as exc:
            raise ContractError("review decision queue payload is malformed") from exc

    def authorizes(self, evidence: ReviewEvidence) -> bool:
        return self.status == "approved" and self.evidence.matches(evidence) and self.checklist.complete

    def event(self, *, run_id: str, recorded_at: str, publication_id: str) -> QueueEvent:
        return QueueEvent.create(
            "ReviewDecision",
            run_id=run_id,
            recorded_at=recorded_at,
            logical_payload=self.logical_payload(),
            publication_id=publication_id,
            candidate_key=self.candidate_key,
            decision_id=self.decision_id,
        )

    def record(self, queue: ReviewQueue, *, run_id: str, publication_id: str) -> bool:
        return queue.append(self.event(
            run_id=run_id, recorded_at=self.decided_at, publication_id=publication_id,
        ))


def primary_evidence_eligible(
    decision: ReviewDecision | None,
    evidence: ReviewEvidence,
    *,
    confidence_value: float | None,
) -> bool:
    """No unreviewed or null-confidence candidate can become primary evidence."""
    return decision is not None and confidence_value is not None and decision.authorizes(evidence)


__all__ = [
    "CuratorChecklist", "DECISION_STATES", "ReviewDecision", "ReviewEvidence",
    "primary_evidence_eligible",
]
