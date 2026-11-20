"""Conditional screened-library-minus-reviewed-hits inference."""
from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.targets.seed import TargetSeed, load_seed

from .models import (
    CitationRecord,
    LiteratureDocument,
    RetractionCheck,
    SourceDocument,
    _iso,
    _nonempty,
    _sha256,
    canonical_json,
    fingerprint,
    normalize_doi,
)
from .targets import resolve_domain_identity

INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
COMPARATORS = frozenset({">", ">=", "<", "<=", "=="})


@dataclass(frozen=True)
class ScreenedLibraryMember(LiteratureDocument):
    member_id: str
    standardized_parent_smiles: str | None = None
    standardized_parent_inchikey: str | None = None
    structure_verification_fingerprint: str | None = None
    screened: bool = True

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.member_id, "library member_id")
        if not isinstance(self.screened, bool):
            raise ContractError("library member screened must be boolean")
        supplied = (
            self.standardized_parent_smiles,
            self.standardized_parent_inchikey,
            self.structure_verification_fingerprint,
        )
        if any(value is not None for value in supplied) and not all(value is not None for value in supplied):
            raise ContractError("library member structure identity and verification must be complete together")
        if self.standardized_parent_smiles is not None:
            _nonempty(self.standardized_parent_smiles, "library member parent SMILES")
            if INCHIKEY_RE.fullmatch(str(self.standardized_parent_inchikey)) is None:
                raise ContractError("library member parent InChIKey is malformed")
            _sha256(self.structure_verification_fingerprint, "library member structure verification")

    @property
    def structure_resolved(self) -> bool:
        return all((
            self.standardized_parent_smiles,
            self.standardized_parent_inchikey,
            self.structure_verification_fingerprint,
        ))


@dataclass(frozen=True)
class ScreenedLibraryManifest(LiteratureDocument):
    library_name: str | None
    library_version: str
    supplier: str | None
    source_doi: str
    source_snapshot_fingerprint: str
    library_evidence: str
    members: tuple[ScreenedLibraryMember, ...]
    complete_member_list: bool
    membership_sha256: str
    licence: str
    terms: str
    retrieved_at: str
    manifest_fingerprint: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        object.__setattr__(self, "source_doi", normalize_doi(self.source_doi))
        _nonempty(self.library_version, "library_version")
        _sha256(self.source_snapshot_fingerprint, "library source snapshot")
        _nonempty(self.library_evidence, "library evidence")
        _nonempty(self.licence, "library licence")
        _nonempty(self.terms, "library terms")
        _iso(self.retrieved_at, "library retrieved_at")
        if not isinstance(self.complete_member_list, bool):
            raise ContractError("complete_member_list must be boolean")
        member_ids = tuple(member.member_id for member in self.members)
        if tuple(sorted(set(member_ids))) != member_ids:
            raise ContractError("library members must be sorted by unique member_id")
        expected_members = fingerprint([member.to_dict() for member in self.members])
        if self.membership_sha256 != expected_members:
            raise ContractError("library membership digest drift")
        expected = fingerprint({**self.to_dict(), "manifest_fingerprint": ""})
        if self.manifest_fingerprint and self.manifest_fingerprint != expected:
            raise ContractError("library manifest fingerprint drift")
        object.__setattr__(self, "manifest_fingerprint", expected)

    @classmethod
    def create(cls, **kwargs: object) -> "ScreenedLibraryManifest":
        members = tuple(kwargs.get("members", ()))
        kwargs["membership_sha256"] = fingerprint([member.to_dict() for member in members])
        return cls(**kwargs)  # type: ignore[arg-type]

    def binds_source(self, source: SourceDocument) -> bool:
        return self.source_doi == source.doi and self.source_snapshot_fingerprint == source.snapshot_fingerprint


@dataclass(frozen=True)
class ImpliedInactiveRequest(LiteratureDocument):
    manifest: ScreenedLibraryManifest
    assay_method: str
    assay_observable: str
    target_domain_id: str
    target_sequence: str
    reviewed_hit_member_ids: tuple[str, ...]
    hit_accounting_complete: bool
    reviewed_hit_decision_ids: dict[str, str] | None = None
    detection_limit_value: float | None = None
    detection_limit_comparator: str | None = None
    detection_limit_units: str | None = None
    detection_limit_relation: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in ("assay_method", "assay_observable", "target_domain_id", "target_sequence"):
            value = getattr(self, name)
            if value is not None:
                _nonempty(value, f"implied-inactive {name}")
        if not isinstance(self.hit_accounting_complete, bool):
            raise ContractError("hit_accounting_complete must be boolean")
        if tuple(sorted(set(self.reviewed_hit_member_ids))) != self.reviewed_hit_member_ids:
            raise ContractError("reviewed hit IDs must be sorted and unique")
        if self.detection_limit_value is not None and (
            isinstance(self.detection_limit_value, bool) or not isinstance(self.detection_limit_value, (int, float))
        ):
            raise ContractError("detection limit must be numeric")


@dataclass(frozen=True)
class ImpliedInactiveCandidate(LiteratureDocument):
    doi: str
    source_content_sha256: str
    source_version: str
    source_snapshot_fingerprint: str
    member_id: str
    ligand: str
    standardized_parent_smiles: str
    standardized_parent_inchikey: str
    structure_verification_fingerprint: str
    library_name: str
    library_version: str
    supplier: str
    library_manifest_fingerprint: str
    membership_sha256: str
    assay_method: str
    assay_observable: str
    target_domain_id: str
    target_sequence: str
    detection_limit_value: float
    detection_limit_comparator: str
    detection_limit_units: str
    detection_limit_relation: str
    outcome: str = "inactive"
    evidence_type: str = "library_implied_inactive"
    content_key: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        object.__setattr__(self, "doi", normalize_doi(self.doi))
        if self.outcome != "inactive" or self.evidence_type != "library_implied_inactive":
            raise ContractError("implied-inactive candidate type/outcome drift")
        for name in (
            "source_content_sha256", "source_snapshot_fingerprint", "structure_verification_fingerprint",
            "library_manifest_fingerprint", "membership_sha256",
        ):
            _sha256(getattr(self, name), f"implied-inactive {name}")
        for name in (
            "source_version", "member_id", "ligand", "standardized_parent_smiles",
            "standardized_parent_inchikey", "library_name", "library_version", "supplier",
            "assay_method", "assay_observable", "target_domain_id", "target_sequence",
            "detection_limit_comparator", "detection_limit_units", "detection_limit_relation",
        ):
            _nonempty(getattr(self, name), f"implied-inactive {name}")
        if self.detection_limit_comparator not in COMPARATORS:
            raise ContractError("unknown detection-limit comparator")
        if isinstance(self.detection_limit_value, bool) or not isinstance(self.detection_limit_value, (int, float)):
            raise ContractError("detection-limit value must be numeric")
        expected = fingerprint({**self.to_dict(), "content_key": ""})
        if self.content_key and self.content_key != expected:
            raise ContractError("implied-inactive candidate content-key drift")
        object.__setattr__(self, "content_key", expected)

    def binds_source(self, source: SourceDocument) -> bool:
        return (
            self.doi == source.doi
            and self.source_content_sha256 == source.content_sha256
            and self.source_version == source.version
            and self.source_snapshot_fingerprint == source.snapshot_fingerprint
        )


@dataclass(frozen=True)
class ImpliedInactiveBatch:
    status: str
    candidates: tuple[ImpliedInactiveCandidate, ...] = ()
    refusal_reason: str | None = None


def generate_implied_inactives(
    request: ImpliedInactiveRequest,
    source: SourceDocument,
    *,
    seed: TargetSeed | None = None,
) -> ImpliedInactiveBatch:
    """Return zero candidates with distinct reasons for every incomplete premise."""
    manifest = request.manifest
    if not manifest.library_name or not manifest.supplier:
        return ImpliedInactiveBatch("refused", refusal_reason="library_unidentified")
    if not manifest.complete_member_list or not manifest.members:
        return ImpliedInactiveBatch("refused", refusal_reason="incomplete_library_membership")
    if not manifest.binds_source(source):
        return ImpliedInactiveBatch("refused", refusal_reason="library_source_binding_mismatch")
    if any(not member.screened for member in manifest.members):
        return ImpliedInactiveBatch("refused", refusal_reason="unscreened_library_members")
    if any(not member.structure_resolved for member in manifest.members):
        return ImpliedInactiveBatch("refused", refusal_reason="unresolved_library_structures")
    limit = (
        request.detection_limit_value,
        request.detection_limit_comparator,
        request.detection_limit_units,
        request.detection_limit_relation,
    )
    if any(value is None for value in limit) or request.detection_limit_comparator not in COMPARATORS:
        return ImpliedInactiveBatch("refused", refusal_reason="detection_limit_missing_or_malformed")
    if not request.hit_accounting_complete:
        return ImpliedInactiveBatch("refused", refusal_reason="incomplete_hit_accounting")
    member_ids = {member.member_id for member in manifest.members}
    hits = set(request.reviewed_hit_member_ids)
    if not hits <= member_ids:
        return ImpliedInactiveBatch("refused", refusal_reason="reported_hit_outside_screened_library")
    decisions = request.reviewed_hit_decision_ids or {}
    if set(decisions) != hits or any(not decisions[member_id] for member_id in hits):
        return ImpliedInactiveBatch("refused", refusal_reason="reported_hit_human_review_incomplete")
    resolve_domain_identity(
        request.target_domain_id, request.target_sequence,
        load_seed() if seed is None else seed,
    )
    candidates = []
    for member in manifest.members:
        if member.member_id in hits:
            continue
        candidates.append(ImpliedInactiveCandidate(
            doi=source.doi,
            source_content_sha256=source.content_sha256,
            source_version=source.version,
            source_snapshot_fingerprint=source.snapshot_fingerprint,
            member_id=member.member_id,
            ligand=member.member_id,
            standardized_parent_smiles=str(member.standardized_parent_smiles),
            standardized_parent_inchikey=str(member.standardized_parent_inchikey),
            structure_verification_fingerprint=str(member.structure_verification_fingerprint),
            library_name=str(manifest.library_name),
            library_version=manifest.library_version,
            supplier=str(manifest.supplier),
            library_manifest_fingerprint=manifest.manifest_fingerprint,
            membership_sha256=manifest.membership_sha256,
            assay_method=request.assay_method,
            assay_observable=request.assay_observable,
            target_domain_id=request.target_domain_id,
            target_sequence=request.target_sequence,
            detection_limit_value=float(request.detection_limit_value),
            detection_limit_comparator=str(request.detection_limit_comparator),
            detection_limit_units=str(request.detection_limit_units),
            detection_limit_relation=str(request.detection_limit_relation),
        ))
    return ImpliedInactiveBatch("completed" if candidates else "completed_empty", tuple(candidates))


@dataclass(frozen=True)
class ImpliedInactiveReview(LiteratureDocument):
    candidate_key: str
    citation_fingerprint: str
    retraction_check_fingerprint: str
    status: str
    curator_id: str
    decided_at: str
    rationale: str
    member_identity_confirmed: bool
    screen_inclusion_confirmed: bool
    reported_hit_exclusion_confirmed: bool
    assay_detection_limit_confirmed: bool
    decision_id: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in ("candidate_key", "citation_fingerprint", "retraction_check_fingerprint"):
            _sha256(getattr(self, name), f"implied-inactive review {name}")
        if self.status not in {"approved", "rejected", "needs_correction"}:
            raise ContractError("unknown implied-inactive review status")
        _nonempty(self.curator_id, "implied-inactive curator")
        _nonempty(self.rationale, "implied-inactive review rationale")
        _iso(self.decided_at, "implied-inactive review decided_at")
        checks = (
            self.member_identity_confirmed, self.screen_inclusion_confirmed,
            self.reported_hit_exclusion_confirmed, self.assay_detection_limit_confirmed,
        )
        if not all(isinstance(value, bool) for value in checks):
            raise ContractError("implied-inactive review checks must be boolean")
        if self.status == "approved" and not all(checks):
            raise ContractError("implied-inactive approval requires all member/screen/hit/limit checks")
        expected = fingerprint({**self.to_dict(), "decision_id": "", "decided_at": ""})
        if self.decision_id and self.decision_id != expected:
            raise ContractError("implied-inactive review decision ID drift")
        object.__setattr__(self, "decision_id", expected)

    def authorizes(
        self,
        candidate: ImpliedInactiveCandidate,
        citation: CitationRecord,
        retraction: RetractionCheck,
    ) -> bool:
        return (
            self.status == "approved"
            and self.candidate_key == candidate.content_key
            and self.citation_fingerprint == citation.fingerprint
            and self.retraction_check_fingerprint == retraction.check_fingerprint
        )

    def logical_record(self) -> dict[str, object]:
        """Stable decision content; queue timestamps and IDs are not identity."""
        return {**self.to_dict(), "decision_id": "", "decided_at": ""}

    def logical_payload(self) -> dict[str, object]:
        return {
            "review_kind": "library_implied_inactive",
            "decision": self.logical_record(),
            "decision_id": self.decision_id,
        }

    @classmethod
    def from_logical_payload(
        cls, payload: Mapping[str, object], *, decided_at: str,
    ) -> "ImpliedInactiveReview":
        if (
            set(payload) != {"review_kind", "decision", "decision_id"}
            or payload.get("review_kind") != "library_implied_inactive"
            or not isinstance(payload["decision"], Mapping)
        ):
            raise ContractError("implied-inactive review queue payload is malformed")
        record = dict(payload["decision"])
        if record.get("decided_at") != "" or record.get("decision_id") != "":
            raise ContractError("implied-inactive logical payload contains non-logical fields")
        return cls.from_dict({
            **record, "decided_at": decided_at, "decision_id": str(payload["decision_id"]),
        })

    def record(self, queue: "ReviewQueue", *, run_id: str, publication_id: str) -> bool:
        from .queue import QueueEvent

        return queue.append(QueueEvent.create(
            "ReviewDecision", run_id=run_id, recorded_at=self.decided_at,
            publication_id=publication_id, candidate_key=self.candidate_key,
            decision_id=self.decision_id, logical_payload=self.logical_payload(),
        ))


def implied_inactive_row(
    candidate: ImpliedInactiveCandidate,
    review: ImpliedInactiveReview,
    source: SourceDocument,
    citation: CitationRecord,
    retraction: RetractionCheck,
    *,
    run_id: str,
) -> dict[str, object]:
    """Map a human-confirmed inference to canonical fields without a measurement."""
    if not candidate.binds_source(source):
        raise ContractError("implied-inactive source binding drift")
    citation.render(source)
    if not retraction.binds(source) or not retraction.publication_eligible:
        raise ContractError("implied-inactive retraction gate is not publication-eligible")
    if not review.authorizes(candidate, citation, retraction):
        raise ContractError("implied-inactive candidate lacks current human confirmation")
    stable_row_key = fingerprint({
        "kind": "literature-library-row-key.v1",
        "candidate_key": candidate.content_key,
        "target_domain_id": candidate.target_domain_id,
    })
    note = canonical_json({
        "kind": "literature_library_implied_inactive",
        "literature_row_key": stable_row_key,
        "candidate_key": candidate.content_key,
        "curator_confirmation": "literature_human_confirmed",
        "decision_id": review.decision_id,
        "library_name": candidate.library_name,
        "library_version": candidate.library_version,
        "supplier": candidate.supplier,
        "library_manifest_fingerprint": candidate.library_manifest_fingerprint,
        "membership_sha256": candidate.membership_sha256,
        "member_id": candidate.member_id,
        "structure_verification_fingerprint": candidate.structure_verification_fingerprint,
        "source_assay_method": candidate.assay_method,
        "source_assay_observable": candidate.assay_observable,
        "source_snapshot_fingerprint": candidate.source_snapshot_fingerprint,
        "citation_fingerprint": citation.fingerprint,
        "retraction_check_fingerprint": retraction.check_fingerprint,
        "detection_limit_units": candidate.detection_limit_units,
        "detection_limit_relation": candidate.detection_limit_relation,
    })
    return {
        "run_id": run_id,
        "agent": "literature-publication-coordinator",
        "started_at": review.decided_at,
        "compound_id": candidate.standardized_parent_inchikey,
        "target_domain_id": candidate.target_domain_id,
        "target_sequence": candidate.target_sequence,
        "assay_method": candidate.assay_method,
        "assay_observable": candidate.assay_observable,
        "outcome": "inactive",
        "value": None,
        "units": None,
        "threshold_value": candidate.detection_limit_value,
        "threshold_comparator": candidate.detection_limit_comparator,
        "measured_on": candidate.target_domain_id,
        "transfer_distance": None,
        "evidence_type": "library_implied_inactive",
        "confidence_value": None,
        "confidence_reason": "Human-confirmed screened-library-minus-reviewed-hits inference; no calibrated probability or direct inactivity measurement",
        "provenance_kind": "doi",
        "provenance_ref": candidate.doi,
        "infra_note": note,
    }


__all__ = [
    "ImpliedInactiveBatch", "ImpliedInactiveCandidate", "ImpliedInactiveRequest",
    "ImpliedInactiveReview", "ScreenedLibraryManifest", "ScreenedLibraryMember",
    "generate_implied_inactives", "implied_inactive_row",
]
