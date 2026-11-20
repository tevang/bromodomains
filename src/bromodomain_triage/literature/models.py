"""Strict, schema-versioned literature contracts and stable logical identities."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from datetime import datetime
from typing import Mapping

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.models import (
    VersionedDocument,
    canonical_json,
    fingerprint,
)

LITERATURE_SCHEMA_VERSION = 1
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
DOI_RE = re.compile(r"^10\.[0-9]{4,9}/\S+$", re.IGNORECASE)
SEMVER_RE = re.compile(r"^(?:0|[1-9][0-9]*)\.(?:0|[1-9][0-9]*)\.(?:0|[1-9][0-9]*)(?:[-+][0-9A-Za-z.-]+)?$")
REVISION_RE = re.compile(r"^[0-9a-f]{40,64}$")
ACQUISITION_STATES = frozenset({"completed", "completed_empty", "unavailable", "failed", "refused"})
RETRACTION_STATES = frozenset({"no_retraction_flag_found", "retracted", "withdrawn", "check_unavailable"})


def _nonempty(value: object, name: str) -> None:
    if not isinstance(value, str) or not value.strip():
        raise ContractError(f"{name} must be a non-empty string")


def _sha256(value: object, name: str) -> None:
    if not isinstance(value, str) or SHA256_RE.fullmatch(value) is None:
        raise ContractError(f"{name} must be a lowercase SHA-256 hex digest")


def _iso(value: str, name: str) -> None:
    _nonempty(value, name)
    try:
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError as exc:
        raise ContractError(f"{name} must be ISO-8601") from exc
    if parsed.tzinfo is None or parsed.utcoffset() is None:
        raise ContractError(f"{name} must include a timezone")


def normalize_doi(value: str) -> str:
    """Normalize a DOI without confusing PMID/PMCID handles for a DOI."""
    if not isinstance(value, str):
        raise ContractError("DOI must be a string")
    doi = value.strip()
    lowered = doi.casefold()
    for prefix in ("https://doi.org/", "http://doi.org/", "doi:"):
        if lowered.startswith(prefix):
            doi = doi[len(prefix):]
            break
    doi = doi.strip().rstrip(".,;")
    if DOI_RE.fullmatch(doi) is None or any(char.isspace() for char in doi):
        raise ContractError(f"invalid DOI {value!r}")
    return doi.casefold()


@dataclass(frozen=True, kw_only=True)
class LiteratureDocument(VersionedDocument):
    """Shared strict reader and canonical SHA-256 fingerprint contract."""

    schema_version: int = LITERATURE_SCHEMA_VERSION
    DOCUMENT_NAME = "literature document"


@dataclass(frozen=True)
class ImmutableInputManifest(LiteratureDocument):
    name: str
    sha256: str
    version: str
    declared: bool = True

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.name, "input name")
        _nonempty(self.version, "input version")
        _sha256(self.sha256, "input sha256")
        if not self.declared:
            raise ContractError("literature inputs must be explicitly declared")


@dataclass(frozen=True)
class ReviewBudget(LiteratureDocument):
    version: str = "review-budget.v1"
    papers_per_iso_week: int = 5
    explicit_override: bool = False

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.version, "review budget version")
        if isinstance(self.papers_per_iso_week, bool) or not isinstance(self.papers_per_iso_week, int) or self.papers_per_iso_week < 0:
            raise ContractError("papers_per_iso_week must be a non-negative integer")
        if self.papers_per_iso_week != 5 and not self.explicit_override:
            raise ContractError("a non-default review budget requires explicit_override=true")


@dataclass(frozen=True)
class SourceLocation(LiteratureDocument):
    """Engine-supplied coordinates into the admitted content snapshot."""

    section: str | None = None
    paragraph: int | None = None
    table: str | None = None
    page: int | None = None
    figure: str | None = None
    region: str | None = None
    excerpt: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        coordinates = (self.section, self.paragraph, self.table, self.page, self.figure, self.region)
        if not any(value is not None for value in coordinates):
            raise ContractError("a source location needs section/paragraph/table/page/figure/region coordinates")
        for name in ("paragraph", "page"):
            value = getattr(self, name)
            if value is not None and (isinstance(value, bool) or not isinstance(value, int) or value < 1):
                raise ContractError(f"source location {name} must be a positive integer")
        for name in ("section", "table", "figure", "region"):
            value = getattr(self, name)
            if value is not None:
                _nonempty(value, f"source location {name}")
        if self.excerpt is not None:
            if not self.excerpt.strip():
                raise ContractError("source excerpt must not be empty when present")
            if len(self.excerpt) > 1000:
                raise ContractError("source excerpt is bounded to 1000 characters")

    @property
    def depiction_region(self) -> str:
        if self.page is None or self.figure is None or self.region is None:
            raise ContractError("OCSR comparison requires page, figure and region identity")
        return f"{self.page}:{self.figure}:{self.region}"


@dataclass(frozen=True)
class RetrievalRecord(LiteratureDocument):
    source_uri: str
    retrieved_at: str
    media_type: str
    request_sha256: str
    response_sha256: str
    licence: str
    terms: str

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in ("source_uri", "media_type", "licence", "terms"):
            _nonempty(getattr(self, name), f"retrieval {name}")
        _iso(self.retrieved_at, "retrieved_at")
        _sha256(self.request_sha256, "request_sha256")
        _sha256(self.response_sha256, "response_sha256")


@dataclass(frozen=True)
class SourceDocument(LiteratureDocument):
    doi: str
    title: str
    container: str
    version: str
    content_sha256: str
    byte_count: int
    media_type: str
    content_form: str
    retrieval: RetrievalRecord
    publication_ids: dict[str, str] = field(default_factory=dict)
    excerpt_permitted: bool = False
    snapshot_fingerprint: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        object.__setattr__(self, "doi", normalize_doi(self.doi))
        for name in ("title", "container", "version", "media_type", "content_form"):
            _nonempty(getattr(self, name), f"source {name}")
        _sha256(self.content_sha256, "source content_sha256")
        if isinstance(self.byte_count, bool) or not isinstance(self.byte_count, int) or self.byte_count < 1:
            raise ContractError("source byte_count must be a positive integer")
        if self.content_form not in {"full_text_xml", "pdf"}:
            raise ContractError("only immutable full-text XML or PDF snapshots may be admitted")
        if self.media_type == "application/pdf" and self.content_form != "pdf":
            raise ContractError("PDF media type/content form mismatch")
        if self.media_type != "application/pdf" and self.content_form == "pdf":
            raise ContractError("PDF content form requires application/pdf media type")
        if self.retrieval.media_type != self.media_type:
            raise ContractError("source and retrieval media types differ")
        if self.retrieval.response_sha256 != self.content_sha256:
            raise ContractError("retrieval response must hash the exact admitted content")
        if "doi" in self.publication_ids and normalize_doi(self.publication_ids["doi"]) != self.doi:
            raise ContractError("publication DOI cross-reference contradicts source DOI")
        for name, value in self.publication_ids.items():
            _nonempty(name, "publication identifier kind")
            _nonempty(value, f"publication identifier {name}")
        expected = fingerprint({
            "schema_version": self.schema_version,
            "doi": self.doi,
            "title": self.title,
            "container": self.container,
            "version": self.version,
            "content_sha256": self.content_sha256,
            "byte_count": self.byte_count,
            "media_type": self.media_type,
            "content_form": self.content_form,
            "retrieval": self.retrieval.to_dict(),
            "publication_ids": self.publication_ids,
            "excerpt_permitted": self.excerpt_permitted,
            "snapshot_fingerprint": "",
        })
        if self.snapshot_fingerprint and self.snapshot_fingerprint != expected:
            raise ContractError("source snapshot fingerprint drift or digest tampering")
        object.__setattr__(self, "snapshot_fingerprint", expected)


@dataclass(frozen=True)
class CitationRecord(LiteratureDocument):
    doi: str
    title: str
    container: str
    source_snapshot_fingerprint: str
    retrieved_at: str

    def __post_init__(self) -> None:
        super().__post_init__()
        object.__setattr__(self, "doi", normalize_doi(self.doi))
        _nonempty(self.title, "citation title")
        _nonempty(self.container, "citation container")
        _sha256(self.source_snapshot_fingerprint, "citation source fingerprint")
        _iso(self.retrieved_at, "citation retrieved_at")

    @classmethod
    def from_source(cls, source: SourceDocument) -> "CitationRecord":
        return cls(
            doi=source.doi,
            title=source.title,
            container=source.container,
            source_snapshot_fingerprint=source.snapshot_fingerprint,
            retrieved_at=source.retrieval.retrieved_at,
        )

    def render(self, source: SourceDocument) -> str:
        """Render only the exact retrieved source; model-proposed IDs cannot call this."""
        if self.source_snapshot_fingerprint != source.snapshot_fingerprint or self.doi != source.doi:
            raise ContractError("citation identifiers/source fingerprint are inconsistent with retrieval")
        return f"{self.title}. {self.container}. doi:{self.doi}"


@dataclass(frozen=True)
class RetractionCheck(LiteratureDocument):
    doi: str
    source_content_sha256: str
    source_version: str
    endpoint: str
    checked_at: str
    status: str
    response_sha256: str
    detail: str = ""
    check_fingerprint: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        object.__setattr__(self, "doi", normalize_doi(self.doi))
        _nonempty(self.endpoint, "retraction endpoint")
        _iso(self.checked_at, "retraction checked_at")
        _sha256(self.source_content_sha256, "retraction source digest")
        _sha256(self.response_sha256, "retraction response digest")
        _nonempty(self.source_version, "retraction source_version")
        if self.status not in RETRACTION_STATES:
            raise ContractError(f"unknown retraction status {self.status!r}")
        if self.status in {"retracted", "withdrawn", "check_unavailable"} and not self.detail:
            raise ContractError(f"{self.status} retraction result requires detail")
        expected = fingerprint({
            "schema_version": self.schema_version,
            "doi": self.doi,
            "source_content_sha256": self.source_content_sha256,
            "source_version": self.source_version,
            "endpoint": self.endpoint,
            "checked_at": self.checked_at,
            "status": self.status,
            "response_sha256": self.response_sha256,
            "detail": self.detail,
            "check_fingerprint": "",
        })
        if self.check_fingerprint and self.check_fingerprint != expected:
            raise ContractError("retraction-check fingerprint drift")
        object.__setattr__(self, "check_fingerprint", expected)

    def binds(self, source: SourceDocument) -> bool:
        return (
            self.doi == source.doi
            and self.source_content_sha256 == source.content_sha256
            and self.source_version == source.version
        )

    @property
    def publication_eligible(self) -> bool:
        return self.status == "no_retraction_flag_found"


@dataclass(frozen=True)
class ExtractionCandidate(LiteratureDocument):
    """Normalized engine output; raw structure fields are never standardized here."""

    doi: str
    source_content_sha256: str
    source_version: str
    source_snapshot_fingerprint: str
    protein: str
    ligand: str
    assay_method: str
    assay_observable: str
    location: SourceLocation
    engine_name: str
    engine_version: str
    engine_revision: str
    engine_run_id: str
    engine_manifest_sha256: str
    raw_input_sha256: str
    raw_output_sha256: str
    raw_smiles: str | None = None
    depiction_sha256: str | None = None
    relation: str | None = None
    value: float | None = None
    units: str | None = None
    outcome: str = "inconclusive"
    source_outcome: str | None = None
    threshold_value: float | None = None
    threshold_comparator: str | None = None
    evidence_type: str = "direct_measurement"
    content_key: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        object.__setattr__(self, "doi", normalize_doi(self.doi))
        for name in (
            "source_version", "protein", "ligand", "assay_method", "assay_observable",
            "engine_name", "engine_version", "engine_revision", "engine_run_id",
        ):
            _nonempty(getattr(self, name), f"candidate {name}")
        for name in (
            "source_content_sha256", "source_snapshot_fingerprint", "engine_manifest_sha256",
            "raw_input_sha256", "raw_output_sha256",
        ):
            _sha256(getattr(self, name), f"candidate {name}")
        if SEMVER_RE.fullmatch(self.engine_version) is None:
            raise ContractError("candidate engine_version must be semantic")
        if REVISION_RE.fullmatch(self.engine_revision) is None:
            raise ContractError("candidate engine_revision must be immutable")
        if self.evidence_type != "direct_measurement":
            raise ContractError("engine candidates are direct measurements; implied inactives use the library contract")
        if self.outcome not in {"active", "inactive", "inconclusive"}:
            raise ContractError("unknown candidate outcome")
        if self.threshold_comparator is not None and self.threshold_comparator not in {">", ">=", "<", "<=", "=="}:
            raise ContractError("unknown candidate threshold comparator")
        if self.raw_smiles is None and self.depiction_sha256 is None:
            raise ContractError("a structure candidate needs raw SMILES or depiction identity")
        if self.raw_smiles is not None and not self.raw_smiles.strip():
            raise ContractError("raw_smiles must not be empty")
        if self.depiction_sha256 is not None:
            _sha256(self.depiction_sha256, "candidate depiction_sha256")
            # Force coordinates now so incomplete OCSR regions never enter review as eligible rows.
            self.location.depiction_region
        if (self.value is None) != (self.units is None):
            raise ContractError("candidate value and units must be supplied together or be explicitly absent")
        if (self.threshold_value is None) != (self.threshold_comparator is None):
            raise ContractError("candidate threshold value and comparator must be paired")
        if self.outcome in {"active", "inactive"} and self.threshold_value is None:
            raise ContractError("definitive candidate outcomes require the actual source threshold")
        expected = fingerprint({**self.to_dict(), "content_key": ""})
        if self.content_key and self.content_key != expected:
            raise ContractError("candidate content-key drift")
        object.__setattr__(self, "content_key", expected)

    def binds_source(self, source: SourceDocument) -> bool:
        return (
            self.doi == source.doi
            and self.source_content_sha256 == source.content_sha256
            and self.source_version == source.version
            and self.source_snapshot_fingerprint == source.snapshot_fingerprint
            and self.raw_input_sha256 == source.content_sha256
        )


@dataclass(frozen=True)
class AcquisitionBatch(LiteratureDocument):
    """Candidate-only result with failure states distinct from zero evidence."""

    batch_id: str
    run_id: str
    tool: str
    status: str
    candidates: tuple[ExtractionCandidate, ...] = ()
    reason: str | None = None
    trace_fingerprints: tuple[str, ...] = ()
    content_fingerprint: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in ("batch_id", "run_id", "tool"):
            _nonempty(getattr(self, name), f"acquisition {name}")
        if self.status not in ACQUISITION_STATES:
            raise ContractError(f"unknown acquisition status {self.status!r}")
        if self.status == "completed" and not self.candidates:
            raise ContractError("completed acquisition needs candidates; use completed_empty for a valid zero result")
        if self.status == "completed_empty" and self.candidates:
            raise ContractError("completed_empty cannot contain candidates")
        if self.status in {"failed", "refused", "unavailable"} and (self.candidates or not self.reason):
            raise ContractError(f"{self.status} acquisition needs a reason and no candidates")
        for digest in self.trace_fingerprints:
            _sha256(digest, "acquisition trace fingerprint")
        expected = fingerprint({**self.to_dict(), "content_fingerprint": ""})
        if self.content_fingerprint and self.content_fingerprint != expected:
            raise ContractError("acquisition batch fingerprint drift")
        object.__setattr__(self, "content_fingerprint", expected)


@dataclass(frozen=True)
class LiteratureRunSpec(LiteratureDocument):
    run_id: str
    source_ids: tuple[str, ...]
    inputs: tuple[ImmutableInputManifest, ...]
    engine_manifest: Mapping[str, object]
    allowed_public_hosts: tuple[str, ...] = ()
    allow_external_egress: bool = False
    review_budget: ReviewBudget = field(default_factory=ReviewBudget)
    registry_version: str = "orchestration-tools.v1"
    explicit_literature_scope: bool = True

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.run_id, "literature run_id")
        _nonempty(self.registry_version, "registry_version")
        if not self.explicit_literature_scope:
            raise ContractError("literature acquisition requires explicit literature scope")
        if not self.source_ids or tuple(sorted(set(self.source_ids))) != self.source_ids:
            raise ContractError("source_ids must be sorted, unique and non-empty")
        for source_id in self.source_ids:
            # Always require a DOI-shaped stable identity; unsupported patent/arXiv inputs fail here.
            normalize_doi(source_id)
        if len(self.allowed_public_hosts) != len(set(self.allowed_public_hosts)):
            raise ContractError("allowed public hosts must be unique")
        if not isinstance(self.allow_external_egress, bool):
            raise ContractError("allow_external_egress must be boolean")

    @property
    def logical_manifest(self) -> dict[str, object]:
        result = self.to_dict()
        result["engine_manifest"] = dict(self.engine_manifest)
        return result


__all__ = [
    "ACQUISITION_STATES", "AcquisitionBatch", "CitationRecord", "ExtractionCandidate",
    "ImmutableInputManifest", "LITERATURE_SCHEMA_VERSION", "LiteratureDocument",
    "LiteratureRunSpec", "RETRACTION_STATES", "RetrievalRecord", "RetractionCheck",
    "ReviewBudget", "SHA256_RE", "SourceDocument", "SourceLocation", "canonical_json",
    "fingerprint", "normalize_doi",
]
