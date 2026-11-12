"""Versioned, JSON-safe orchestration contracts.

The contracts deliberately contain no SDK objects, SQLite handles, RDKit molecules, or
transport payloads.  Every document has an explicit schema version and a canonical
SHA-256 fingerprint.  ``from_dict`` is strict: unknown fields, missing required fields,
unknown versions and unknown state tokens are rejected rather than becoming empty work.
"""
from __future__ import annotations

import hashlib
import json
import re
import types
from collections.abc import Mapping
from dataclasses import MISSING, dataclass, field, fields, is_dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, ClassVar, Union, get_args, get_origin, get_type_hints

from .errors import ContractError

ORCHESTRATION_SCHEMA_VERSION = 1
CONTENT_KEY_FIELDS = (
    "evidence_type", "provenance_kind", "provenance_ref", "compound_id", "target_domain_id"
)
TERMINAL_RUN_STATES = frozenset({"completed", "failed", "cap_reached", "incomplete"})
RUN_STATES = frozenset({"pending", "running", "resumable", *TERMINAL_RUN_STATES})
COVERAGE_STATES = frozenset({
    "completed", "completed_empty", "tested_inactive", "inconclusive", "unmapped",
    "unsupported", "unavailable", "failed", "incomplete", "cached_without_coverage_proof",
    "no_matching_rows",
})
BATCH_STATES = frozenset({
    "completed", "completed_empty", "failed", "incomplete", "unavailable", "refused",
})
CHILD_STATES = frozenset({"pending", "running", "completed", "completed_empty", "zero_rows", "failed", "refused", "cap_reached"})
POLICY_DEFAULT = "manual_review_with_corrections.v1"
POLICY_MANUAL_ONLY = "manual_review_only.v1"
CONFLICT_POLICIES = frozenset({POLICY_DEFAULT, POLICY_MANUAL_ONLY})
_TARGET_RE = re.compile(r"^(?P<accession>[A-Z0-9]+):(?P<start>[1-9][0-9]*)-(?P<end>[1-9][0-9]*)$")
_RUN_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._:-]{0,199}$")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def canonical_json(value: object) -> str:
    """Canonical UTF-8 JSON used by all logical identities."""
    return json.dumps(to_jsonable(value), sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def fingerprint(value: object) -> str:
    return hashlib.sha256(canonical_json(value).encode("utf-8")).hexdigest()


def content_key(row: Mapping[str, object]) -> dict[str, str]:
    try:
        return {name: str(row[name]) for name in CONTENT_KEY_FIELDS}
    except KeyError as exc:
        raise ContractError(f"stable five-field content key lacks {exc.args[0]}") from exc


def normalized_scientific_rows(
    history: list[Mapping[str, object]],
    *,
    current_only: bool = False,
) -> list[dict[str, object]]:
    """Normalize ledger history without environment-local SQLite identities.

    Homology rows retain their auditable source join in ``infra_note``.  For
    content identity, replace that fresh UUID with the source row's stable
    five-field key, just as supersession is represented by successor content.
    """
    by_id = {str(row["id"]): row for row in history}
    normalized = []

    def source_content(match: re.Match[str]) -> str:
        source_id = match.group("source_id")
        source = by_id.get(source_id)
        if source is None:
            raise ContractError("homology source_row_id is absent from ledger history")
        return (
            match.group("prefix") + "source_row_content="
            + canonical_json(content_key(source))
        )

    for row in history:
        if current_only and row.get("superseded_by") is not None:
            continue
        stable = dict(row)
        successor = stable.pop("superseded_by", None)
        for key in ("id", "created_at", "run_id"):
            stable.pop(key, None)
        if successor is not None:
            if str(successor) not in by_id:
                raise ContractError("supersession successor is absent from ledger history")
            stable["superseded_by_content"] = content_key(by_id[str(successor)])
        else:
            stable["superseded_by_content"] = None
        note = stable.get("infra_note")
        if note:
            stable["infra_note"] = re.sub(
                r"(?P<prefix>(?:^| ))source_row_id=(?P<source_id>[^ ]+)",
                source_content,
                str(note),
            )
        normalized.append(stable)
    normalized.sort(key=canonical_json)
    return normalized


def to_jsonable(value: object) -> object:
    if isinstance(value, VersionedDocument):
        return {field.name: to_jsonable(getattr(value, field.name)) for field in fields(value)}
    if is_dataclass(value):
        return {field.name: to_jsonable(getattr(value, field.name)) for field in fields(value)}
    if isinstance(value, Mapping):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (tuple, list, set, frozenset)):
        values = list(value)
        if isinstance(value, (set, frozenset)):
            values.sort(key=canonical_json)
        return [to_jsonable(item) for item in values]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, datetime):
        return value.isoformat()
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise ContractError(f"{type(value).__name__} is not JSON-safe")


def _nonempty(value: object, name: str) -> None:
    if not isinstance(value, str) or not value.strip():
        raise ContractError(f"{name} must be a non-empty string")


def _integer(value: object, name: str, *, minimum: int = 0) -> None:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ContractError(f"{name} must be an integer >= {minimum}")


def _mapping(value: object, name: str) -> None:
    if not isinstance(value, Mapping):
        raise ContractError(f"{name} must be a mapping")


def _validate_hashes(value: Mapping[str, object], name: str) -> None:
    for key, digest in value.items():
        _nonempty(key, f"{name} key")
        if not isinstance(digest, str) or not _SHA256_RE.fullmatch(digest):
            raise ContractError(f"{name}.{key} must be a SHA-256 hex digest")


def _validate_iso(value: str, name: str) -> None:
    _nonempty(value, name)
    try:
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError as exc:
        raise ContractError(f"{name} must be ISO-8601") from exc
    if parsed.tzinfo is None or parsed.utcoffset() is None:
        raise ContractError(f"{name} must include a timezone")


def _convert(annotation: object, value: object) -> object:
    if annotation in (Any, object):
        return value
    origin = get_origin(annotation)
    args = get_args(annotation)
    if origin in (Union, types.UnionType):
        if value is None and type(None) in args:
            return None
        errors = []
        for option in args:
            if option is type(None):
                continue
            try:
                return _convert(option, value)
            except (ContractError, TypeError, ValueError) as exc:
                errors.append(str(exc))
        raise ContractError(f"value {value!r} does not match {annotation}: {'; '.join(errors)}")
    if isinstance(annotation, type) and issubclass(annotation, VersionedDocument):
        if not isinstance(value, Mapping):
            raise ContractError(f"{annotation.__name__} requires an object")
        return annotation.from_dict(value)
    if origin in (list, tuple, set, frozenset):
        if not isinstance(value, (list, tuple)):
            raise ContractError("expected an array")
        item_type = args[0] if args else Any
        converted = [_convert(item_type, item) for item in value]
        if origin is tuple and len(args) > 1 and args[-1] is not Ellipsis:
            if len(converted) != len(args):
                raise ContractError("fixed-length tuple has the wrong length")
            converted = [_convert(kind, item) for kind, item in zip(args, value)]
        return origin(converted)
    if origin in (dict, Mapping):
        if not isinstance(value, Mapping):
            raise ContractError("expected an object")
        key_type, item_type = args or (str, Any)
        return {_convert(key_type, key): _convert(item_type, item) for key, item in value.items()}
    if annotation is Path:
        return Path(str(value))
    if annotation in (str, int, float, bool):
        if annotation in (int, float) and isinstance(value, bool):
            raise ContractError("boolean is not a number")
        if not isinstance(value, annotation):
            raise ContractError(f"expected {annotation.__name__}, got {type(value).__name__}")
        return value
    return value


@dataclass(frozen=True, kw_only=True)
class VersionedDocument:
    schema_version: int = ORCHESTRATION_SCHEMA_VERSION
    DOCUMENT_NAME: ClassVar[str] = "document"

    def __post_init__(self) -> None:
        if self.schema_version != ORCHESTRATION_SCHEMA_VERSION:
            raise ContractError(
                f"unsupported {self.DOCUMENT_NAME} schema_version {self.schema_version!r}; "
                f"expected {ORCHESTRATION_SCHEMA_VERSION}"
            )

    def to_dict(self) -> dict[str, object]:
        result = to_jsonable(self)
        assert isinstance(result, dict)
        return result

    @classmethod
    def from_dict(cls, document: Mapping[str, object]):
        if not isinstance(document, Mapping):
            raise ContractError(f"{cls.__name__} requires a JSON object")
        field_map = {field.name: field for field in fields(cls)}
        unknown = sorted(set(document) - set(field_map))
        if unknown:
            raise ContractError(f"{cls.__name__}: unknown field(s): {', '.join(unknown)}")
        missing = sorted(
            name for name, field in field_map.items()
            if name not in document and field.default is MISSING and field.default_factory is MISSING
        )
        if missing:
            raise ContractError(f"{cls.__name__}: missing required field(s): {', '.join(missing)}")
        hints = get_type_hints(cls)
        kwargs = {
            name: _convert(hints[name], value)
            for name, value in document.items()
        }
        return cls(**kwargs)

    @property
    def fingerprint(self) -> str:
        return fingerprint(self.to_dict())

    def write_json(self, path: str | Path) -> Path:
        from .persistence import atomic_write_json
        return atomic_write_json(path, self.to_dict())


@dataclass(frozen=True)
class TargetIdentity(VersionedDocument):
    target_domain_id: str
    target_sequence: str
    uniprot_accession: str = ""
    start: int = 0
    end: int = 0

    def __post_init__(self) -> None:
        super().__post_init__()
        match = _TARGET_RE.fullmatch(self.target_domain_id)
        if match is None:
            raise ContractError("target_domain_id must be <UniProt>:<start>-<end>")
        expected_length = int(match.group("end")) - int(match.group("start")) + 1
        _nonempty(self.target_sequence, "target_sequence")
        if not self.target_sequence.isalpha() or not self.target_sequence.isupper():
            raise ContractError("target_sequence must contain uppercase amino-acid letters")
        if len(self.target_sequence) != expected_length:
            raise ContractError("target_sequence length contradicts exact target boundaries")
        accession = self.uniprot_accession or match.group("accession")
        start = self.start or int(match.group("start"))
        end = self.end or int(match.group("end"))
        if (accession, start, end) != (match.group("accession"), int(match.group("start")), int(match.group("end"))):
            raise ContractError("target identity fields contradict target_domain_id")
        object.__setattr__(self, "uniprot_accession", accession)
        object.__setattr__(self, "start", start)
        object.__setattr__(self, "end", end)
        object.__setattr__(self, "sequence_sha256", hashlib.sha256(self.target_sequence.encode()).hexdigest())

    sequence_sha256: str = ""

    def public_dict(self) -> dict[str, object]:
        """Manifest-safe target identity: exact sequence hash, never a raw confidential sequence."""
        result = self.to_dict()
        result.pop("target_sequence", None)
        return result


@dataclass(frozen=True)
class TargetScope(VersionedDocument):
    scope_id: str
    targets: tuple[TargetIdentity, ...]

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.scope_id, "scope_id")
        if not self.targets:
            raise ContractError("target scope must not be empty")
        identities = [target.target_domain_id for target in self.targets]
        if len(set(identities)) != len(identities) or identities != sorted(identities):
            raise ContractError("target scope requires sorted unique exact targets")

    def public_dict(self) -> dict[str, object]:
        result = self.to_dict()
        result["targets"] = [target.public_dict() for target in self.targets]
        return result


@dataclass(frozen=True)
class QueryScope(VersionedDocument):
    scope_id: str
    universe_id: str
    compound_ids: tuple[str, ...] = ()
    public: bool = False

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.scope_id, "scope_id")
        _nonempty(self.universe_id, "universe_id")
        if len(set(self.compound_ids)) != len(self.compound_ids) or list(self.compound_ids) != sorted(self.compound_ids):
            raise ContractError("query compound_ids must be sorted and unique")


@dataclass(frozen=True)
class DomainGroupMap(VersionedDocument):
    version: str
    groups: dict[str, tuple[str, ...]]
    curation_ref: str

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.version, "domain-group map version")
        _nonempty(self.curation_ref, "domain-group curation_ref")
        # An explicitly versioned empty map is the canonical fail-closed
        # representation of "no curated assignments"; it is not an implicit
        # similarity-derived group and can never route targeted feedback.
        seen: dict[str, str] = {}
        for group in sorted(self.groups):
            _nonempty(group, "domain-group name")
            targets = self.groups[group]
            if not targets:
                raise ContractError(f"domain group {group!r} has no targets")
            if list(targets) != sorted(set(targets)):
                raise ContractError(f"domain group {group!r} targets must be sorted and unique")
            for target in targets:
                if _TARGET_RE.fullmatch(target) is None:
                    raise ContractError(f"domain group {group!r} has invalid target {target!r}")
                if target in seen:
                    raise ContractError(f"ambiguous target mapping: {target} occurs in {seen[target]} and {group}")
                seen[target] = group
        object.__setattr__(self, "groups", {key: tuple(value) for key, value in sorted(self.groups.items())})

    def group_for(self, target_domain_id: str) -> str | None:
        matches = [group for group, targets in self.groups.items() if target_domain_id in targets]
        if len(matches) > 1:
            raise ContractError(f"ambiguous target mapping for {target_domain_id}")
        return matches[0] if matches else None


@dataclass(frozen=True)
class CoverageRecord(VersionedDocument):
    coverage_id: str
    source: str
    target_scope: TargetScope
    domain_group: str | None
    status: str
    coverage_proof: str | None = None
    record_count: int | None = None
    reason: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.coverage_id, "coverage_id")
        _nonempty(self.source, "coverage source")
        if self.status not in COVERAGE_STATES:
            raise ContractError(f"unknown acquisition coverage status {self.status!r}")
        if self.record_count is not None:
            _integer(self.record_count, "record_count")
        if self.status == "completed_empty":
            if self.domain_group is None:
                raise ContractError("completed_empty coverage requires an explicit curated domain group")
            if self.coverage_proof is None or not _SHA256_RE.fullmatch(self.coverage_proof):
                raise ContractError("completed_empty requires explicit coverage-proof SHA-256")
            if self.record_count != 0:
                raise ContractError("completed_empty requires record_count=0")
        elif self.status == "cached_without_coverage_proof" and self.coverage_proof is not None:
            raise ContractError("cached_without_coverage_proof cannot claim coverage proof")


@dataclass(frozen=True)
class CandidateBatch(VersionedDocument):
    batch_id: str
    tool: str
    source: str
    target_scope: TargetScope
    candidates: tuple[dict[str, object], ...]
    coverage: tuple[CoverageRecord, ...]
    status: str
    retrieval_provenance: dict[str, object]
    licences: dict[str, str]
    content_fingerprint: str = ""
    refusal_reason: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.batch_id, "batch_id")
        _nonempty(self.tool, "candidate tool")
        _nonempty(self.source, "candidate source")
        if self.status not in BATCH_STATES:
            raise ContractError(f"unknown candidate batch status {self.status!r}")
        if self.status == "completed_empty" and self.candidates:
            raise ContractError("completed_empty batch cannot contain candidates")
        if self.status in {"failed", "refused", "unavailable", "incomplete"} and not self.refusal_reason:
            raise ContractError(f"{self.status} batch requires refusal_reason/outcome detail")
        canonical = self.to_dict()
        canonical["content_fingerprint"] = ""
        calculated = fingerprint(canonical)
        if self.content_fingerprint and self.content_fingerprint != calculated:
            raise ContractError("candidate batch content fingerprint drift")
        object.__setattr__(self, "content_fingerprint", calculated)


@dataclass(frozen=True)
class ImmutableInput(VersionedDocument):
    name: str
    sha256: str
    version: str
    declared: bool = True

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.name, "immutable input name")
        _nonempty(self.version, "immutable input version")
        if not _SHA256_RE.fullmatch(self.sha256):
            raise ContractError("immutable input requires SHA-256")
        if not self.declared:
            raise ContractError("only explicitly declared immutable inputs are accepted")


@dataclass(frozen=True)
class EvidenceSnapshot(VersionedDocument):
    snapshot_id: str
    database_path: str
    row_digest: str
    inputs: tuple[ImmutableInput, ...]
    motif_library_version: str
    coverage: tuple[CoverageRecord, ...] = ()

    def __post_init__(self) -> None:
        super().__post_init__()
        if not _SHA256_RE.fullmatch(self.row_digest):
            raise ContractError("snapshot row_digest must be SHA-256")
        _nonempty(self.database_path, "snapshot database_path")
        _nonempty(self.motif_library_version, "snapshot motif_library_version")
        names = [item.name for item in self.inputs]
        if len(names) != len(set(names)):
            raise ContractError("snapshot input names must be unique")
        expected = self.identity_digest()
        if self.snapshot_id and self.snapshot_id != expected:
            raise ContractError("snapshot_id does not match row and immutable-input content")
        object.__setattr__(self, "snapshot_id", expected)

    def identity_digest(self) -> str:
        return fingerprint({
            "schema_version": self.schema_version,
            "row_digest": self.row_digest,
            "inputs": [item.to_dict() for item in sorted(self.inputs, key=lambda item: item.name)],
            "motif_library_version": self.motif_library_version,
            "coverage": [item.to_dict() for item in self.coverage],
        })

    @property
    def input_hashes(self) -> dict[str, str]:
        return {item.name: item.sha256 for item in self.inputs}

    def input_manifest(self) -> dict[str, object]:
        """The complete worker input view; same-pass output paths are deliberately absent."""
        return {
            "schema_version": self.schema_version,
            "snapshot_id": self.snapshot_id,
            "database_path": self.database_path,
            "row_digest": self.row_digest,
            "inputs": [item.to_dict() for item in sorted(self.inputs, key=lambda item: item.name)],
            "motif_library_version": self.motif_library_version,
            "coverage": [item.to_dict() for item in self.coverage],
        }


@dataclass(frozen=True)
class ChemotypeSupport(VersionedDocument):
    chemotype_id: str
    chemotype_version: str
    motif_library_version: str
    target_domain_id: str
    support_rows: tuple[dict[str, str], ...]

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (self.chemotype_id, self.chemotype_version, self.motif_library_version, self.target_domain_id):
            _nonempty(name, "chemotype support identity")
        if not self.support_rows:
            raise ContractError("support claim needs at least one support row")
        keys = [content_key(row) for row in self.support_rows]
        if len({canonical_json(key) for key in keys}) != len(keys):
            raise ContractError("support row content keys must be distinct")


@dataclass(frozen=True)
class RequeryRequest(VersionedDocument):
    request_id: str
    chemotype_id: str
    chemotype_version: str
    motif_library_version: str
    support_rows: tuple[dict[str, str], ...]
    source: str
    domain_group: str
    target_scope: TargetScope
    reason: str
    iteration: int
    deduplication_key: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (self.request_id, self.chemotype_id, self.chemotype_version, self.motif_library_version, self.source, self.domain_group, self.reason):
            _nonempty(name, "re-query request field")
        _integer(self.iteration, "re-query iteration", minimum=1)
        if not self.support_rows:
            raise ContractError("re-query support identifiers must not be empty")
        key = self.stable_deduplication_key()
        if self.deduplication_key and self.deduplication_key != key:
            raise ContractError("re-query deduplication key drift (iteration is excluded)")
        object.__setattr__(self, "deduplication_key", key)

    def stable_deduplication_key(self) -> str:
        return fingerprint({
            "schema_version": self.schema_version,
            "chemotype_id": self.chemotype_id,
            "chemotype_version": self.chemotype_version,
            "motif_library_version": self.motif_library_version,
            "support_rows": sorted((content_key(row) for row in self.support_rows), key=canonical_json),
            "source": self.source,
            "domain_group": self.domain_group,
            "target_scope": self.target_scope.to_dict(),
            "reason": self.reason,
        })

    def safe_summary(self) -> dict[str, object]:
        result = self.to_dict()
        result["target_scope"] = self.target_scope.public_dict()
        return result


@dataclass(frozen=True)
class RunSpec(VersionedDocument):
    name: str
    version: str
    target_scope: TargetScope
    query_scope: QueryScope
    registry_version: str
    motif_library_version: str
    domain_group_map: DomainGroupMap
    requery_cap: int
    inference_rerun_cap: int
    inputs: dict[str, str]
    conflict_policy: str = POLICY_DEFAULT
    worker_cap: int = 2
    allow_external_egress: bool = False
    run_id: str = ""
    parent_run_id: str | None = None
    external_trace_export: bool = False

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (self.name, self.version, self.registry_version, self.motif_library_version):
            _nonempty(name, "run specification field")
        _integer(self.requery_cap, "requery_cap")
        _integer(self.inference_rerun_cap, "inference_rerun_cap")
        _integer(self.worker_cap, "worker_cap", minimum=1)
        if self.worker_cap > 4:
            raise ContractError("worker_cap must be between 1 and 4")
        if self.conflict_policy not in CONFLICT_POLICIES:
            raise ContractError(f"unknown conflict policy {self.conflict_policy!r}")
        if not isinstance(self.allow_external_egress, bool) or not isinstance(self.external_trace_export, bool):
            raise ContractError("egress and trace-export flags must be boolean")
        if self.external_trace_export:
            raise ContractError("external trace export has no configured transport; offline export only")
        _validate_hashes(self.inputs, "run inputs")
        if not self.run_id:
            identity = self.to_dict()
            identity["run_id"] = ""
            object.__setattr__(self, "run_id", "run-" + fingerprint(identity)[:24])
        if not _RUN_RE.fullmatch(self.run_id):
            raise ContractError("run_id contains unsafe characters")
        for target in self.target_scope.targets:
            if self.domain_group_map.group_for(target.target_domain_id) is None:
                # Unmapped is valid and fail-closed; it simply can never route feedback.
                continue


@dataclass(frozen=True)
class ExactExperimentalKey(VersionedDocument):
    compound_id: str
    target_domain_id: str
    target_sequence: str
    evidence_type: str
    assay_method: str
    assay_observable: str
    canonical_units: str | None
    context_fingerprint: str | None = None

    @classmethod
    def from_row(cls, row: Mapping[str, object], *, context_fingerprint: str | None = None):
        units = row.get("units")
        canonical_units = None if units is None else {"µM": "uM", "μM": "uM"}.get(str(units), str(units)).strip().lower()
        context = context_fingerprint
        if context is None:
            tokens = dict(
                token.split("=", 1) for token in str(row.get("infra_note") or "").split() if "=" in token
            )
            marker = tokens.get("experimental_context")
            context = marker if marker else None
        try:
            return cls(
                compound_id=str(row["compound_id"]), target_domain_id=str(row["target_domain_id"]),
                target_sequence=str(row["target_sequence"]), evidence_type=str(row["evidence_type"]),
                assay_method=str(row["assay_method"]), assay_observable=str(row["assay_observable"]),
                canonical_units=canonical_units, context_fingerprint=context,
            )
        except KeyError as exc:
            raise ContractError(f"exact experimental key lacks {exc.args[0]}") from exc

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in ("compound_id", "target_domain_id", "target_sequence", "evidence_type", "assay_method", "assay_observable"):
            _nonempty(getattr(self, name), f"exact key {name}")
        if _TARGET_RE.fullmatch(self.target_domain_id) is None:
            raise ContractError("exact key has invalid target identity")
        if self.context_fingerprint is not None:
            _nonempty(self.context_fingerprint, "experimental context fingerprint")

    def require_arbitrable(self) -> None:
        if self.evidence_type != "direct_measurement":
            raise ContractError("measurements and inferences never arbitrate against one another")
        if self.context_fingerprint is None:
            raise ContractError("missing experimental-context fingerprint blocks automatic resolution")


@dataclass(frozen=True)
class Correction(VersionedDocument):
    correction_id: str
    predecessor_row_id: str
    expected_content_key: dict[str, str]
    replacement_row: dict[str, object]
    rationale: str
    correction_provenance: dict[str, object]
    policy_version: str = POLICY_DEFAULT
    experimental_context_fingerprint: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (self.correction_id, self.predecessor_row_id, self.rationale):
            _nonempty(name, "correction field")
        if self.policy_version not in CONFLICT_POLICIES:
            raise ContractError("unknown correction policy")
        if self.expected_content_key != content_key(self.expected_content_key):
            raise ContractError("correction expected_content_key must have exactly five fields")
        _mapping(self.replacement_row, "replacement_row")
        _mapping(self.correction_provenance, "correction_provenance")
        if not self.correction_provenance:
            raise ContractError("correction provenance is required")
        if self.experimental_context_fingerprint is not None:
            _nonempty(self.experimental_context_fingerprint, "correction experimental context fingerprint")


@dataclass(frozen=True)
class ConflictRecord(VersionedDocument):
    conflict_id: str
    exact_key: ExactExperimentalKey
    participant_row_ids: tuple[str, ...]
    participant_content_keys: tuple[dict[str, str], ...]
    status: str = "manual_review_required"
    unresolved_reason: str = "independent contradictory outcomes"

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.status not in {"manual_review_required", "resolved", "ambiguous_context", "cross_key_refused"}:
            raise ContractError(f"unknown conflict status {self.status!r}")
        _nonempty(self.conflict_id, "conflict_id")
        _nonempty(self.unresolved_reason, "unresolved_reason")
        if len(self.participant_row_ids) < 2 or len(set(self.participant_row_ids)) != len(self.participant_row_ids):
            raise ContractError("conflict requires distinct participants")
        if len(self.participant_content_keys) != len(self.participant_row_ids):
            raise ContractError("participant stable keys and row IDs differ in length")


@dataclass(frozen=True)
class CuratorDecision(VersionedDocument):
    decision_id: str
    decision_run_id: str
    policy_version: str
    winner_row_id: str
    participant_row_ids: tuple[str, ...]
    participant_content_keys: tuple[dict[str, str], ...]
    curator_identity: str
    decided_at: str
    rationale: str
    replacement_row: dict[str, object] | None = None
    experimental_context_fingerprint: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (self.decision_id, self.decision_run_id, self.winner_row_id, self.curator_identity, self.rationale):
            _nonempty(name, "curator decision field")
        _validate_iso(self.decided_at, "decided_at")
        if self.policy_version not in CONFLICT_POLICIES:
            raise ContractError("unknown decision policy")
        if self.winner_row_id not in self.participant_row_ids:
            raise ContractError("decision winner must be a participant")
        if len(set(self.participant_row_ids)) != len(self.participant_row_ids) or not self.participant_row_ids:
            raise ContractError("decision participants must be distinct")
        if len(self.participant_content_keys) != len(self.participant_row_ids):
            raise ContractError("decision stable keys and participants differ in length")
        if self.experimental_context_fingerprint is not None:
            _nonempty(self.experimental_context_fingerprint, "decision experimental context fingerprint")


@dataclass(frozen=True)
class WriteRecord(VersionedDocument):
    row_id: str
    stable_content_key: dict[str, str]
    agent: str
    child_run_id: str
    operation: str
    supersession_lineage: tuple[dict[str, str], ...] = ()

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (self.row_id, self.agent, self.child_run_id, self.operation):
            _nonempty(name, "write record field")
        if self.operation not in {"append", "inferred", "correction_winner", "decision_winner", "replay"}:
            raise ContractError(f"unknown write operation {self.operation!r}")
        if self.stable_content_key != content_key(self.stable_content_key):
            raise ContractError("write record stable key must have exactly five fields")


@dataclass(frozen=True)
class ChildOutcome(VersionedDocument):
    child_run_id: str
    parent_run_id: str
    tool: str
    phase: str
    attempt: int
    status: str
    output_fingerprint: str | None = None
    refusal_fingerprint: str | None = None
    error: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.status not in CHILD_STATES:
            raise ContractError(f"unknown child status {self.status!r}")
        _integer(self.attempt, "attempt", minimum=1)
        for name in (self.child_run_id, self.parent_run_id, self.tool, self.phase):
            _nonempty(name, "child outcome field")


@dataclass(frozen=True)
class TraceEvent(VersionedDocument):
    event_id: str
    parent_run_id: str
    child_run_id: str
    parent_span_id: str
    child_span_id: str
    tool: str
    phase: str
    attempt: int
    status: str
    started_at: str
    ended_at: str
    input_fingerprint: str
    output_fingerprint: str | None = None
    refusal_fingerprint: str | None = None
    sequence: int = 0

    def __post_init__(self) -> None:
        super().__post_init__()
        _integer(self.attempt, "trace attempt", minimum=1)
        _integer(self.sequence, "trace sequence")
        if self.status not in CHILD_STATES | {"started"}:
            raise ContractError(f"unknown trace status {self.status!r}")
        for name in (self.started_at, self.ended_at):
            _validate_iso(name, "trace timing")
        if not self.event_id:
            logical = {
                "parent_run_id": self.parent_run_id, "child_run_id": self.child_run_id,
                "tool": self.tool, "phase": self.phase, "attempt": self.attempt,
                "status": self.status,
            }
            object.__setattr__(self, "event_id", "event-" + fingerprint(logical)[:24])
        for name in (self.input_fingerprint, self.output_fingerprint, self.refusal_fingerprint):
            if name is not None and not _SHA256_RE.fullmatch(name):
                raise ContractError("trace fingerprints must be SHA-256")


@dataclass(frozen=True)
class Checkpoint(VersionedDocument):
    checkpoint_id: str
    run_id: str
    parent_run_id: str | None
    completed_phase: str
    run_fingerprint: str
    registry_fingerprint: str
    input_fingerprints: dict[str, str]
    worker_outcomes: tuple[ChildOutcome, ...]
    requery_used: int
    inference_reruns_used: int
    issued_request_keys: tuple[str, ...]
    writes: tuple[WriteRecord, ...]
    artifact_hashes: dict[str, str]
    conflict_decisions: tuple[str, ...]
    trace_position: int
    ledger_fingerprint: str
    state: str = "resumable"

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.checkpoint_id, "checkpoint_id")
        _nonempty(self.run_id, "checkpoint run_id")
        _nonempty(self.completed_phase, "completed_phase")
        _integer(self.requery_used, "requery_used")
        _integer(self.inference_reruns_used, "inference_reruns_used")
        _integer(self.trace_position, "trace_position")
        if self.state not in {"resumable", "phase_committed", "completed"}:
            raise ContractError(f"unknown checkpoint state {self.state!r}")
        for digest in (self.run_fingerprint, self.registry_fingerprint, self.ledger_fingerprint):
            if not _SHA256_RE.fullmatch(digest):
                raise ContractError("checkpoint run/registry/ledger fingerprints must be SHA-256")
        _validate_hashes(self.input_fingerprints, "checkpoint inputs")
        _validate_hashes(self.artifact_hashes, "checkpoint artifacts")
        if len(set(self.issued_request_keys)) != len(self.issued_request_keys):
            raise ContractError("checkpoint issued request keys must be unique")
        if len({write.row_id for write in self.writes}) != len(self.writes):
            raise ContractError("checkpoint has duplicate write IDs")


def _redact_private_identifiers(value: object) -> object:
    """Recursively redact identifiers in nested requests/refusals/attempts.

    Public scopes retain their audit identifiers. Private scopes use stable
    hashes regardless of whether an identifier occurs directly in a request,
    in support rows, or in a cap/refusal envelope added by a controller.
    """
    if isinstance(value, Mapping):
        redacted: dict[str, object] = {}
        for key, item in value.items():
            if key == "compound_id":
                redacted["compound_id_sha256"] = hashlib.sha256(str(item).encode()).hexdigest()
            elif key == "target_sequence":
                redacted["target_sequence_sha256"] = hashlib.sha256(str(item).encode()).hexdigest()
            else:
                redacted[str(key)] = _redact_private_identifiers(item)
        return redacted
    if isinstance(value, (list, tuple)):
        return [_redact_private_identifiers(item) for item in value]
    return value


@dataclass(frozen=True)
class RunManifest(VersionedDocument):
    run_id: str
    parent_run_id: str | None
    spec: RunSpec
    registry_version: str
    registry_fingerprint: str
    status: str
    conflict_policy: str
    worker_cap: int
    requery_cap: int
    inference_rerun_cap: int
    requery_used: int = 0
    inference_reruns_used: int = 0
    child_runs: tuple[ChildOutcome, ...] = ()
    writes: tuple[WriteRecord, ...] = ()
    coverage: tuple[CoverageRecord, ...] = ()
    requests: tuple[RequeryRequest, ...] = ()
    pending_requery_key: str | None = None
    pending_requery_iteration: int | None = None
    processed_requery_keys: tuple[str, ...] = ()
    feedback_notes: tuple[dict[str, object], ...] = ()
    refusals: tuple[dict[str, object], ...] = ()
    conflict_records: tuple[ConflictRecord, ...] = ()
    conflict_decisions: tuple[str, ...] = ()
    artifacts: dict[str, str] = field(default_factory=dict)
    checkpoints: tuple[str, ...] = ()
    completed_phases: tuple[str, ...] = ()
    inference_snapshot_id: str | None = None
    final_snapshot_id: str | None = None
    inference_publications_committed: bool = False
    feedback_terminal: bool = False
    assessment_publication_committed: bool = False
    attempted_next_operation: dict[str, object] | None = None
    exhausted_counter: str | None = None
    started_at: str = ""
    ended_at: str | None = None
    trace_export: str = "disabled"
    tool_versions: dict[str, str] = field(default_factory=dict)
    retrieval_provenance: dict[str, dict[str, object]] = field(default_factory=dict)
    licences: dict[str, str] = field(default_factory=dict)
    logical_fingerprint_override: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.run_id, "manifest run_id")
        if self.status not in RUN_STATES:
            raise ContractError(f"unknown run status {self.status!r}")
        _integer(self.worker_cap, "worker_cap", minimum=1)
        if self.worker_cap > 4:
            raise ContractError("manifest worker cap must be 1–4")
        _integer(self.requery_cap, "requery_cap")
        _integer(self.inference_rerun_cap, "inference_rerun_cap")
        _integer(self.requery_used, "requery_used")
        _integer(self.inference_reruns_used, "inference_reruns_used")
        if self.requery_used > self.requery_cap or self.inference_reruns_used > self.inference_rerun_cap:
            raise ContractError("manifest counter consumption exceeds configured cap")
        # A key may await reservation (iteration None); an iteration may never
        # exist without its corresponding evidence request key.
        if self.pending_requery_key is None and self.pending_requery_iteration is not None:
            raise ContractError("pending re-query iteration lacks its request key")
        if self.pending_requery_iteration is not None:
            _integer(self.pending_requery_iteration, "pending re-query iteration", minimum=1)
        if len(set(self.processed_requery_keys)) != len(self.processed_requery_keys):
            raise ContractError("processed re-query keys must be unique")
        known_keys = {request.deduplication_key for request in self.requests}
        if self.pending_requery_key is not None and self.pending_requery_key not in known_keys:
            raise ContractError("pending re-query key is absent from issued requests")
        if any(key not in known_keys for key in self.processed_requery_keys):
            raise ContractError("processed re-query key is absent from issued requests")
        if self.pending_requery_key in self.processed_requery_keys:
            raise ContractError("re-query cannot be both pending and processed")
        if self.status == "cap_reached":
            if self.exhausted_counter not in {"requery", "inference_rerun"} or self.attempted_next_operation is None:
                raise ContractError("cap_reached manifest needs exhausted counter and safe attempted operation")
        if self.trace_export != "disabled":
            raise ContractError("no external trace export is configured")
        if not self.started_at:
            object.__setattr__(self, "started_at", datetime.now().astimezone().isoformat())
        _validate_iso(self.started_at, "manifest started_at")
        if self.ended_at is not None:
            _validate_iso(self.ended_at, "manifest ended_at")
        if self.status in TERMINAL_RUN_STATES and self.ended_at is None:
            object.__setattr__(self, "ended_at", datetime.now().astimezone().isoformat())
        if self.conflict_policy != self.spec.conflict_policy:
            raise ContractError("manifest/spec conflict-policy mismatch")
        _validate_hashes(self.artifacts, "manifest artifacts")
        if not _SHA256_RE.fullmatch(self.registry_fingerprint):
            raise ContractError("manifest registry fingerprint must be SHA-256")
        if len({child.child_run_id for child in self.child_runs}) != len(self.child_runs):
            raise ContractError("manifest has duplicate child IDs")
        if len({write.row_id for write in self.writes}) != len(self.writes):
            raise ContractError("manifest has duplicate write IDs")
        if len(set(self.completed_phases)) != len(self.completed_phases) or any(
            phase not in {"acquisition", "curation", "inference", "feedback", "assessment"}
            for phase in self.completed_phases
        ):
            raise ContractError("manifest completed phase set is invalid")
        for snapshot_id, label in (
            (self.inference_snapshot_id, "inference"), (self.final_snapshot_id, "final"),
        ):
            if snapshot_id is not None and not _SHA256_RE.fullmatch(snapshot_id):
                raise ContractError(f"manifest {label} snapshot ID is invalid")
        if self.status == "completed" and not self.assessment_publication_committed:
            raise ContractError("completed manifest requires committed assessment artifacts")
        if self.logical_fingerprint_override and not _SHA256_RE.fullmatch(self.logical_fingerprint_override):
            raise ContractError("invalid logical fingerprint override")

    @property
    def logical_fingerprint(self) -> str:
        if self.logical_fingerprint_override:
            return self.logical_fingerprint_override
        # Local IDs, wall-clock timings, artifact paths and checkpoints cannot affect
        # scientific/run semantics across fresh ledgers or worker counts.
        writes = sorted(({
            "stable_content_key": write.stable_content_key,
            "agent": write.agent,
            "operation": write.operation,
        } for write in self.writes), key=canonical_json)
        children = sorted(({
            "tool": child.tool, "phase": child.phase, "attempt": child.attempt,
            "status": child.status, "output_fingerprint": child.output_fingerprint,
            "refusal_fingerprint": child.refusal_fingerprint,
        } for child in self.child_runs), key=canonical_json)
        return fingerprint({
            "schema_version": self.schema_version,
            "spec": {
                key: value for key, value in self.spec.to_dict().items()
                if key not in {"run_id", "parent_run_id", "worker_cap"}
            },
            "registry_version": self.registry_version,
            "registry_fingerprint": self.registry_fingerprint,
            "conflict_policy": self.conflict_policy,
            "requery_cap": self.requery_cap,
            "inference_rerun_cap": self.inference_rerun_cap,
            "requery_used": self.requery_used,
            "inference_reruns_used": self.inference_reruns_used,
            "children": children,
            "writes": writes,
            "coverage": [record.to_dict() for record in self.coverage],
            "requests": [request.safe_summary() for request in self.requests],
            "pending_requery_key": self.pending_requery_key,
            "pending_requery_iteration": self.pending_requery_iteration,
            "processed_requery_keys": sorted(self.processed_requery_keys),
            "feedback_notes": list(self.feedback_notes),
            "refusals": list(self.refusals),
            "conflict_records": sorted(({
                "exact_key": record.exact_key.to_dict(),
                "participant_content_keys": sorted(
                    (dict(key) for key in record.participant_content_keys), key=canonical_json,
                ),
                "status": record.status, "unresolved_reason": record.unresolved_reason,
            } for record in self.conflict_records), key=canonical_json),
            "conflict_decisions": sorted(self.conflict_decisions),
            "tool_versions": self.tool_versions,
            "retrieval_provenance": self.retrieval_provenance,
            "licences": self.licences,
            "artifact_content": sorted(self.artifacts.values()),
            "status": self.status,
            "attempted_next_operation": self.attempted_next_operation,
            "exhausted_counter": self.exhausted_counter,
        })

    def public_dict(self) -> dict[str, object]:
        result = self.to_dict()
        result["spec"] = self.spec.to_dict()
        result["spec"]["target_scope"] = self.spec.target_scope.public_dict()
        query_scope = self.spec.query_scope.to_dict()
        if not self.spec.query_scope.public:
            identifiers = query_scope.pop("compound_ids")
            query_scope["compound_id_sha256"] = [
                hashlib.sha256(str(identifier).encode()).hexdigest()
                for identifier in identifiers
            ]
        result["spec"]["query_scope"] = query_scope
        result["coverage"] = [
            {**record.to_dict(), "target_scope": record.target_scope.public_dict()}
            for record in self.coverage
        ]
        requests = [request.safe_summary() for request in self.requests]
        writes = [write.to_dict() for write in self.writes]
        if not self.spec.query_scope.public:
            for document in requests:
                for key in document["support_rows"]:
                    identifier = key.pop("compound_id")
                    key["compound_id_sha256"] = hashlib.sha256(str(identifier).encode()).hexdigest()
            for document in writes:
                key = document["stable_content_key"]
                identifier = key.pop("compound_id")
                key["compound_id_sha256"] = hashlib.sha256(str(identifier).encode()).hexdigest()
        result["requests"] = requests
        result["writes"] = writes
        children = []
        for child in self.child_runs:
            document = child.to_dict()
            if document.get("error") is not None:
                # Exception text can contain a raw source structure or response.
                # Keep its typed local failure auditable without exporting it.
                document["error_fingerprint"] = hashlib.sha256(
                    str(document.pop("error")).encode()
                ).hexdigest()
            children.append(document)
        result["child_runs"] = children
        safe_conflicts = []
        for record in self.conflict_records:
            document = record.to_dict()
            sequence = document["exact_key"].pop("target_sequence")
            document["exact_key"]["target_sequence_sha256"] = hashlib.sha256(
                str(sequence).encode()
            ).hexdigest()
            if not self.spec.query_scope.public:
                identifier = document["exact_key"].pop("compound_id")
                document["exact_key"]["compound_id_sha256"] = hashlib.sha256(
                    str(identifier).encode()
                ).hexdigest()
                for key in document["participant_content_keys"]:
                    identifier = key.pop("compound_id")
                    key["compound_id_sha256"] = hashlib.sha256(str(identifier).encode()).hexdigest()
            safe_conflicts.append(document)
        result["conflict_records"] = safe_conflicts
        result["logical_fingerprint"] = self.logical_fingerprint
        if not self.spec.query_scope.public:
            # Cover attempted operations and refusal support rows as well as the
            # first-class request/write fields redacted above.
            result = _redact_private_identifiers(result)
        return result


@dataclass(frozen=True)
class InferenceResult(VersionedDocument):
    snapshot_id: str
    tool: str
    status: str
    rows: tuple[dict[str, object], ...] = ()
    artifacts: dict[str, object] = field(default_factory=dict)
    error: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        _nonempty(self.snapshot_id, "inference snapshot_id")
        _nonempty(self.tool, "inference tool")
        if self.status not in {"completed", "completed_empty", "failed", "refused"}:
            raise ContractError(f"unknown inference status {self.status!r}")
        if self.status == "failed" and not self.error:
            raise ContractError("failed inference needs error")


__all__ = [name for name in list(globals()) if not name.startswith("_") and name not in {
    "annotations", "hashlib", "json", "re", "types", "Mapping", "MISSING", "dataclass",
    "fields", "is_dataclass", "datetime", "Path", "Any", "ClassVar", "Union", "get_args",
    "get_origin", "get_type_hints", "ContractError",
}]
