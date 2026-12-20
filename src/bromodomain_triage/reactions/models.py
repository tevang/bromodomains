"""Versioned reaction-source and record contracts.

Data licences describe the input distribution, never the software licence.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import re
from typing import Literal

from bromodomain_triage.orchestration.models import fingerprint

SCHEMA_VERSION = 1


def _required(**values: str) -> None:
    for name, value in values.items():
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{name} must be a non-empty string")


def _schema(version: int) -> None:
    if version != SCHEMA_VERSION:
        raise ValueError(f"unsupported reaction schema version: {version}")


@dataclass(frozen=True)
class Licence:
    token: str
    terms: str
    attribution: str

    def __post_init__(self) -> None:
        _required(token=self.token, terms=self.terms, attribution=self.attribution)


@dataclass(frozen=True)
class SourceManifest:
    source: str
    distribution: str
    revision: str
    retrieved_at: str
    source_uri: str
    sha256: str
    licence: Licence
    # Original corpus identity remains visible for redistributions and excerpts.
    origin: str
    redistribution_allowed: bool
    automated_extraction_allowed: bool
    schema_version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _schema(self.schema_version)
        _required(source=self.source, distribution=self.distribution, revision=self.revision,
                  retrieved_at=self.retrieved_at, source_uri=self.source_uri, origin=self.origin)
        if not re.fullmatch(r"[0-9a-f]{64}", self.sha256):
            raise ValueError("sha256 must be a lowercase SHA-256 digest")
        if not isinstance(self.licence, Licence):
            raise ValueError("an explicit data licence is required")
        if type(self.redistribution_allowed) is not bool or type(self.automated_extraction_allowed) is not bool:
            raise ValueError("source permissions must be explicit booleans")

    @property
    def fingerprint(self) -> str:
        return fingerprint(self)


@dataclass(frozen=True)
class SourceOutcome:
    source: str
    status: Literal["admitted", "source_refused", "source_integrity_failed", "source_unavailable"]
    reason: str
    expected_sha256: str | None = None
    observed_sha256: str | None = None
    schema_version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _schema(self.schema_version)
        _required(source=self.source, reason=self.reason)
        if self.status not in {"admitted", "source_refused", "source_integrity_failed", "source_unavailable"}:
            raise ValueError("unknown source outcome")

    @property
    def fingerprint(self) -> str:
        return fingerprint(self)


@dataclass(frozen=True)
class ReactionRecord:
    record_id: str
    record_type: Literal["reported", "text_mined", "generated"]
    source: str
    source_record_id: str
    licence: Licence
    universe_digest: str
    schema_version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _schema(self.schema_version)
        _required(record_id=self.record_id, source=self.source, source_record_id=self.source_record_id,
                  universe_digest=self.universe_digest)
        if self.record_type not in {"reported", "text_mined", "generated"}:
            raise ValueError("unknown reaction record type")
        if not isinstance(self.licence, Licence):
            raise ValueError("record-level licence required")

    @property
    def fingerprint(self) -> str:
        return fingerprint(self)


@dataclass(frozen=True)
class ReactionRun:
    run_id: str
    universe_digest: str
    sources: tuple[SourceOutcome, ...] = field(default_factory=tuple)
    schema_version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _schema(self.schema_version)
        _required(run_id=self.run_id, universe_digest=self.universe_digest)

    @property
    def fingerprint(self) -> str:
        return fingerprint(self)
