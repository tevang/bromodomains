"""Explicit, human-reviewed literature acquisition.

Nothing in this package is selected by the canonical triage DAG.  Production
extraction is delegated to a separately installed immutable-revision engine;
this package contains validation and adaptation boundaries, never a fallback
extractor.
"""

from .models import (
    AcquisitionBatch,
    CitationRecord,
    ExtractionCandidate,
    ImmutableInputManifest,
    LiteratureRunSpec,
    RetrievalRecord,
    RetractionCheck,
    ReviewBudget,
    SourceDocument,
    SourceLocation,
    canonical_json,
    fingerprint,
)

__all__ = [
    "AcquisitionBatch",
    "CitationRecord",
    "ExtractionCandidate",
    "ImmutableInputManifest",
    "LiteratureRunSpec",
    "RetrievalRecord",
    "RetractionCheck",
    "ReviewBudget",
    "SourceDocument",
    "SourceLocation",
    "canonical_json",
    "fingerprint",
]
