"""Experimental-section acquisition through the shared literature workflow."""
from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from hashlib import sha256

from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.citations import EuropePMCRetractionAdapter
from bromodomain_triage.literature.models import RetractionCheck, SourceDocument
from bromodomain_triage.literature.network import (
    EUROPE_PMC_HOST,
    EgressPolicy,
    EgressRefused as LiteratureEgressRefused,
    ServiceUnavailable,
)
from bromodomain_triage.literature.sources import EuropePMCSourceAdapter, SourceSnapshotStore
from bromodomain_triage.orchestration.errors import ContractError

from .adapters import AdapterEvent, CorpusRecord
from .egress import EgressRefused, EgressUnavailable, PublicResource, ReactionEgressPolicy, Sender
from .models import SourceManifest
from .sources import admit_source


@dataclass(frozen=True)
class ExperimentalArticle:
    source: SourceDocument
    retraction: RetractionCheck
    retraction_response: bytes = field(repr=False)
    manifest: SourceManifest


@dataclass(frozen=True)
class ReviewedProcedure:
    """A curator's compound-specific transcription of one cited reaction step."""

    source_content_sha256: str
    source_snapshot_fingerprint: str
    source_record_id: str
    location: str
    reviewer: str
    reaction_smiles: str
    evidence_kind: str
    reagents: tuple[str, ...] | None = None
    solvents: tuple[str, ...] | None = None
    conditions: str | None = None
    reported_yield: str | None = None
    stoichiometry: str | None = None
    year: int | None = None


Reader = Callable[[SourceDocument, bytes], Iterable[ReviewedProcedure]]


def _terms(doi: str, manifest: SourceManifest | None) -> AdapterEvent | None:
    if manifest is None:
        return AdapterEvent("terms_unavailable", doi, reason="Exact article terms and digest are required")
    outcome = admit_source(manifest)
    if outcome.status == "source_refused":
        return AdapterEvent(outcome.status, doi, reason=outcome.reason)
    return None


def _content_failure(manifest: SourceManifest, content: bytes) -> AdapterEvent | None:
    outcome = admit_source(manifest, content)
    if outcome.status != "admitted":
        return AdapterEvent(
            outcome.status, manifest.source_uri, reason=outcome.reason,
            expected_sha256=outcome.expected_sha256, observed_sha256=outcome.observed_sha256,
        )
    return None


class EuropePMCReactionAdapter:
    """Admit and snapshot exact source text before opening it to reaction review.

    The budget must be backed by the same queue file as literature bioactivity.
    The reader consumes already reviewed structured transcriptions; no engine
    output or text excerpt alone constitutes a reported compound-specific step.
    """

    def __init__(self, snapshots: SourceSnapshotStore, budget: PaperAdmissionBudget) -> None:
        self.snapshots = snapshots
        self.budget = budget

    def _checked_article(
        self, source: SourceDocument, content: bytes,
        check: RetractionCheck, raw: bytes | None, manifest: SourceManifest,
    ) -> ExperimentalArticle | AdapterEvent:
        if not check.binds(source) or check.status == "check_unavailable" or raw is None:
            return AdapterEvent("source_unavailable", source.doi, reason="Source-bound retraction check unavailable")
        if not check.publication_eligible:
            return AdapterEvent("source_refused", source.doi, reason=check.status)
        if sha256(raw).hexdigest() != check.response_sha256:
            return AdapterEvent("source_integrity_failed", source.doi, reason="Retraction response digest mismatch")
        try:
            stored = self.snapshots.save(source, content)
        except (ContractError, OSError, ServiceUnavailable):
            return AdapterEvent("source_unavailable", source.doi, reason="Verified source snapshot could not be saved")
        return ExperimentalArticle(stored, check, raw, manifest)

    def admit_cached(
        self, doi: str, manifest: SourceManifest | None, *,
        metadata: bytes, content: bytes, retraction_response: bytes | None, checked_at: str,
    ) -> ExperimentalArticle | AdapterEvent:
        failure = _terms(doi, manifest)
        if failure is not None:
            return failure
        failure = _content_failure(manifest, content)
        if failure is not None:
            return failure
        try:
            source = EuropePMCSourceAdapter().admit_cached(
                doi, metadata, content, content_uri=manifest.source_uri, retrieved_at=manifest.retrieved_at,
                licence=manifest.licence.token, terms=manifest.licence.terms,
                request_sha256=manifest.fingerprint, version=manifest.revision,
            )
            check = EuropePMCRetractionAdapter().check_cached(source, retraction_response, checked_at=checked_at)
        except (ContractError, AttributeError):
            return AdapterEvent("source_unavailable", doi, reason="Europe PMC source or review metadata could not be verified")
        return self._checked_article(source, content, check, retraction_response, manifest)

    def fetch(
        self, doi: str, manifest: SourceManifest | None, *, checked_at: str,
        egress: ReactionEgressPolicy, sender: Sender | None = None,
    ) -> ExperimentalArticle | AdapterEvent:
        failure = _terms(doi, manifest)
        if failure is not None:
            return failure
        existing_policy = EgressPolicy(
            allow_external_egress=egress.allow_external_egress,
            allowed_public_hosts=(EUROPE_PMC_HOST,),
            max_response_bytes=min(egress.max_response_bytes, 20_000_000),
            timeout_seconds=egress.timeout_seconds,
        )
        responses: dict[str, bytes] = {}

        def guarded_sender(url: str, timeout: float, limit: int) -> tuple[int, dict[str, str], bytes]:
            try:
                (raw,), _ = egress.send_batch([PublicResource(url)], sender=sender)
            except EgressRefused:
                raise LiteratureEgressRefused("Europe PMC request refused") from None
            except EgressUnavailable:
                raise ServiceUnavailable("Europe PMC request failed") from None
            if len(raw) > limit:
                raise ServiceUnavailable("Europe PMC response exceeded the configured bound")
            responses[sha256(raw).hexdigest()] = raw
            return 200, {}, raw

        try:
            source, content = EuropePMCSourceAdapter(existing_policy).fetch_with_content(
                doi, retrieved_at=manifest.retrieved_at, licence=manifest.licence.token,
                terms=manifest.licence.terms, sender=guarded_sender,
            )
            if source.retrieval.source_uri != manifest.source_uri:
                return AdapterEvent("source_integrity_failed", doi, reason="Europe PMC URI differs from pinned input")
            failure = _content_failure(manifest, content)
            if failure is not None:
                return failure
            check = EuropePMCRetractionAdapter(existing_policy).fetch(
                source, checked_at=checked_at, sender=guarded_sender,
            )
        except LiteratureEgressRefused:
            return AdapterEvent("source_refused", doi, reason="Europe PMC public request refused by egress policy")
        except (ContractError, ServiceUnavailable, AttributeError):
            return AdapterEvent("source_unavailable", doi, reason="Europe PMC source or review metadata could not be verified")
        return self._checked_article(source, content, check, responses.get(check.response_sha256), manifest)

    def read_reviewed(
        self, articles: Iterable[ExperimentalArticle], reader: Reader, *, at: str, run_id: str,
    ) -> Iterator[AdapterEvent]:
        """Run the structured reader only after shared ISO-week admission."""
        by_doi: dict[str, ExperimentalArticle] = {}
        for article in articles:
            doi = article.source.doi
            if doi in by_doi:
                raise ValueError("A reaction review batch must select one source version per DOI")
            by_doi[doi] = article
        for admission in self.budget.admit(by_doi, at=at, run_id=run_id):
            doi = admission.publication_id
            if admission.status != "admitted":
                yield AdapterEvent("review_budget_exceeded", doi, reason=admission.status)
                continue
            article = by_doi[doi]
            try:
                source = article.source
                manifest = article.manifest
                if (
                    manifest.source_uri != source.retrieval.source_uri
                    or manifest.licence.token != source.retrieval.licence
                    or manifest.licence.terms != source.retrieval.terms
                ):
                    yield AdapterEvent("source_integrity_failed", doi, reason="Source and manifest provenance differ")
                    continue
                content = self.snapshots.content(source)
                verified = EuropePMCRetractionAdapter().check_cached(
                    source, article.retraction_response,
                    checked_at=article.retraction.checked_at, endpoint=article.retraction.endpoint,
                )
                if verified != article.retraction or not verified.publication_eligible:
                    yield AdapterEvent("source_unavailable", doi, reason="Retraction receipt could not be reproduced")
                    continue
                failure = _content_failure(article.manifest, content)
                if failure is not None:
                    yield failure
                    continue
            except (ContractError, OSError, ServiceUnavailable, AttributeError):
                yield AdapterEvent("source_unavailable", doi, reason="Admitted source snapshot could not be verified")
                continue
            try:
                records = [_record(article, row, admission.event.event_id) for row in reader(source, content)]
            except (ContractError, OSError, TypeError, ValueError):
                yield AdapterEvent("parse_failure", doi, reason="Reviewed reaction transcription could not be verified")
                continue
            seen = set()
            for record in records:
                if record.source_record_id in seen:
                    yield AdapterEvent("parse_failure", record.source_location, reason="Duplicate reviewed source-record identifier")
                    break
                seen.add(record.source_record_id)
            else:
                for record in records:
                    yield AdapterEvent("record", record.source_location, record)
                yield AdapterEvent("completed", doi)


def _record(article: ExperimentalArticle, row: ReviewedProcedure, admission_id: str) -> CorpusRecord:
    if (
        not isinstance(row, ReviewedProcedure)
        or row.source_content_sha256 != article.source.content_sha256
        or row.source_snapshot_fingerprint != article.source.snapshot_fingerprint
    ):
        raise ValueError("Reviewed procedure does not bind the admitted source")
    if row.evidence_kind not in {"experimental_procedure", "reported_scheme"}:
        raise ValueError("Procedure requires compound-specific primary evidence")
    if not all(isinstance(value, str) and value.strip() for value in (row.source_record_id, row.location, row.reviewer)):
        raise ValueError("Reviewed procedure lacks source location, identifier or curator")
    roles = row.reaction_smiles.split(">")
    if len(roles) != 3 or not roles[0] or not roles[2]:
        raise ValueError("Reviewed reaction SMILES requires reactant and product sides")
    fields = {
        "publication_id": article.source.doi, "year": row.year,
        "source_content_sha256": article.source.content_sha256,
        "source_snapshot_fingerprint": article.source.snapshot_fingerprint,
        "retraction_check_fingerprint": article.retraction.check_fingerprint,
        "paper_admission_id": admission_id, "reviewer": row.reviewer,
        "evidence_kind": row.evidence_kind, "reaction_smiles": row.reaction_smiles,
        "source_roles": dict(zip(("reactants", "agents", "products"), roles, strict=True)),
        "reagents": row.reagents, "solvents": row.solvents, "conditions": row.conditions,
        "reported_yield": row.reported_yield, "stoichiometry": row.stoichiometry,
    }
    return CorpusRecord(
        article.manifest.source, f"{article.source.doi}:{row.source_record_id}",
        article.manifest.licence, row.location, row.reaction_smiles, fields, record_type="reported",
    )
