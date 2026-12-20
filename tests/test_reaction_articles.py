"""Experimental articles use explicit terms, existing retrieval, and the shared queue."""
from __future__ import annotations

import json
from dataclasses import replace
from hashlib import sha256
from urllib.parse import quote

from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.citations import EuropePMCRetractionAdapter
from bromodomain_triage.literature.queue import ReviewQueue
from bromodomain_triage.literature.sources import EuropePMCSourceAdapter, SourceSnapshotStore
from bromodomain_triage.reactions.adapters import AdapterEvent
from bromodomain_triage.reactions.articles import (
    EuropePMCReactionAdapter,
    ExperimentalArticle,
    ReviewedProcedure,
)
from bromodomain_triage.reactions.egress import ReactionEgressPolicy
from bromodomain_triage.reactions.models import Licence, SourceManifest

AT = "2026-12-20T11:00:00Z"
HOST = "www.ebi.ac.uk"
API = f"https://{HOST}/europepmc/webservices/rest"


def doi(number):
    return f"10.1234/fixture-{number}"


def article(number):
    metadata = {
        "resultList": {"result": [{
            "doi": doi(number), "pmcid": f"PMC{number}", "version": "v1",
            "title": f"Fixture paper {number}", "journalTitle": "Fixture journal", "isOpenAccess": "Y",
        }]},
    }
    content = f"<article><body>Fixture experimental text {number}</body></article>".encode()
    return SourceManifest(
        source="europe_pmc", distribution=f"Fixture paper {number}", revision="v1",
        retrieved_at=AT, source_uri=f"{API}/PMC{number}/fullTextXML",
        sha256=sha256(content).hexdigest(),
        licence=Licence("fixture-terms", "Synthetic input may be used in tests.", "Fixture authors"),
        origin="Europe PMC", redistribution_allowed=True, automated_extraction_allowed=True,
    ), json.dumps(metadata).encode(), content


def adapter(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    return EuropePMCReactionAdapter(SourceSnapshotStore(tmp_path / "sources"), PaperAdmissionBudget(queue))


def cached(acquirer, number):
    manifest, metadata, content = article(number)
    return acquirer.admit_cached(
        doi(number), manifest, metadata=metadata, content=content,
        retraction_response=metadata, checked_at=AT,
    )


def test_engine_does_not_visit_sixth_paper_and_bioactivity_uses_same_queue(tmp_path):
    acquirer = adapter(tmp_path)
    PaperAdmissionBudget(ReviewQueue(tmp_path / "queue.jsonl")).admit([doi(1)], at=AT, run_id="bioactivity")
    inputs = [cached(acquirer, number) for number in range(6, 1, -1)]
    assert all(isinstance(item, ExperimentalArticle) for item in inputs)
    calls = []

    def spy(source, content):
        calls.append(source.doi)
        assert sha256(content).hexdigest() == source.content_sha256
        return [ReviewedProcedure(
            source.content_sha256, source.snapshot_fingerprint, "f1", "Experimental, procedure 1", "fixture-curator",
            "CCO>>CC=O", "experimental_procedure",
        )]

    result = list(acquirer.read_reviewed(inputs, spy, at=AT, run_id="reaction-review"))
    assert calls == [doi(number) for number in range(2, 6)]
    assert result[-1].status == "review_budget_exceeded"
    assert result[-1].source_location == doi(6)
    records = [event.record for event in result if event.status == "record"]
    assert len(records) == 4 and all(record.record_type == "reported" for record in records)
    for record in records:
        assert record.fields["reagents"] is None
        assert record.fields["conditions"] is None
        assert record.fields["reported_yield"] is None
        assert record.fields["paper_admission_id"]
        assert record.fields["retraction_check_fingerprint"]
        assert record.licence.token == "fixture-terms"
    assert len(acquirer.budget.queue.events()) == 6


def test_cached_source_terms_and_retraction_fail_closed(tmp_path):
    acquirer = adapter(tmp_path)
    manifest, metadata, content = article(1)
    args = {"metadata": metadata, "content": content, "checked_at": AT}
    missing = acquirer.admit_cached(doi(1), None, retraction_response=metadata, **args)
    assert missing.status == "terms_unavailable"
    mismatch = acquirer.admit_cached(
        doi(1), replace(manifest, sha256="0" * 64), retraction_response=metadata, **args,
    )
    assert mismatch.status == "source_integrity_failed"
    absent = acquirer.admit_cached(doi(1), manifest, retraction_response=None, **args)
    assert absent.status == "source_unavailable"
    response = metadata.replace(b'"isOpenAccess": "Y"', b'"pubTypeList": {"pubType": ["retracted"]}')
    retracted = acquirer.admit_cached(doi(1), manifest, retraction_response=response, **args)
    assert retracted.status == "source_refused" and retracted.reason == "retracted"
    assert not acquirer.snapshots.root.exists()


def test_unbound_review_never_emits_a_reported_reaction(tmp_path):
    acquirer = adapter(tmp_path)
    item = cached(acquirer, 1)

    def wrong_source(source, content):
        return [ReviewedProcedure(
            source.content_sha256, "0" * 64, "f1", "Experimental", "fixture-curator",
            "CCO>>CC=O", "experimental_procedure",
        )]

    result, = acquirer.read_reviewed([item], wrong_source, at=AT, run_id="reaction-review")
    assert result.status == "parse_failure" and result.record is None


def test_live_requests_use_existing_retrieval_and_retraction_adapters(tmp_path, monkeypatch):
    acquirer = adapter(tmp_path)
    manifest, metadata, content = article(1)
    normalized_doi = quote(doi(1), safe="")
    search = f"{API}/search?query=DOI:{normalized_doi}&format=json"
    retraction = f"{API}/search?query={quote(f'DOI:{doi(1)}', safe='')}&format=json&resultType=core"
    responses = {search: metadata, manifest.source_uri: content, retraction: metadata}
    policy = ReactionEgressPolicy(
        allow_external_egress=True, allowed_public_hosts={HOST}, public_urls=responses.keys(),
    )
    calls = []
    reused = []
    source_method = EuropePMCSourceAdapter.fetch_with_content
    retraction_method = EuropePMCRetractionAdapter.fetch

    def source_spy(self, *args, **kwargs):
        reused.append("source")
        return source_method(self, *args, **kwargs)

    def retract_spy(self, *args, **kwargs):
        reused.append("retraction")
        return retraction_method(self, *args, **kwargs)

    def sender(url, timeout, bound):
        calls.append(url)
        return 200, responses[url]

    monkeypatch.setattr(EuropePMCSourceAdapter, "fetch_with_content", source_spy)
    monkeypatch.setattr(EuropePMCRetractionAdapter, "fetch", retract_spy)
    assert acquirer.fetch(doi(1), None, checked_at=AT, egress=policy, sender=sender).status == "terms_unavailable"
    assert calls == reused == []
    result = acquirer.fetch(doi(1), manifest, checked_at=AT, egress=policy, sender=sender)
    assert isinstance(result, ExperimentalArticle), result
    assert reused == ["source", "retraction"]
    assert calls == [search, manifest.source_uri, retraction]
    assert acquirer.snapshots.content(result.source) == content

    missing_url = replace(policy, public_urls={search})
    refused = acquirer.fetch(doi(1), manifest, checked_at=AT, egress=missing_url, sender=sender)
    assert isinstance(refused, AdapterEvent) and refused.status == "source_refused"
    assert calls == [search, manifest.source_uri, retraction, search]
