"""Citation/retraction integrity including malformed responses and outages."""
from __future__ import annotations

import pytest

from bromodomain_triage.literature.citations import EuropePMCRetractionAdapter, render_primary_citation
from bromodomain_triage.literature.models import CitationRecord
from bromodomain_triage.literature.network import EUROPE_PMC_HOST, ClassifiedPayload, EgressPolicy
from bromodomain_triage.orchestration.errors import ContractError
from tests.test_literature_sources import metadata
from tests.test_literature_models import source

AT = "2026-01-05T13:00:00+00:00"


def check_for(pub_types=(), correction_types=(), doc=None):
    doc = doc or source()
    response = metadata(doc.doi)
    result = response["resultList"]["result"][0]
    if pub_types:
        result["pubTypeList"] = {"pubType": list(pub_types)}
    if correction_types:
        result["commentCorrectionList"] = {
            "commentCorrection": [{"type": value, "id": "linked"} for value in correction_types]
        }
    return EuropePMCRetractionAdapter().check_cached(doc, response, checked_at=AT)


def test_success_vocabulary_is_no_retraction_flag_found_and_citation_retrieved_only():
    doc = source()
    check = check_for(("journal article",), doc=doc)
    assert check.status == "no_retraction_flag_found"
    citation = CitationRecord.from_source(doc)
    assert render_primary_citation(doc, citation, check).startswith("Synthetic public fixture.")
    fabricated = CitationRecord(
        doi="10.9999/not-retrieved", title="not retrieved", container="none",
        source_snapshot_fingerprint="0" * 64, retrieved_at=AT,
    )
    with pytest.raises(ContractError, match="inconsistent"):
        citation_render = CitationRecord.from_source(doc)
        citation_render.render(source(b"<article>other</article>"))
    with pytest.raises(ContractError):
        fabricated.render(doc)


@pytest.mark.parametrize("pub_types,expected", [
    (("retracted-publication",), "retracted"),
    (("journal article",), "no_retraction_flag_found"),
])
def test_explicit_retraction_vocabulary_controls_eligibility(pub_types, expected):
    doc = source()
    check = check_for(pub_types, doc=doc)
    assert check.status == expected
    if not check.publication_eligible:
        with pytest.raises(ContractError):
            render_primary_citation(doc, CitationRecord.from_source(doc), check)


def test_withdrawal_link_and_unknown_correction_vocabulary_are_not_success():
    assert check_for(correction_types=("withdrawn",)).status == "withdrawn"
    assert check_for(correction_types=("mystery-link",)).status == "check_unavailable"


def test_malformed_and_inconsistent_identifier_responses_fail_closed():
    doc = source()
    adapter = EuropePMCRetractionAdapter()
    assert adapter.check_cached(doc, b"not json", checked_at=AT).status == "check_unavailable"
    mismatched = metadata("10.9999/other")
    assert adapter.check_cached(doc, mismatched, checked_at=AT).status == "check_unavailable"
    unrelated_version = source(b"<article>v2</article>")
    valid = check_for(doc=doc)
    assert not valid.binds(unrelated_version)
    with pytest.raises(ContractError, match="version/content"):
        render_primary_citation(unrelated_version, CitationRecord.from_source(unrelated_version), valid)


def test_outage_returns_typed_unavailable_and_no_citation_or_transport_fallback():
    doc = source()
    policy = EgressPolicy(allow_external_egress=True, allowed_public_hosts=(EUROPE_PMC_HOST,))
    calls = []

    def outage(url, timeout, bound):
        calls.append(url)
        raise OSError("synthetic outage containing no service secret")

    check = EuropePMCRetractionAdapter(policy).fetch(doc, checked_at=AT, sender=outage)
    assert len(calls) == 1
    assert check.status == "check_unavailable"
    assert check.detail == "retraction_service_unavailable"
    with pytest.raises(ContractError, match="retraction_check_unavailable"):
        render_primary_citation(doc, CitationRecord.from_source(doc), check)
