"""Strict source/candidate contracts and stable canonical fingerprints."""
from __future__ import annotations

import hashlib

import pytest

from bromodomain_triage.literature.models import (
    AcquisitionBatch,
    CitationRecord,
    ExtractionCandidate,
    RetrievalRecord,
    RetractionCheck,
    ReviewBudget,
    SourceDocument,
    SourceLocation,
    canonical_json,
    normalize_doi,
)
from bromodomain_triage.orchestration.errors import ContractError


def sha(value: bytes | str) -> str:
    if isinstance(value, str):
        value = value.encode()
    return hashlib.sha256(value).hexdigest()


def source(content: bytes = b"<article>v1</article>") -> SourceDocument:
    return SourceDocument(
        doi="HTTPS://DOI.ORG/10.1234/Public.Synthetic",
        title="Synthetic public fixture",
        container="Fixture journal",
        version="v1",
        content_sha256=sha(content),
        byte_count=len(content),
        media_type="application/xml",
        content_form="full_text_xml",
        retrieval=RetrievalRecord(
            source_uri="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC1/fullTextXML",
            retrieved_at="2026-01-05T12:00:00+00:00",
            media_type="application/xml",
            request_sha256=sha("request"),
            response_sha256=sha(content),
            licence="CC BY 4.0",
            terms="Synthetic fixture only; local processing permitted",
        ),
    )


def candidate(doc: SourceDocument | None = None, **changes: object) -> ExtractionCandidate:
    doc = doc or source()
    fields = dict(
        doi=doc.doi,
        source_content_sha256=doc.content_sha256,
        source_version=doc.version,
        source_snapshot_fingerprint=doc.snapshot_fingerprint,
        protein="BRD4",
        ligand="synthetic ligand",
        raw_smiles="CCO",
        assay_method="TR-FRET",
        assay_observable="IC50",
        relation="=",
        value=1.2,
        units="uM",
        outcome="inconclusive",
        location=SourceLocation(section="Results", paragraph=2),
        engine_name="BioMiner",
        engine_version="1.0.0",
        engine_revision="a" * 40,
        engine_run_id="fixture-run-1",
        engine_manifest_sha256=sha("manifest"),
        raw_input_sha256=doc.content_sha256,
        raw_output_sha256=sha("raw output"),
    )
    fields.update(changes)
    return ExtractionCandidate(**fields)


def test_canonical_json_fingerprints_and_doi_normalization_are_stable():
    first = candidate()
    second = candidate()
    assert canonical_json({"b": 1, "a": 2}) == '{"a":2,"b":1}'
    assert first.content_key == second.content_key
    assert first.fingerprint == second.fingerprint
    assert first.binds_source(source())
    assert normalize_doi("doi:10.1000/ABC.") == "10.1000/abc"


@pytest.mark.parametrize("doi", ["", "PMID:123", "10.1/no", "10.1234/has space"])
def test_malformed_or_missing_doi_fails(doi):
    with pytest.raises(ContractError):
        SourceDocument.from_dict({**source().to_dict(), "doi": doi})


def test_source_requires_exact_retrieval_provenance_terms_and_full_text():
    document = source().to_dict()
    document["content_form"] = "abstract"
    with pytest.raises(ContractError, match="full-text"):
        SourceDocument.from_dict(document)
    for field in ("title", "container"):
        changed = source().to_dict()
        changed[field] = ""
        with pytest.raises(ContractError):
            SourceDocument.from_dict(changed)
    changed = source().to_dict()
    changed["retrieval"]["licence"] = ""
    with pytest.raises(ContractError):
        SourceDocument.from_dict(changed)
    changed = source().to_dict()
    changed["retrieval"]["response_sha256"] = sha("other")
    with pytest.raises(ContractError, match="exact admitted content"):
        SourceDocument.from_dict(changed)


def test_digest_tampering_and_unknown_fields_fail_closed():
    changed = source().to_dict()
    changed["content_sha256"] = sha("tampered")
    with pytest.raises(ContractError, match="fingerprint drift|exact admitted content"):
        SourceDocument.from_dict(changed)
    changed = source().to_dict()
    changed["unexpected"] = True
    with pytest.raises(ContractError, match="unknown field"):
        SourceDocument.from_dict(changed)
    changed = candidate().to_dict()
    changed["value"] = 99.0
    with pytest.raises(ContractError, match="content-key drift"):
        ExtractionCandidate.from_dict(changed)


def test_missing_source_location_and_malformed_statuses_fail():
    with pytest.raises(ContractError, match="coordinates"):
        SourceLocation()
    with pytest.raises(ContractError, match="unknown acquisition status"):
        AcquisitionBatch(batch_id="b", run_id="r", tool="literature", status="empty")
    with pytest.raises(ContractError, match="completed_empty"):
        AcquisitionBatch(
            batch_id="b", run_id="r", tool="literature", status="completed_empty",
            candidates=(candidate(),),
        )
    with pytest.raises(ContractError, match="reason"):
        AcquisitionBatch(batch_id="b", run_id="r", tool="literature", status="unavailable")
    with pytest.raises(ContractError, match="unknown retraction status"):
        RetractionCheck(
            doi="10.1234/public.synthetic", source_content_sha256=sha("x"),
            source_version="v1", endpoint="https://www.ebi.ac.uk/check",
            checked_at="2026-01-05T12:00:00+00:00", status="not_retracted",
            response_sha256=sha("response"),
        )


def test_citation_and_retraction_are_bound_to_retrieved_source():
    doc = source()
    citation = CitationRecord.from_source(doc)
    assert citation.render(doc).endswith("doi:10.1234/public.synthetic")
    other = source(b"<article>v2</article>")
    with pytest.raises(ContractError, match="inconsistent"):
        citation.render(other)
    check = RetractionCheck(
        doi=doc.doi, source_content_sha256=doc.content_sha256,
        source_version=doc.version, endpoint="offline-cache",
        checked_at="2026-01-05T12:30:00+00:00",
        status="no_retraction_flag_found", response_sha256=sha("response"),
    )
    assert check.binds(doc) and check.publication_eligible
    assert not check.binds(other)


def test_candidate_engine_identity_and_nondefault_budget_are_explicit():
    with pytest.raises(ContractError, match="semantic"):
        candidate(engine_version="latest")
    with pytest.raises(ContractError, match="immutable"):
        candidate(engine_revision="main")
    with pytest.raises(ContractError, match="explicit_override"):
        ReviewBudget(papers_per_iso_week=0)
    assert ReviewBudget().papers_per_iso_week == 5
    assert ReviewBudget(papers_per_iso_week=0, explicit_override=True).papers_per_iso_week == 0
