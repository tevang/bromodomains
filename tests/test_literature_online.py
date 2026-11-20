"""Narrow live public-service contracts; never part of the offline suite.

These checks assert response vocabulary and request/response provenance. They do
not assert evidence counts or make any scientific/publication decision.
"""
from __future__ import annotations

from datetime import datetime, timezone
from urllib.parse import urlsplit

import pytest

pytestmark = pytest.mark.online

from bromodomain_triage.literature.citations import EuropePMCRetractionAdapter
from bromodomain_triage.literature.models import RETRACTION_STATES
from bromodomain_triage.literature.network import EUROPE_PMC_HOST, PUBCHEM_HOST, EgressPolicy
from bromodomain_triage.literature.sources import EuropePMCSourceAdapter, sha256_bytes
from bromodomain_triage.literature.structures import ChemicalDatabaseVerifier, standardize_candidate
from tests.test_literature_models import candidate, source

PUBLIC_OPEN_ACCESS_DOI = "10.1371/journal.pone.0000001"


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


@pytest.fixture(scope="module")
def public_source_and_bytes():
    adapter = EuropePMCSourceAdapter(EgressPolicy(
        allow_external_egress=True, allowed_public_hosts=(EUROPE_PMC_HOST,), timeout_seconds=60.0,
    ))
    return adapter.fetch_with_content(
        PUBLIC_OPEN_ACCESS_DOI,
        retrieved_at=now(),
        licence="Article-specific open-access licence recorded in Europe PMC",
        terms="Online contract smoke test only; no content redistribution or publication",
    )


def test_live_europe_pmc_metadata_and_exact_content_provenance(public_source_and_bytes):
    admitted, content = public_source_and_bytes
    assert admitted.doi == PUBLIC_OPEN_ACCESS_DOI
    assert admitted.title.strip() and admitted.container.strip()
    assert admitted.content_form == "full_text_xml" and admitted.content_sha256 == sha256_bytes(content)
    assert admitted.retrieval.response_sha256 == sha256_bytes(content)
    assert admitted.retrieval.request_sha256 and admitted.retrieval.retrieved_at
    assert urlsplit(admitted.retrieval.source_uri).hostname == EUROPE_PMC_HOST


def test_live_europe_pmc_retraction_vocabulary_and_binding(public_source_and_bytes):
    admitted, _content = public_source_and_bytes
    checked_at = now()
    check = EuropePMCRetractionAdapter(EgressPolicy(
        allow_external_egress=True, allowed_public_hosts=(EUROPE_PMC_HOST,), timeout_seconds=60.0,
    )).fetch(admitted, checked_at=checked_at)
    assert check.status in RETRACTION_STATES
    assert check.status == "no_retraction_flag_found", check.detail
    assert check.binds(admitted) and check.checked_at == checked_at
    assert check.endpoint == EuropePMCRetractionAdapter.endpoint_origin
    assert check.response_sha256 and check.check_fingerprint


@pytest.mark.parametrize(
    ("database", "host", "identifier_prefix"),
    [("pubchem", PUBCHEM_HOST, "CID:"), ("chembl", EUROPE_PMC_HOST, "ChEMBL:")],
)
def test_live_exact_public_chemical_identity_response(database, host, identifier_prefix):
    extracted = candidate(source())
    standardized = standardize_candidate(extracted)
    retrieved_at = now()
    verification = ChemicalDatabaseVerifier(EgressPolicy(
        allow_external_egress=True, allowed_public_hosts=(host,), timeout_seconds=60.0,
    )).verify_live(
        extracted, standardized, database=database, match_type="exact_inchikey",
        retrieved_at=retrieved_at, source_classification="public",
    )
    assert verification.status == "verified", verification.reason
    assert verification.method == f"{database}_exact_inchikey"
    assert verification.standardized_parent_inchikey == standardized.inchikey
    assert verification.database_identifier is not None
    assert verification.database_identifier.startswith(identifier_prefix)
    assert verification.endpoint is not None and urlsplit(verification.endpoint).hostname == host
    assert verification.retrieved_at == retrieved_at
    assert verification.request_sha256 and verification.response_sha256
    assert verification.binds(extracted, standardized)
