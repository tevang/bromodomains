"""Exact standardized-parent database verification and fail-closed negatives."""
from __future__ import annotations

import hashlib

import pytest

from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.literature.structures import (
    ChemicalDatabaseVerifier,
    negative_verification,
    standardize_candidate,
)
from tests.test_literature_models import candidate


def response_for(extracted, identifier=2244):
    standardized = standardize_candidate(extracted)
    return {
        "PropertyTable": {
            "Properties": [{
                "CID": identifier,
                "InChIKey": standardized.inchikey,
                "SMILES": standardized.parent_smiles,
            }]
        }
    }


def test_exact_parent_inchikey_verifies_with_database_and_response_provenance():
    extracted = candidate()
    standardized = standardize_candidate(extracted)
    result = ChemicalDatabaseVerifier().verify_cached(
        extracted, standardized, response_for(extracted), database="pubchem",
        match_type="exact_inchikey", endpoint="offline-pubchem-cache",
        retrieved_at="2026-01-06T00:00:00+00:00", request_sha256="1" * 64,
        response_sha256="2" * 64,
    )
    assert result.status == "verified"
    assert result.standardized_parent_inchikey == standardized.inchikey
    assert result.database_identifier == "CID:2244"
    assert result.retrieved_at == "2026-01-06T00:00:00+00:00"
    assert result.request_sha256 == "1" * 64 and result.response_sha256 == "2" * 64
    assert result.binds(extracted, standardized)


@pytest.mark.parametrize("match_type", ["name", "fuzzy", "substructure", "similarity", "nearest analogue"])
def test_non_exact_lookup_modes_never_verify(match_type):
    extracted = candidate(raw_smiles="CCO")
    result = ChemicalDatabaseVerifier().verify_cached(
        extracted, standardize_candidate(extracted), response_for(extracted), database="pubchem",
        match_type=match_type, endpoint="cache", retrieved_at="2026-01-06T00:00:00+00:00",
        request_sha256="1" * 64,
    )
    assert result.status == "unverified" and not result.publication_eligible


@pytest.mark.parametrize("kind", ["empty", "ambiguous", "parse", "wrong", "database_parse"])
def test_empty_ambiguous_mismatched_and_parse_failures_do_not_verify(kind):
    extracted = candidate()
    response = response_for(extracted)
    if kind == "empty":
        response["PropertyTable"]["Properties"] = []
    elif kind == "ambiguous":
        response["PropertyTable"]["Properties"].append(response["PropertyTable"]["Properties"][0])
    elif kind == "parse":
        response = b"malformed"
    elif kind == "wrong":
        response["PropertyTable"]["Properties"][0]["InChIKey"] = "BBBBBBBBBBBBBB-BBBBBBBBBB-B"
    elif kind == "database_parse":
        response["PropertyTable"]["Properties"][0]["SMILES"] = "not-a-structure"
    result = ChemicalDatabaseVerifier().verify_cached(
        extracted, standardize_candidate(extracted), response, database="pubchem",
        match_type="exact_inchikey", endpoint="cache", retrieved_at="2026-01-06T00:00:00+00:00",
        request_sha256="1" * 64,
    )
    assert not result.publication_eligible


def test_candidate_parse_failure_and_registry_no_write(monkeypatch):
    from bromodomain_triage.chemistry.errors import ChemistryError

    extracted = candidate(raw_smiles="not-a-structure")
    standardized = standardize_candidate(extracted)
    assert standardized.status == "parse_failed"
    result = negative_verification(standardized)
    assert not result.publication_eligible

    def no_write(*args, **kwargs):
        raise AssertionError("chemistry registry was written before structure verification")

    monkeypatch.setattr(CompoundRegistry, "curate", no_write)
    valid = candidate()
    verified = ChemicalDatabaseVerifier().verify_cached(
        valid, standardize_candidate(valid), response_for(valid), database="pubchem",
        match_type="exact_inchikey", endpoint="cache", retrieved_at="2026-01-06T00:00:00+00:00",
        request_sha256="1" * 64,
    )
    assert verified.status == "verified"


def test_confidential_derived_connectivity_is_refused_before_transport():
    extracted = candidate(raw_smiles="CC[C@H](O)C")
    calls = []

    def transport(*args):
        calls.append(args)
        return 200, {}, b"{}"

    result = ChemicalDatabaseVerifier().verify_live(
        extracted, standardize_candidate(extracted), database="pubchem", match_type="exact_inchikey",
        retrieved_at="2026-01-06T00:00:00+00:00", source_classification="confidential", sender=transport,
    )
    assert result.status == "refused" and calls == []


def test_cached_negative_cannot_be_silently_upgraded_and_fingerprint_detects_tamper():
    extracted = candidate()
    standardized = standardize_candidate(extracted)
    negative = ChemicalDatabaseVerifier().verify_cached(
        extracted, standardized, {"PropertyTable": {"Properties": []}}, database="pubchem",
        match_type="exact_inchikey", endpoint="old-cache", retrieved_at="2026-01-06T00:00:00+00:00",
        request_sha256="1" * 64,
    )
    assert negative.status == "unverified" and negative.retrieved_at == "2026-01-06T00:00:00+00:00"
    changed = negative.to_dict()
    changed["status"] = "verified"
    from bromodomain_triage.literature.structures import StructureVerification
    from bromodomain_triage.orchestration.errors import ContractError
    with pytest.raises(ContractError):
        StructureVerification.from_dict(changed)
