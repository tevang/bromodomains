"""Same-depiction independent OCSR agreement and disagreement dominance."""
from __future__ import annotations

from bromodomain_triage.literature.acquisition import OCSRReading
from bromodomain_triage.literature.models import SourceLocation
from bromodomain_triage.literature.structures import (
    ChemicalDatabaseVerifier,
    standardize_candidate,
    verify_independent_ocsr,
)
from tests.test_literature_models import candidate, sha
from tests.test_literature_structures import response_for


def depicted():
    return candidate(
        location=SourceLocation(page=4, figure="Figure 1", region="panel B"),
        raw_smiles="CCO",
        depiction_sha256=sha("exact depiction bytes"),
    )


def reading(extracted, name, revision, smiles, **changes):
    fields = dict(
        distribution=name,
        engine_version="1.0.0",
        source_revision=revision,
        manifest_sha256=sha(name + revision),
        engine_run_id="run-" + name,
        source_content_sha256=extracted.source_content_sha256,
        depiction_sha256=extracted.depiction_sha256,
        depiction_region=extracted.location.depiction_region,
        raw_smiles=smiles,
        raw_output_sha256=sha(name + smiles),
    )
    fields.update(changes)
    return OCSRReading(**fields)


def test_canonical_same_depiction_agreement_proceeds_to_review_with_both_versioned_outputs():
    extracted = depicted()
    primary = reading(extracted, "MARCUS DECIMER", "a" * 40, "CCO")
    secondary = reading(extracted, "MARCUS MolScribe", "b" * 40, "OCC")
    verified = verify_independent_ocsr(extracted, standardize_candidate(extracted), primary, secondary)
    assert verified.status == "verified" and verified.publication_eligible
    assert verified.method == "independent_ocsr"
    assert verified.primary_reading["raw_smiles"] == "CCO"
    assert verified.secondary_reading["raw_smiles"] == "OCC"
    assert verified.primary_reading_fingerprint == primary.fingerprint
    assert verified.secondary_reading_fingerprint == secondary.fingerprint


def test_disagreement_dominates_exact_database_match_and_retains_both_outputs():
    extracted = depicted()
    standardized = standardize_candidate(extracted)
    primary = reading(extracted, "MARCUS DECIMER", "a" * 40, "CCO")
    secondary = reading(extracted, "MARCUS MolScribe", "b" * 40, "CCN")
    database_match = ChemicalDatabaseVerifier().verify_cached(
        extracted, standardized, response_for(extracted), database="pubchem", match_type="exact_inchikey",
        endpoint="offline-cache", retrieved_at="2026-01-06T00:00:00+00:00", request_sha256="1" * 64,
    )
    assert database_match.status == "verified"
    result = verify_independent_ocsr(
        extracted, standardized, primary, secondary, database_verification=database_match,
    )
    assert result.status == "ocsr_disagreement"
    assert result.reason == "ocsr_disagreement"
    assert not result.publication_eligible
    assert result.primary_reading["engine_version"] == "1.0.0"
    assert result.secondary_reading["raw_smiles"] == "CCN"


def test_different_depiction_or_nonindependent_engines_cannot_verify():
    extracted = depicted()
    primary = reading(extracted, "MARCUS DECIMER", "a" * 40, "CCO")
    same_engine = reading(extracted, "MARCUS DECIMER", "a" * 40, "CCO")
    assert verify_independent_ocsr(extracted, standardize_candidate(extracted), primary, same_engine).status == "unverified"
    other = reading(extracted, "MARCUS MolScribe", "b" * 40, "CCO", depiction_region="4:Figure 1:other")
    assert verify_independent_ocsr(extracted, standardize_candidate(extracted), primary, other).status == "unverified"
