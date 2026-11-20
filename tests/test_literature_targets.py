"""Exact target/domain identity and source-faithful outcome/threshold binding."""
from __future__ import annotations

import pytest

from bromodomain_triage.literature.targets import (
    TargetAssayBinding,
    TargetResolutionContext,
    resolve_target_assay,
    validate_target_bindings,
)
from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.targets.constructs import Construct
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import AmbiguousTargetError, TargetSeed
from tests.test_literature_models import candidate


def domain(accession="Q00001", start=1, end=3, sequence="AAA"):
    return DomainTarget(
        accession=accession, start=start, end=end, domain_sequence=sequence,
        organism="Homo sapiens", protein_name="Synthetic bromodomain protein",
        interpro_match_id="IPR001487", source="synthetic public fixture",
        retrieved_at="2026-01-01", gene_names=("BRD4", "SHARED"),
    )


def seed(*records):
    return TargetSeed(schema_version=1, built_at="2026-01-01", retrieval_date="2026-01-01", records=records)


def test_protein_with_two_domains_cannot_become_unrestricted_full_confidence_row():
    extracted = candidate(assay_method="TR-FRET on full-length protein")
    bindings = resolve_target_assay(extracted, seed(domain(), domain(start=10, end=12, sequence="CCC")))
    assert len(bindings) == 2
    assert {binding.attribution_flag for binding in bindings} == {"domain_attribution_unverified"}
    assert {binding.confidence_cap for binding in bindings} == {0.5}
    assert all(binding.target_sequence in {"AAA", "CCC"} for binding in bindings)


@pytest.mark.parametrize(
    ("assay", "ordinal", "sequence"),
    [("BRD4-BD1 TR-FRET", 1, "AAA"), ("BRD4 second bromodomain TR-FRET", 2, "CCC")],
)
def test_one_named_ordinal_resolves_only_the_actual_curated_domain(assay, ordinal, sequence):
    extracted = candidate(assay_method=assay)
    bindings = resolve_target_assay(
        extracted, seed(domain(), domain(start=10, end=12, sequence="CCC")),
    )
    assert len(bindings) == 1
    assert bindings[0].target_domain_id == f"Q00001:{1 if ordinal == 1 else 10}-{3 if ordinal == 1 else 12}"
    assert bindings[0].target_sequence == sequence
    assert bindings[0].attribution_flag is None
    assert bindings[0].confidence_cap is None


@pytest.mark.parametrize("assay", [
    "BRD4-BD1,2 by FRET",
    "binding of the two tandem bromodomains",
    "first and second bromodomains of BRD4",
])
def test_tandem_or_multi_ordinal_readouts_remain_flagged_and_capped(assay):
    extracted = candidate(assay_method=assay)
    bindings = resolve_target_assay(
        extracted, seed(domain(), domain(start=10, end=12, sequence="CCC")),
    )
    assert len(bindings) == 2
    assert {binding.attribution_flag for binding in bindings} == {"domain_attribution_unverified"}
    assert {binding.confidence_cap for binding in bindings} == {0.5}


def test_named_ordinal_outside_curated_architecture_cannot_claim_exact_attribution():
    extracted = candidate(assay_method="BRD4-BD3 TR-FRET")
    bindings = resolve_target_assay(
        extracted, seed(domain(), domain(start=10, end=12, sequence="CCC")),
    )
    assert len(bindings) == 2
    assert all(binding.attribution_flag == "domain_attribution_unverified" for binding in bindings)
    assert all(binding.confidence_cap == 0.5 for binding in bindings)


def test_exact_curated_domain_and_construct_flags_and_caps_are_preserved():
    extracted = candidate(assay_method="BRD4 bromodomain 1 TR-FRET")
    bad_construct = Construct(
        construct_id="construct-1", accession="Q00001", start=2, end=3,
        source="synthetic source construct",
    )
    binding = resolve_target_assay(
        extracted, seed(domain(), domain(start=10, end=12, sequence="CCC")),
        target_domain_id="Q00001:1-3", constructs=(bad_construct,),
    )[0]
    assert binding.target_domain_id == "Q00001:1-3"
    assert binding.construct_flag == "construct_does_not_span_domain"
    assert binding.confidence_cap == 0.5
    with pytest.raises(ContractError, match="curated architecture"):
        resolve_target_assay(extracted, seed(domain()), target_domain_id="Q00001:4-8")


def test_typed_resolution_context_round_trip_recomputes_construct_flags_exactly():
    extracted = candidate(assay_method="BRD4 bromodomain 1 TR-FRET")
    truncated = Construct(
        construct_id="construct-1", accession="Q00001", start=2, end=3,
        source="synthetic source construct",
    )
    context = TargetResolutionContext.for_candidate(
        extracted, target_domain_id="Q00001:1-3", constructs=(truncated,),
    )
    restored = TargetResolutionContext.from_dict(context.to_dict())
    assert restored == context
    curated = seed(domain(), domain(start=10, end=12, sequence="CCC"))
    bindings = restored.resolve(extracted, curated)
    assert len(bindings) == 1
    assert bindings[0].construct_flag == "construct_does_not_span_domain"
    assert bindings[0].confidence_cap == 0.5
    validate_target_bindings(extracted, bindings, curated, restored)
    forged = TargetAssayBinding.from_dict({
        **bindings[0].to_dict(), "construct_flag": None,
        "confidence_cap": None, "binding_fingerprint": "",
    })
    with pytest.raises(ContractError, match="canonical source attribution"):
        validate_target_bindings(extracted, (forged,), curated, restored)
    with pytest.raises(ContractError, match="missing or unknown"):
        TargetResolutionContext.from_dict({
            **context.to_dict(), "constructs": [{"construct_id": "incomplete"}],
        })


def test_ambiguous_protein_name_requires_disambiguating_organism():
    human = domain()
    mouse = DomainTarget.from_dict({**human.to_dict(), "accession": "Q00002", "organism": "Mus musculus"})
    extracted = candidate(protein="SHARED")
    with pytest.raises(AmbiguousTargetError):
        resolve_target_assay(extracted, seed(human, mouse))
    assert len(resolve_target_assay(extracted, seed(human, mouse), organism="Mus musculus")) == 1


def test_definitive_calls_without_actual_threshold_fail_before_writing():
    with pytest.raises(ContractError, match="actual source threshold"):
        candidate(value=1.0, units="uM", outcome="active")
    extracted = candidate(value=1.0, units="uM", outcome="active", threshold_value=1.0, threshold_comparator="<")
    with pytest.raises(ContractError, match="actual source threshold"):
        TargetAssayBinding(
            candidate_key=extracted.content_key,
            target_domain_id="Q00001:1-3", target_sequence="AAA",
            assay_method=extracted.assay_method, assay_observable=extracted.assay_observable,
            outcome="active", value=1.0, units="uM",
        )


def test_unsupported_source_outcome_remains_inconclusive_without_losing_prose():
    extracted = candidate(outcome="inconclusive", source_outcome="not determined")
    binding = resolve_target_assay(extracted, seed(domain()))[0]
    assert binding.outcome == "inconclusive"
    assert binding.source_outcome == "not determined"
    assert binding.binds(extracted)
    assert binding.value == extracted.value and binding.units == extracted.units
    assert binding.source_relation == extracted.relation


def test_fingerprint_detects_changed_target_or_assay_after_resolution():
    extracted = candidate()
    binding = resolve_target_assay(extracted, seed(domain()))[0]
    assert binding.binds(extracted)
    assert not binding.binds(candidate(value=2.0))
    changed = binding.to_dict()
    changed["target_sequence"] = "CCC"
    binding.binding_fingerprint
    from bromodomain_triage.literature.targets import TargetAssayBinding
    with pytest.raises(ContractError, match="fingerprint drift"):
        TargetAssayBinding.from_dict(changed)
