"""Synthetic analogue counts and strict typed availability replay."""

from __future__ import annotations

from copy import deepcopy

import pytest

from bromodomain_triage.promiscuity.availability import (
    GrowthVectorAvailability,
    availability_for_context,
    complete_record,
    compute_availability_counts,
    failed_record,
    growth_vector_id,
    read_availability_store,
    unavailable_record,
    validate_availability_record,
    validate_rendered_availability,
    write_availability_store,
)
from bromodomain_triage.promiscuity.models import PromiscuityValidationError

SEED = "AAAAAAAAAAAAAA-AAAAAAAAAA-A"
P1 = "BBBBBBBBBBBBBB-BBBBBBBBBB-B"
P2 = "CCCCCCCCCCCCCC-CCCCCCCCCC-C"
P3 = "DDDDDDDDDDDDDD-DDDDDDDDDD-D"
P4 = "EEEEEEEEEEEEEE-EEEEEEEEEE-E"
SIMILARITY = {
    "algorithm": "synthetic-declared-similarity",
    "threshold": 0.6,
    "result_limit": 20,
    "page_limit": 5,
    "request_schema_version": "similarity-request-v1",
    "response_schema_version": "similarity-response-v1",
}
SOURCE = {
    "service": "mcp-zinc",
    "product": "ZINC22/CartBlanche22",
    "server": "synthetic injected discovery record",
    "operations": {
        "similarity": {
            "name": "synthetic.search",
            "version": "test-service-v1",
            "request_schema_version": "similarity-request-v1",
            "response_schema_version": "similarity-response-v1",
        },
        "supplier": {
            "name": "synthetic.suppliers",
            "version": "test-service-v1",
            "request_schema_version": "supplier-request-v1",
            "response_schema_version": "supplier-response-v1",
        },
    },
    "retrieved_at": "2026-11-07T00:00:00+00:00",
    "egress_decision": "synthetic test only; no transport",
    "terms": "synthetic test terms; not a production ZINC response",
}


def context(seed=SEED):
    return {
        "kind": "fallback",
        "seed_compound_id": seed,
        "analogue_set": "pdb",
        "nearest_analogue_compound_id": seed,
        "no_mmp_reason": "synthetic no-MMP test context",
    }


def offer(supplier, offer_id, availability, *, current=True, terminal=True):
    return {
        "supplier_id": supplier,
        "offer_id": offer_id,
        "availability": availability,
        "current": current,
        "terminal": terminal,
    }


def candidate(candidate_id, parent, offers, *, terminal=True):
    return {
        "candidate_id": candidate_id,
        "parent_compound_id": parent,
        "supplier_resolution_terminal": terminal,
        "offers": list(offers),
    }


def response(candidates):
    return {
        "candidates": list(candidates),
        "pages_complete": True,
        "supplier_resolution_complete": True,
        "page_count": 1,
    }


def complete(candidates, *, ctx=None):
    return complete_record(
        ctx or context(),
        similarity=SIMILARITY,
        source=SOURCE,
        response=response(candidates),
        source_visibility="synthetic",
    )


def overlapping_candidates():
    return [
        candidate(
            "Z-1",
            P1,
            [
                offer("supplier-a", "a-1", "catalogue"),
                # Duplicates and alternate suppliers never inflate parent counts.
                offer("supplier-a", "a-1", "catalogue"),
                offer("supplier-b", "b-1", "catalogue"),
            ],
        ),
        candidate("Z-1-duplicate", P1, [offer("supplier-a", "a-2", "catalogue")]),
        candidate(
            "Z-2",
            P2,
            [
                offer("supplier-a", "a-3", "catalogue"),
                offer("supplier-c", "c-1", "make_on_demand"),
            ],
        ),
        candidate("Z-3", P3, [offer("supplier-c", "c-2", "make_on_demand")]),
        candidate("Z-4", P4, [offer("supplier-d", "d-1", "make_on_demand")]),
        # The exact seed is excluded even with a qualifying offer.
        candidate("Z-seed", SEED, [offer("supplier-x", "x-1", "catalogue")]),
    ]


def test_normative_two_plus_three_one_overlap_parent_counts():
    record = complete(overlapping_candidates())
    counts = record["counts"]
    assert counts["catalogue_count"] == 2
    assert counts["make_on_demand_count"] == 3
    assert counts["overlap_count"] == 1
    assert counts["distinct_union_count"] == 4
    assert counts["catalogue_parent_ids"] == sorted([P1, P2])
    assert counts["make_on_demand_parent_ids"] == sorted([P2, P3, P4])
    assert counts["catalogue_supplier_ids"] == ["supplier-a", "supplier-b"]
    assert counts["make_on_demand_supplier_ids"] == ["supplier-c", "supplier-d"]
    assert GrowthVectorAvailability.from_record(record).status == "available"


def test_make_on_demand_only_zero_catalogue_is_available_not_synthesis_required():
    availability = GrowthVectorAvailability.from_record(complete([
        candidate("Z-1", P1, [offer("supplier-c", "c-1", "make_on_demand")])
    ]))
    assert availability.catalogue_count == 0
    assert availability.make_on_demand_count == 1
    assert availability.distinct_union_count == 1
    assert availability.status == "available"
    assert availability.status != "synthesis-required"


def test_only_complete_zero_union_is_synthesis_required():
    record = complete([
        candidate("Z-seed", SEED, [offer("supplier-x", "x-1", "catalogue")]),
        candidate("Z-none", P1, [offer("supplier-x", "x-2", "not_purchasable")]),
    ])
    availability = GrowthVectorAvailability.from_record(record)
    assert availability.catalogue_count == availability.make_on_demand_count == 0
    assert availability.distinct_union_count == availability.overlap_count == 0
    assert availability.status == "synthesis-required"


@pytest.mark.parametrize(
    "bad_candidate, match",
    [
        (candidate("Z-bad", "not-an-inchikey", []), "unresolved candidate parent"),
        (candidate("Z-bad", P1, [], terminal=False), "nonterminal"),
        (candidate("Z-bad", P1, [offer("s", "o", "unknown-space")]), "unknown availability"),
        (candidate("Z-bad", P1, [offer("s", "o", "catalogue", terminal=False)]), "nonterminal supplier"),
        (candidate("Z-bad", P1, [offer("s", "o", "catalogue", current="yes")]), "current flag"),
        (candidate("Z-bad", P1, [offer("", "o", "catalogue")]), "supplier/offer identifiers"),
        (candidate("Z-bad", P1, [offer("s", "", "catalogue")]), "supplier/offer identifiers"),
    ],
)
def test_unresolved_or_unknown_candidate_supplier_states_fail(bad_candidate, match):
    with pytest.raises(PromiscuityValidationError, match=match):
        complete([bad_candidate])


def test_contradictory_duplicate_candidate_identity_fails():
    with pytest.raises(PromiscuityValidationError, match="contradictory candidate parent"):
        compute_availability_counts(response([
            candidate("same", P1, []),
            candidate("same", P2, []),
        ]), seed_compound_id=SEED)


def test_unavailable_incomplete_failed_and_cache_miss_have_null_counts():
    for record, state, prefix in [
        (unavailable_record(context()), "not_configured", "availability-unavailable: mcp-zinc not configured"),
        (unavailable_record(context(), state="cache_miss", reason="mcp-zinc cache miss"), "cache_miss", "availability-unavailable: mcp-zinc cache miss"),
        (failed_record(context(), similarity=SIMILARITY, source=SOURCE, reason="timeout"), "failed", "availability-unavailable: timeout"),
        (failed_record(context(), similarity=SIMILARITY, source=SOURCE, reason="partial pages", state="incomplete"), "incomplete", "availability-incomplete: partial pages"),
    ]:
        availability = GrowthVectorAvailability.from_record(record)
        assert availability.state == state
        assert availability.status == prefix
        assert availability.catalogue_count is None
        assert availability.make_on_demand_count is None
        assert availability.overlap_count is None
        assert availability.distinct_union_count is None
        assert availability.status != "synthesis-required"
        validate_rendered_availability(availability)

    miss = availability_for_context({}, context())
    assert miss.state == "cache_miss"
    assert miss.catalogue_count is None


def test_stable_vector_identity_uses_public_context_and_rejects_structure_keys():
    first = growth_vector_id(context())
    assert first == growth_vector_id(deepcopy(context()))
    assert first != growth_vector_id(context(P1))
    with pytest.raises(PromiscuityValidationError, match="confidential/structure key"):
        growth_vector_id({**context(), "query_smiles": "CCO"})
    with pytest.raises(ValueError, match="full compound InChIKey"):
        growth_vector_id(context("not-a-key"))


@pytest.mark.parametrize(
    "mutate, match",
    [
        (lambda r: r.__setitem__("request_hash", "0" * 64), "request_hash drift"),
        (lambda r: r.__setitem__("response_hash", "0" * 64), "response_hash drift"),
        (lambda r: r["source"].__setitem__("retrieved_at", "yesterday"), "timestamp"),
        (lambda r: r["response"].__setitem__("page_count", 99), "exceeds page_limit"),
        (lambda r: r["query"]["similarity"].__setitem__("response_schema_version", "other"), "disagrees"),
        (lambda r: r["counts"].__setitem__("catalogue_count", 99), "counts drift"),
        (lambda r: r["source"].pop("terms"), "source.terms"),
        (lambda r: r.__setitem__("state", "invented"), "unsupported availability state"),
        (lambda r: r["response"].__setitem__("pages_complete", False), "terminal pages"),
        (lambda r: r["response"].__setitem__("supplier_resolution_complete", False), "terminal pages"),
    ],
)
def test_complete_record_tampering_and_incomplete_claims_fail_validation(mutate, match):
    record = complete([candidate("Z-1", P1, [offer("s", "o", "catalogue")])])
    mutate(record)
    errors = validate_availability_record(record, committed=False)
    assert any(match in error for error in errors), errors
    with pytest.raises(PromiscuityValidationError):
        GrowthVectorAvailability.from_record(record)


def test_committed_record_rejects_confidential_query_payloads():
    record = unavailable_record(context())
    record["query"]["query_smiles"] = "CCO"
    errors = validate_availability_record(record)
    assert any("confidential/structure key" in error for error in errors)


def test_new_counts_cannot_be_smuggled_onto_unavailable_record():
    record = unavailable_record(context())
    record["counts"] = {
        "catalogue_count": 0,
        "make_on_demand_count": 0,
        "distinct_union_count": 0,
    }
    errors = validate_availability_record(record)
    assert any("null counts" in error for error in errors)


def test_availability_query_vector_mismatch_and_ambiguity_fail_closed():
    record = unavailable_record(context())
    mismatch = deepcopy(record)
    mismatch["query"]["growth_vector_context"] = context(P1)
    records = {mismatch["availability_record_id"]: mismatch}
    with pytest.raises(PromiscuityValidationError, match="query/vector context mismatch"):
        availability_for_context(records, context())

    other_query = deepcopy(record)
    other_query["query"]["similarity"] = deepcopy(SIMILARITY)
    # Distinct request fingerprint, same vector; direct map construction models
    # two cache/query products competing for one report claim.
    other_query["request_hash"] = "f" * 64
    other_query["availability_record_id"] = "availability-" + "f" * 24
    with pytest.raises(PromiscuityValidationError, match="ambiguous availability records"):
        availability_for_context({**records, "availability-" + "f" * 24: other_query}, context())


def test_atomic_deterministic_public_fixture_store_and_private_rejection(tmp_path):
    second = unavailable_record(context(P1))
    first = unavailable_record(context())
    one = tmp_path / "one.json"
    two = tmp_path / "two.json"
    write_availability_store([second, first], one)
    write_availability_store([first, second], two)
    assert one.read_bytes() == two.read_bytes()
    assert set(read_availability_store(one)) == {
        first["availability_record_id"], second["availability_record_id"]
    }

    rejected = tmp_path / "rejected.json"
    synthetic = complete([])
    with pytest.raises(PromiscuityValidationError, match="public_fixture"):
        write_availability_store([first, synthetic], rejected)
    assert not rejected.exists()

    private = deepcopy(first)
    private["query"]["seed_source_visibility"] = "private"
    with pytest.raises(PromiscuityValidationError, match="public_fixture"):
        write_availability_store([private], rejected)
    assert not rejected.exists()
    with pytest.raises(PromiscuityValidationError, match="record must be a mapping"):
        write_availability_store([first, None], rejected)
    assert not rejected.exists()


def test_malformed_store_and_tampered_rendered_claim_fail(tmp_path):
    malformed = tmp_path / "malformed.json"
    malformed.write_text("[]\n", encoding="utf-8")
    with pytest.raises(PromiscuityValidationError):
        read_availability_store(malformed)

    availability = GrowthVectorAvailability.from_record(unavailable_record(context()))
    tampered = deepcopy(availability.source_record)
    tampered["failure_reason"] = "different unsupported claim"
    object.__setattr__(availability, "source_record", tampered)
    with pytest.raises(PromiscuityValidationError, match="contradicts"):
        validate_rendered_availability(availability)
