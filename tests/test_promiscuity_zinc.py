"""Injected mcp-zinc transport semantics; every molecule/response is synthetic."""

from __future__ import annotations

from copy import deepcopy

import pytest

from bromodomain_triage.chemistry import CompoundRegistry, init_db as init_registry
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.ingest import EgressRefused
from bromodomain_triage.promiscuity.availability import GrowthVectorAvailability
from bromodomain_triage.promiscuity.models import fingerprint
from bromodomain_triage.promiscuity.zinc import (
    LiveZincQuery,
    MCPZincConfig,
    SimilarityConfig,
    refresh_zinc_availability,
)

CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
B5 = "COCC(=O)NC1=CC=CC(NC(C)=O)=C1"
SEARCH = "synthetic.discovered.similarity"
SUPPLIER = "synthetic.discovered.suppliers"
SERVICE_CONFIG = MCPZincConfig(
    server="synthetic discovered mcp-zinc server",
    service_version="synthetic-service-v1",
    similarity_operation=SEARCH,
    supplier_operation=SUPPLIER,
    similarity_request_schema_version="search-request-v1",
    similarity_response_schema_version="search-response-v1",
    supplier_request_schema_version="supplier-request-v1",
    supplier_response_schema_version="supplier-response-v1",
)
SIMILARITY_CONFIG = SimilarityConfig(
    algorithm="synthetic explicit algorithm",
    threshold=0.65,
    result_limit=20,
    page_limit=5,
)


class ClientDouble:
    def __init__(self, search=None, supplier=None):
        self.search = search if search is not None else search_response()
        self.supplier = supplier if supplier is not None else supplier_response()
        self.calls = []

    def invoke(self, operation, request, *, request_schema_version, response_schema_version):
        self.calls.append((operation, deepcopy(dict(request)), request_schema_version, response_schema_version))
        response = self.search if operation == SEARCH else self.supplier if operation == SUPPLIER else AssertionError("guessed operation")
        if isinstance(response, BaseException):
            raise response
        return deepcopy(response)


def search_response(candidates=None, **changes):
    value = {
        "schema_version": "search-response-v1",
        "truncated": False,
        "pages": [{
            "page_index": 0,
            "terminal": True,
            "candidates": [{"candidate_id": "Z-synthetic-1", "source_smiles": "CCO"}] if candidates is None else candidates,
        }],
    }
    value.update(changes)
    return value


def supplier_response(results=None, **changes):
    value = {
        "schema_version": "supplier-response-v1",
        "terminal": True,
        "unresolved_candidate_ids": [],
        "results": [{
            "candidate_id": "Z-synthetic-1",
            "offers": [{
                "supplier_id": "synthetic-supplier",
                "offer_id": "synthetic-offer",
                "availability": "physical",
                "current": True,
                "terminal": True,
            }],
        }] if results is None else results,
    }
    value.update(changes)
    return value


def vector_context(seed):
    return {
        "kind": "fallback",
        "seed_compound_id": seed,
        "analogue_set": "pdb",
        "nearest_analogue_compound_id": seed,
        "no_mmp_reason": "synthetic injected-client test",
    }


def query_for(seed_id, seed_input, *, visibility="synthetic", ctx=None):
    return LiveZincQuery(ctx or vector_context(seed_id), seed_input, visibility)


@pytest.fixture
def registry(tmp_path):
    path = tmp_path / "compounds.sqlite"
    init_registry(path)
    with CompoundRegistry(path) as value:
        yield value


def public_seed(registry):
    seed_id = registry.curate(CAFFEINE, source_kind="vendor", library_or_catalogue="synthetic public fixture")
    return seed_id


def confidential_seed(registry):
    return registry.curate(
        B5,
        source_kind="in_house",
        library_or_catalogue="synthetic confidential test",
        plate="synthetic",
        well="A1",
    )


def refresh(query, registry, client, **kwargs):
    return refresh_zinc_availability(
        [query],
        registry,
        client=client,
        service_config=SERVICE_CONFIG,
        similarity_config=kwargs.pop("similarity_config", SIMILARITY_CONFIG),
        retrieved_at="2026-11-07T00:00:00+00:00",
        provider_terms="synthetic provider terms, no live response",
        **kwargs,
    )[0]


def test_injected_operations_metadata_and_successful_normalisation(registry):
    seed_id = public_seed(registry)
    client = ClientDouble()
    record = refresh(query_for(seed_id, CAFFEINE), registry, client)

    assert [call[0] for call in client.calls] == [SEARCH, SUPPLIER]
    search_request = client.calls[0]
    assert search_request[1]["seed_compound_id"] == seed_id
    assert search_request[1]["algorithm"] == SIMILARITY_CONFIG.algorithm
    assert search_request[1]["threshold"] == SIMILARITY_CONFIG.threshold
    assert search_request[1]["requested_spaces"] == ["catalogue", "make_on_demand"]
    assert search_request[2:] == ("search-request-v1", "search-response-v1")
    assert client.calls[1][2:] == ("supplier-request-v1", "supplier-response-v1")
    assert record["state"] == "complete"
    assert record["request_hash"] == fingerprint(record["query"])
    assert record["response_hash"] == fingerprint(record["response"])
    assert record["source"]["operations"]["similarity"]["name"] == SEARCH
    assert record["source"]["operations"]["supplier"]["name"] == SUPPLIER
    assert record["counts"]["catalogue_count"] == 1
    assert record["counts"]["make_on_demand_count"] == 0
    assert not any("query_smiles" in str(call[1]) or "source_smiles" in call[1] for call in client.calls)
    assert GrowthVectorAvailability.from_record(record).status == "available"


def test_public_seed_by_structure_full_id_and_skeleton_requires_no_override(registry):
    seed_id = public_seed(registry)
    for seed_input in (CAFFEINE, seed_id, seed_id[:14]):
        client = ClientDouble(supplier=supplier_response([{
            "candidate_id": "Z-synthetic-1",
            "offers": [{
                "supplier_id": "s", "offer_id": "o", "availability": "on_demand",
                "current": True, "terminal": True,
            }],
        }]))
        record = refresh(query_for(seed_id, seed_input), registry, client)
        assert record["counts"]["make_on_demand_count"] == 1
        assert "allow_external_egress=false" in record["source"]["egress_decision"]


@pytest.mark.parametrize("form", ["structure", "full_id", "skeleton"])
def test_confidential_query_is_refused_before_transport_and_creates_no_record(registry, form):
    seed_id = confidential_seed(registry)
    seed_input = {"structure": B5 + ".Cl", "full_id": seed_id, "skeleton": seed_id[:14]}[form]
    client = ClientDouble()
    with pytest.raises(EgressRefused):
        refresh(query_for(seed_id, seed_input, visibility="private"), registry, client)
    assert client.calls == []


def test_whole_batch_is_guarded_before_the_first_invocation(registry):
    public_id = public_seed(registry)
    private_id = confidential_seed(registry)
    client = ClientDouble()
    with pytest.raises(EgressRefused):
        refresh_zinc_availability(
            [
                query_for(public_id, CAFFEINE),
                query_for(private_id, B5, visibility="private"),
            ],
            registry,
            client=client,
            service_config=SERVICE_CONFIG,
            similarity_config=SIMILARITY_CONFIG,
            allow_external_egress=False,
        )
    assert client.calls == []


def test_explicit_egress_is_audited_and_query_fingerprints_change_with_configuration(registry):
    seed_id = confidential_seed(registry)
    hashes = []
    for threshold in (0.6, 0.7):
        client = ClientDouble()
        config = SimilarityConfig("synthetic explicit algorithm", threshold, 20, 5)
        record = refresh(
            query_for(seed_id, B5, visibility="private"),
            registry,
            client,
            allow_external_egress=True,
            similarity_config=config,
        )
        assert record["state"] == "complete"
        assert record["query"]["seed_source_visibility"] == "private"
        assert "allow_external_egress=true" in record["source"]["egress_decision"]
        assert record["request_hash"] == fingerprint(record["query"])
        hashes.append(record["request_hash"])
    assert len(set(hashes)) == 2


def test_complete_empty_after_terminal_supplier_resolution_is_synthesis_required(registry):
    seed_id = public_seed(registry)
    client = ClientDouble(
        search=search_response(candidates=[]),
        supplier=supplier_response(results=[]),
    )
    record = refresh(query_for(seed_id, CAFFEINE), registry, client)
    availability = GrowthVectorAvailability.from_record(record)
    assert record["response"]["pages_complete"] is True
    assert record["response"]["supplier_resolution_complete"] is True
    assert record["counts"]["distinct_union_count"] == 0
    assert availability.status == "synthesis-required"


@pytest.mark.parametrize("error", [TimeoutError("synthetic timeout"), ConnectionError("offline"), RuntimeError("service error")])
def test_service_failures_are_unavailable_not_empty(registry, error):
    seed_id = public_seed(registry)
    record = refresh(query_for(seed_id, CAFFEINE), registry, ClientDouble(search=error))
    availability = GrowthVectorAvailability.from_record(record)
    assert record["state"] == "failed"
    assert "service failure" in record["failure_reason"]
    assert record["response"] is None
    assert record["counts"] is None
    assert availability.catalogue_count is None
    assert availability.status.startswith("availability-unavailable:")
    assert availability.status != "synthesis-required"


@pytest.mark.parametrize(
    "search, supplier, reason",
    [
        (search_response(schema_version="wrong"), None, "response schema"),
        (search_response(truncated=True), None, "truncated"),
        (search_response(pages=[]), None, "pages"),
        (search_response(pages=[{"page_index": 0, "terminal": False, "candidates": []}]), None, "terminal"),
        (search_response(candidates=[{"candidate_id": "bad", "source_smiles": "not a structure"}]), None, "standardised"),
        (None, supplier_response(terminal=False), "nonterminal"),
        (None, supplier_response(unresolved_candidate_ids=["Z-synthetic-1"]), "nonterminal"),
        (None, supplier_response(results=[]), "resolve every candidate"),
        (None, supplier_response(results=[{"candidate_id": "Z-synthetic-1", "offers": [{"supplier_id": "s", "offer_id": "o", "availability": "invented", "current": True, "terminal": True}]}]), "unknown availability"),
    ],
)
def test_malformed_partial_unknown_or_nonterminal_responses_are_incomplete(
    registry, search, supplier, reason
):
    seed_id = public_seed(registry)
    client = ClientDouble(search=search, supplier=supplier)
    record = refresh(query_for(seed_id, CAFFEINE), registry, client)
    availability = GrowthVectorAvailability.from_record(record)
    assert record["state"] == "incomplete"
    assert reason in record["failure_reason"]
    assert record["counts"] is None
    assert availability.catalogue_count is None
    assert availability.status.startswith("availability-incomplete:")
    assert availability.status != "synthesis-required"


def test_missing_operation_configuration_never_invokes_client(registry):
    seed_id = public_seed(registry)
    client = ClientDouble()
    broken = MCPZincConfig(**{**SERVICE_CONFIG.__dict__, "similarity_operation": ""})
    with pytest.raises(ValueError, match="operation/version metadata"):
        refresh_zinc_availability(
            [query_for(seed_id, CAFFEINE)],
            registry,
            client=client,
            service_config=broken,
            similarity_config=SIMILARITY_CONFIG,
        )
    assert client.calls == []
