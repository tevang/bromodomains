"""Whole-batch default-deny egress and secret-free transport traces."""
from __future__ import annotations

import pytest

from bromodomain_triage.literature.network import (
    ClassifiedPayload,
    EgressPolicy,
    EgressRefused,
    PUBCHEM_HOST,
    safe_public_trace,
)

URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/example/property/InChIKey/JSON"
SECRET = "C[C@H](secret-unpublished-connectivity)O"


def spy():
    calls = []

    def send(url, timeout, bound):
        calls.append(url)
        return 200, {}, b"{}"

    return calls, send


@pytest.mark.parametrize(
    "policy",
    [
        EgressPolicy(),
        EgressPolicy(allow_external_egress=True, allowed_public_hosts=(PUBCHEM_HOST,)),
    ],
)
def test_default_deny_and_confidential_structure_refuse_before_first_call(policy):
    calls, send = spy()
    payloads = [ClassifiedPayload({"smiles": SECRET}, "confidential")]
    with pytest.raises(EgressRefused) as error:
        policy.send_bytes(URL, payloads, send)
    assert calls == []
    assert SECRET not in str(error.value)
    assert URL not in str(error.value)


def test_one_unclassified_record_refuses_whole_batch_before_safe_record_transport():
    calls, send = spy()
    policy = EgressPolicy(allow_external_egress=True, allowed_public_hosts=(PUBCHEM_HOST,))
    with pytest.raises(EgressRefused):
        policy.send_bytes(URL, [ClassifiedPayload({"public": True}, "public"), ClassifiedPayload({"smiles": SECRET})], send)
    assert calls == []


def test_derived_connectivity_and_nested_secrets_never_enter_trace_or_error():
    calls, send = spy()
    policy = EgressPolicy(allow_external_egress=True, allowed_public_hosts=(PUBCHEM_HOST,))
    with pytest.raises(EgressRefused):
        policy.send_bytes(
            URL,
            [ClassifiedPayload({"classification": "public", "derived": {"connectivity": SECRET, "classification": "confidential"}})],
            send,
        )
    assert calls == []
    with pytest.raises(EgressRefused):
        policy.preflight(URL, [ClassifiedPayload({"api_key": SECRET}, "public")])
    trace = repr(safe_public_trace({"url": URL, "raw_smiles": SECRET, "nested": {"content": SECRET}}))
    assert SECRET not in trace and URL not in trace
    assert "_sha256" in trace


@pytest.mark.parametrize(
    "url",
    [
        "http://pubchem.ncbi.nlm.nih.gov/rest/public",
        "https://pubchem.ncbi.nlm.nih.gov.evil.example/rest",
        "https://user:pass@pubchem.ncbi.nlm.nih.gov/rest",
        "https://pubchem.ncbi.nlm.nih.gov:444/rest",
    ],
)
def test_nonexact_public_origins_are_refused_without_transport(url):
    calls, send = spy()
    policy = EgressPolicy(allow_external_egress=True, allowed_public_hosts=(PUBCHEM_HOST,))
    with pytest.raises(EgressRefused):
        policy.send_bytes(url, [ClassifiedPayload({"kind": "exact_public_lookup"}, "public")], send)
    assert calls == []


def test_network_engine_endpoint_is_checked_and_local_executable_does_not_call_network():
    calls, send = spy()
    policy = EgressPolicy(allow_external_egress=True, allowed_public_hosts=(PUBCHEM_HOST,))
    assert policy.engine_endpoint("local", []) is None
    with pytest.raises(EgressRefused):
        policy.engine_endpoint("http://127.0.0.1:8000/ocsr", [ClassifiedPayload({"smiles": "CCO"}, "public")])
    with pytest.raises(EgressRefused):
        policy.engine_endpoint("https://unlisted.example/ocsr", [ClassifiedPayload({"smiles": "CCO"}, "public")])
    body, decision = policy.send_bytes(URL, [ClassifiedPayload({"smiles": "CCO"}, "public")], send)
    assert body == b"{}" and len(calls) == 1
    assert decision.safe_trace()["origin"] == "https://pubchem.ncbi.nlm.nih.gov"
