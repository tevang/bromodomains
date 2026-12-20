"""Reaction egress preflight and redirect handling without live requests."""
from __future__ import annotations

import io
import traceback
from dataclasses import replace
from email.message import Message
from urllib.request import HTTPSHandler, build_opener
from urllib.response import addinfourl

import pytest

from bromodomain_triage.chemistry import CompoundRegistry, init_db, standardise_structure
from bromodomain_triage.reactions import egress
from bromodomain_triage.reactions.egress import (
    EgressRefused,
    EgressUnavailable,
    LigandRequest,
    PublicResource,
    ReactionEgressPolicy,
)

HOST = "www.surechembl.org"
API = f"https://{HOST}/public-index"
ARCHIVE = f"https://{HOST}/public-data"
PUBLIC = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
UNKNOWN = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
PRIVATE_SMILES = "C[C@@H](O)C(=O)N"


@pytest.fixture
def public_policy(tmp_path):
    path = tmp_path / "compounds.sqlite"
    init_db(path)
    with CompoundRegistry(path) as registry:
        yield ReactionEgressPolicy(
            allow_external_egress=True,
            allowed_public_hosts=frozenset({HOST}),
            public_urls=frozenset({API, ARCHIVE}),
            public_compound_ids=frozenset({PUBLIC}),
            registry=registry,
        )


@pytest.fixture
def spy():
    calls = []

    def send(url, timeout, bound):
        calls.append(url)
        return 200, b"public"

    return calls, send


def test_default_deny_stops_even_public_resource(spy):
    calls, sender = spy
    policy = ReactionEgressPolicy(allowed_public_hosts={HOST}, public_urls={ARCHIVE})
    with pytest.raises(EgressRefused) as exc:
        policy.send_batch([PublicResource(ARCHIVE)], sender=sender)
    assert calls == []
    assert exc.value.audit.status == "disabled"


def test_whole_batch_refuses_private_and_unknown_including_public_looking_derivatives(
    public_policy, spy,
):
    calls, sender = spy
    private = public_policy.registry.curate(
        PRIVATE_SMILES, source_kind="in_house", library_or_catalogue="synthetic test",
        plate="A", well="B2",
    )
    stereo_stripped = standardise_structure("CC(O)C(=O)N").inchikey
    assert private != stereo_stripped and private[:14] == stereo_stripped[:14]
    policy = replace(public_policy, public_compound_ids={PUBLIC, stereo_stripped})
    requests = [
        LigandRequest(API, PUBLIC),
        LigandRequest(API, private),
        LigandRequest(API, stereo_stripped, connectivity_only=True),
        LigandRequest(API, UNKNOWN),
        PublicResource(ARCHIVE),
    ]
    with pytest.raises(EgressRefused) as exc:
        policy.send_batch(requests, sender=sender)
    assert calls == []
    assert exc.value.audit.request_count == 5
    assert exc.value.audit.excluded_confidential == 2
    assert exc.value.audit.excluded_unclassified == 1
    assert exc.value.audit.excluded_count == 3
    trace = "".join(traceback.format_exception(exc.value)) + repr(requests) + repr(exc.value.audit)
    for prohibited in (private, private[:14], stereo_stripped, PRIVATE_SMILES, UNKNOWN):
        assert prohibited not in trace


@pytest.mark.parametrize(
    "destination",
    [
        f"http://{HOST}/archive",
        f"https://{HOST}.invalid/archive",
        f"https://user@{HOST}/archive",
        f"https://{HOST}:444/archive",
        f"https://{HOST}/archive#fragment",
        f"https://{HOST}./archive",
        "https://[malformed",
        "https://127.0.0.1/archive",
    ],
)
def test_invalid_destination_refuses_entire_batch(public_policy, spy, destination):
    calls, sender = spy
    policy = replace(public_policy, public_urls={ARCHIVE, destination})
    with pytest.raises(EgressRefused) as exc:
        policy.send_batch([PublicResource(ARCHIVE), PublicResource(destination)], sender=sender)
    assert calls == []
    assert exc.value.audit.status == "destination_refused"
    assert destination not in str(exc.value)


def test_an_exact_host_cannot_override_public_url_inventory(public_policy, spy):
    calls, sender = spy
    with pytest.raises(EgressRefused) as exc:
        public_policy.send_batch([PublicResource(f"{ARCHIVE}?structure={UNKNOWN}")], sender=sender)
    assert calls == []
    assert exc.value.audit.status == "destination_refused"
    assert UNKNOWN not in str(exc.value)


def test_approved_public_batch_constructs_only_derived_identifier(public_policy, spy):
    calls, sender = spy
    bodies, audit = public_policy.send_batch(
        [PublicResource(ARCHIVE), LigandRequest(API, PUBLIC, connectivity_only=True)], sender=sender,
    )
    assert calls == [ARCHIVE, f"{API}?inchikey={PUBLIC[:14]}"]
    assert bodies == (b"public", b"public")
    assert audit.status == "authorized"
    assert audit.excluded_count == 0
    assert PUBLIC[:14] not in repr(audit)


@pytest.mark.parametrize("target", [ARCHIVE, "https://unlisted.example/other"])
def test_default_transport_never_follows_redirect(public_policy, monkeypatch, target):
    calls = []

    class RedirectingHTTPS(HTTPSHandler):
        def https_open(self, request):
            calls.append(request.full_url)
            headers = Message()
            headers["Location"] = target
            response = addinfourl(io.BytesIO(), headers, request.full_url, 302)
            response.msg = "Found"
            return response

    def fake_build_opener(*handlers):
        return build_opener(*handlers, RedirectingHTTPS())

    monkeypatch.setattr(egress, "build_opener", fake_build_opener)
    with pytest.raises(EgressRefused) as exc:
        public_policy.send_batch([PublicResource(API)])
    assert calls == [API]
    assert exc.value.audit.status == "redirect_refused"
    assert target not in str(exc.value)


def test_transport_error_cannot_echo_request(public_policy):
    def send(url, timeout, bound):
        raise OSError(url)

    with pytest.raises(EgressUnavailable) as exc:
        public_policy.send_batch([LigandRequest(API, PUBLIC)], sender=send)
    assert exc.value.audit.status == "source_unavailable"
    assert PUBLIC not in "".join(traceback.format_exception(exc.value))
    assert exc.value.__context__ is None
