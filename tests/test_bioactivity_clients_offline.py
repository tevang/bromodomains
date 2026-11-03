"""Offline tests of the three source clients against committed fixture
payloads (task 1.3): activity + inactive payloads, missing-unit
payloads, and schema-drift raises — no network anywhere (the request
seam is injected, per the structures/seed precedent)."""

from __future__ import annotations

import json

import pytest

from bromodomain_triage.bioactivity import chembl, pubchem, bindingdb, transport
from bromodomain_triage.bioactivity.errors import (
    SourceError,
    SourceNotFoundError,
)

from tests.bioactivity_helpers import FIXTURES


def _fixture(name: str) -> bytes:
    return (FIXTURES / name).read_bytes()


def _json(name: str) -> dict:
    return json.loads(_fixture(name))


# ---------------------------------------------------------------------------
# ChEMBL
# ---------------------------------------------------------------------------


def test_chembl_target_lookup_maps_single_protein_only():
    body = _fixture("chembl_target_lookup_mapped.json")
    assert chembl.lookup_single_protein_target("O60885", request=lambda url: body) == (
        "CHEMBL1163125"
    )


def test_chembl_target_lookup_unmapped_is_none():
    body = _fixture("chembl_target_lookup_unmapped.json")
    assert chembl.lookup_single_protein_target("Q5HYC2", request=lambda url: body) is None


def test_chembl_target_lookup_ambiguous_raises():
    body = _json("chembl_target_lookup_mapped.json")
    duplicate = json.loads(json.dumps(body["targets"][0]))
    duplicate["target_chembl_id"] = "CHEMBL9999999"
    body["targets"].append(duplicate)
    with pytest.raises(SourceError, match="SINGLE PROTEIN"):
        chembl.lookup_single_protein_target("O60885", request=lambda url: json.dumps(body).encode())


def test_chembl_activities_page_parses_activity_and_inactive_payloads():
    records, next_url, total = chembl.parse_activity_page(
        _fixture("chembl_activities_page.json")
    )
    assert total == 3 and next_url is None
    comments = {r["activity_comment"] for r in records}
    assert "inactive" in comments  # the inactivity payload is parsed, not filtered
    assert any(r["pchembl_value"] == "7.81" for r in records)
    assert all("standard_units" in r for r in records)  # pinned field set


def test_chembl_missing_unit_payload_is_parsed_not_guessed():
    """The spec-scenario datum: a value with no unit stays verbatim (the
    rejection belongs to the normaliser, never the parser)."""
    records, _, _ = chembl.parse_activity_page(_fixture("chembl_activities_page.json"))
    nounit = [r for r in records if r["standard_units"] is None]
    assert len(nounit) == 1
    assert nounit[0]["standard_value"] == "100.0"


def test_chembl_schema_drift_raises():
    body = _json("chembl_activities_page.json")
    del body["activities"][0]["standard_units"]
    with pytest.raises(SourceError, match="schema drift"):
        chembl.parse_activity_page(json.dumps(body).encode())
    del body["page_meta"]["total_count"]
    with pytest.raises(SourceError, match="page_meta"):
        chembl.parse_activity_page(json.dumps(body).encode())


def test_chembl_activity_pagination_next_url_regression():
    """Regression (live 2026-10-31): ``page_meta.next`` is host-absolute
    (``/chembl/api/data/activity.json?…``) — it must NOT be doubled
    against ``BASE`` (every target with >1000 activities 404'd its
    second page as ``/chembl/chembl/api/data/…``)."""
    body = _json("chembl_activities_page.json")
    body["page_meta"]["next"] = (
        "/chembl/api/data/activity.json?limit=200&offset=200"
        "&target_chembl_id=CHEMBL612545"
    )
    _, next_url, _ = chembl.parse_activity_page(json.dumps(body).encode())
    assert next_url == (
        "https://www.ebi.ac.uk/chembl/api/data/activity.json?limit=200"
        "&offset=200&target_chembl_id=CHEMBL612545"
    )
    body["page_meta"]["next"] = (
        "https://www.ebi.ac.uk/chembl/api/data/activity.json?limit=200"
        "&offset=400&target_chembl_id=CHEMBL612545"
    )
    _, next_url, _ = chembl.parse_activity_page(json.dumps(body).encode())
    assert next_url == (
        "https://www.ebi.ac.uk/chembl/api/data/activity.json?limit=200"
        "&offset=400&target_chembl_id=CHEMBL612545"
    )


# ---------------------------------------------------------------------------
# PubChem
# ---------------------------------------------------------------------------


def test_pubchem_aid_list_parsed_and_unmapped_is_none():
    body = _fixture("pubchem_aids.json")
    assert pubchem.list_target_aids("O60885", request=lambda url: body) == [2662, 1806433]

    def not_found(url: str) -> bytes:
        raise SourceNotFoundError(f"no match at {url} (HTTP 404)")

    assert pubchem.list_target_aids("Q5HYC2", request=not_found) is None


def test_pubchem_aid_list_empty_is_drift():
    with pytest.raises(SourceError, match="drift"):
        pubchem.parse_aid_list(b'{"IdentifierList": {"AID": []}}')


def test_pubchem_summary_parsed():
    summary = pubchem.parse_aid_summary(_fixture("pubchem_summary_small.json"))
    assert summary == {
        "aid": 1806433,
        "name": (
            "HTRF Biochemical Assay for CBP and BRD4 Activity from"
            " US Patent US11292791B2"
        ),
        "sid_count_all": 780,
    }
    big = pubchem.parse_aid_summary(_fixture("pubchem_summary_big.json"))
    assert big["sid_count_all"] > pubchem.PUBCHEM_MAX_ROWS_PER_AID


def test_pubchem_concise_table_parses_activity_and_inactive_rows():
    rows = pubchem.parse_concise_table(_fixture("pubchem_concise.json"))
    assert len(rows) == 4
    outcomes = {r["Activity Outcome"] for r in rows}
    assert outcomes == {"Active", "Inactive"}
    # the missing-value payload stays verbatim (rejected downstream, never guessed)
    assert any(r["Activity Value [uM]"] == "" for r in rows)
    # multi-target assays serve one row per (SID x accession)
    assert {r["Target Accession"] for r in rows} == {"O60885", "Q92793"}


def test_pubchem_concise_schema_drift_raises():
    body = _json("pubchem_concise.json")
    body["Table"]["Columns"]["Column"].pop()
    with pytest.raises(SourceError, match="drift"):
        pubchem.parse_concise_table(json.dumps(body).encode())


def test_pubchem_cid_properties_parsed():
    props = pubchem.parse_compound_properties(_fixture("pubchem_cidprops.json"))
    assert props[138479657]["ConnectivitySMILES"].startswith("CC1CCC")


# ---------------------------------------------------------------------------
# BindingDB
# ---------------------------------------------------------------------------


def test_bindingdb_affinities_parse_with_embedded_relations():
    rows = bindingdb.parse_affinities(_fixture("bindingdb_affinities.json"))
    assert len(rows) == 3
    affinities = {r["monomerid"]: r["affinity"] for r in rows}
    assert affinities["50092327"] == ">10000"  # relation embedded in the value
    by_monomer = {r["monomerid"]: r for r in rows}
    assert by_monomer["50092339"]["pmid"] == "37720785"  # pmid-only row


def test_bindingdb_unmapped_is_a_legitimate_empty():
    assert bindingdb.parse_affinities(_fixture("bindingdb_empty.json")) == []


def test_bindingdb_schema_drift_raises():
    body = _json("bindingdb_affinities.json")
    del body["getLindsByUniprotsResponse"]["affinities"][0]["smi" + "le"]
    with pytest.raises(SourceError, match="schema drift"):
        bindingdb.parse_affinities(json.dumps(body).encode())
    missing_root = {"unexpected": {}}
    with pytest.raises(SourceError, match="getLindsByUniprotsResponse"):
        bindingdb.parse_affinities(json.dumps(missing_root).encode())


# ---------------------------------------------------------------------------
# Transport discipline (design decision 1; injected urllib layer)
# ---------------------------------------------------------------------------


def test_transport_404_raises_not_found_after_retries(monkeypatch):
    """A persistent 404 exhausts its dedicated retry budget and then the
    BODY decides (review round 1, F5): a BARE 404 — no response body,
    so no authoritative ``PUGREST.NotFound`` fault — is a counted
    FAILURE (:class:`SourceError`), never a silent "no match" (EBI
    intermittently answers spurious 404s under load — observed live
    2026-10-31 — so a bare 404 is retried, never instantly fatal, and
    can never masquerade as "no assays")."""
    import urllib.error

    monkeypatch.setattr(transport.time, "sleep", lambda s: None)

    def fake_open(request, timeout=None):
        raise urllib.error.HTTPError(
            request.full_url, 404, "Not Found", hdrs=None, fp=None
        )

    monkeypatch.setattr(urllib.request, "urlopen", fake_open)
    with pytest.raises(SourceError, match="sustained HTTP 404 burst"):
        transport.get_bytes("https://example.invalid/404")


def test_transport_404_with_pugrest_fault_body_is_not_found(monkeypatch):
    """F5: the ONLY authoritative no-match body is PubChem's structured
    ``PUGREST.NotFound`` fault — after the retry budget it surfaces as
    :class:`SourceNotFoundError` (the legitimate unmapped case)."""
    import io
    import urllib.error

    monkeypatch.setattr(transport.time, "sleep", lambda s: None)

    def fake_open(request, timeout=None):
        body = io.BytesIO(_fixture("pubchem_404.json"))
        raise urllib.error.HTTPError(
            request.full_url, 404, "Not Found", hdrs=None, fp=body
        )

    monkeypatch.setattr(urllib.request, "urlopen", fake_open)
    with pytest.raises(SourceNotFoundError, match="PUGREST.NotFound"):
        transport.get_bytes("https://example.invalid/unmapped")


def test_transport_404_with_foreign_body_is_a_failure(monkeypatch):
    """F5: any other terminal 404 body (proxy page, HTML error — a
    spurious-404 burst outlasting the retries) is a FAILURE, never an
    unmapped target."""
    import io
    import urllib.error

    monkeypatch.setattr(transport.time, "sleep", lambda s: None)

    def fake_open(request, timeout=None):
        body = io.BytesIO(b"<html><title>502 proxy</title></html>")
        raise urllib.error.HTTPError(
            request.full_url, 404, "Not Found", hdrs=None, fp=body
        )

    monkeypatch.setattr(urllib.request, "urlopen", fake_open)
    with pytest.raises(SourceError, match="sustained HTTP 404 burst"):
        transport.get_bytes("https://example.invalid/proxy-burst")


def test_is_authoritative_not_found_gates_on_the_pugrest_fault():
    """F5: the no-match gate is the fault BODY, not the status."""
    assert transport.is_authoritative_not_found(_fixture("pubchem_404.json")) is True
    assert transport.is_authoritative_not_found(None) is False
    assert transport.is_authoritative_not_found(b"") is False
    assert transport.is_authoritative_not_found(b"<html>proxy</html>") is False
    assert transport.is_authoritative_not_found(b'{"Fault": {"Code": "PUGREST.ServerBusy"}}') is False
    assert transport.is_authoritative_not_found(b"not json at all") is False


def test_pubchem_aid_list_failure_404_is_never_unmapped():
    """F5: ``list_target_aids`` maps ONLY the authoritative
    PUGREST.NotFound fault to ``None`` (unmapped); a counted-failure
    404 propagates as :class:`SourceError`."""

    def raises_not_found(url):
        raise SourceNotFoundError(f"no match at {url} (HTTP 404 PUGREST.NotFound)")

    def raises_failure(url):
        raise SourceError(f"sustained HTTP 404 burst at {url}")

    # The four accessions the 2026-10-31 recon left unmapped (F5 live
    # re-check): authoritative no-match -> None, failure bursts raise.
    assert pubchem.list_target_aids("A0AAW0VEM6", request=raises_not_found) is None
    assert pubchem.list_target_aids("P35817", request=raises_not_found) is None
    with pytest.raises(SourceError, match="sustained HTTP 404 burst"):
        pubchem.list_target_aids("Q5A4W8", request=raises_failure)


def test_transport_spurious_404_then_200_succeeds(monkeypatch):
    """Regression (2026-10-31): a transient 404 followed by a 200 must
    succeed — the legitimate no-match case is in-band (empty collection
    or PUGREST.NotFound), not a bare 404."""
    import urllib.error

    monkeypatch.setattr(transport.time, "sleep", lambda s: None)
    calls = {"n": 0}

    class _Response:
        status = 200

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self):
            return b'{"ok": true}'

    def fake_open(request, timeout=None):
        calls["n"] += 1
        if calls["n"] == 1:
            raise urllib.error.HTTPError(
                request.full_url, 404, "Not Found", hdrs=None, fp=None
            )
        return _Response()

    monkeypatch.setattr(urllib.request, "urlopen", fake_open)
    assert transport.get_bytes("https://example.invalid/flaky") == b'{"ok": true}'
    assert calls["n"] == 2


def test_transport_retries_then_raises(monkeypatch):
    import urllib.error

    calls = {"n": 0}

    def fake_open(request, timeout=None):
        calls["n"] += 1
        raise urllib.error.HTTPError(
            request.full_url, 503, "Unavailable", hdrs=None, fp=None
        )

    monkeypatch.setattr(urllib.request, "urlopen", fake_open)
    monkeypatch.setattr(transport.time, "sleep", lambda _: None)
    with pytest.raises(SourceError, match="503"):
        transport.get_bytes("https://example.invalid/503")
    assert calls["n"] == transport._RETRIES


def test_transport_empty_body_is_an_error(monkeypatch):
    import io

    class FakeResponse:
        status = 200

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self):
            return b""

    monkeypatch.setattr(
        transport.urllib.request, "urlopen", lambda request, timeout=None: FakeResponse()
    )
    monkeypatch.setattr(transport.time, "sleep", lambda s: None)
    with pytest.raises(SourceError, match="empty response body"):
        transport.get_bytes("https://example.invalid/empty")


def test_transport_empty_body_retries_then_recovers(monkeypatch):
    """Regression (live 2026-11-01): BindingDB intermittently 200s with an
    empty body under load — retried as a transient, then recovered."""
    import io

    monkeypatch.setattr(transport.time, "sleep", lambda s: None)
    calls = {"n": 0}

    class FakeResponse:
        def __init__(self, body: bytes):
            self.status = 200
            self._body = body

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self):
            return self._body

    def fake_open(request, timeout=None):
        calls["n"] += 1
        return FakeResponse(b"" if calls["n"] == 1 else b'{"ok": true}')

    monkeypatch.setattr(transport.urllib.request, "urlopen", fake_open)
    assert transport.get_bytes("https://example.invalid/flaky-empty") == b'{"ok": true}'
    assert calls["n"] == 2
