"""Offline unit tests for the seed builder's parsing and failure modes.

Every network call is monkeypatched; per design decision 1 the live-API
tests live in test_seed_builder_online.py (marked ``online``). Each test
here traces to a review round-1 finding: F1 (reviewed/unreviewed
classification), F3 (submissionNames name fallback) and F2 (deterministic
"no match" vs transport failure, and degraded-build exit codes).
"""

from __future__ import annotations

import time
import urllib.error
import urllib.request

import pytest

from bromodomain_triage.targets import seed_builder


def _uniprot_payload(**overrides) -> dict:
    """A minimal UniProt REST entry payload."""
    entry = {
        "primaryAccession": "P99999",
        "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "uniProtkbId": "P99999_HUMAN",
        "proteinDescription": {
            "recommendedName": {"fullName": {"value": "Test protein"}}
        },
        "genes": [{"geneName": {"value": "TST"}, "synonyms": [{"value": "TST1"}]}],
        "organism": {"scientificName": "Homo sapiens"},
        "sequence": {"value": "M" * 300},
    }
    entry.update(overrides)
    return entry


def test_reviewed_entry_is_classified_reviewed(monkeypatch):
    # Finding F1: entryType must be compared EXACTLY.
    monkeypatch.setattr(seed_builder, "_fetch_json", lambda url: _uniprot_payload())
    entry = seed_builder.fetch_uniprot_entry("P99999")
    assert entry["reviewed"] is True
    assert entry["protein_name"] == "Test protein"


def test_trembl_entry_is_classified_unreviewed(monkeypatch):
    # Finding F1: "reviewed" is a substring of "unreviewed", so a substring
    # test misclassifies every TrEMBL entry. Live-verified 2026-10-31 for
    # A0AAW0VEM6: entryType is 'UniProtKB unreviewed (TrEMBL)'.
    payload = _uniprot_payload(
        primaryAccession="A0TEST0",
        entryType="UniProtKB unreviewed (TrEMBL)",
        uniProtkbId="A0TEST0_HUMAN",
        proteinDescription={
            "submissionNames": [{"fullName": {"value": "Uncharacterized protein"}}]
        },
    )
    monkeypatch.setattr(seed_builder, "_fetch_json", lambda url: payload)
    entry = seed_builder.fetch_uniprot_entry("A0TEST0")
    assert entry["reviewed"] is False


def test_submission_names_fallback_supplies_protein_name(monkeypatch):
    # Finding F3: the REST field is "submissionNames" (never
    # "submittedNames"); for TrEMBL entries without a recommendedName it is
    # the name source (live-verified for A0AAW0VEM6: "Uncharacterized
    # protein"), so protein_name is NOT the uniProtkbId fallback.
    payload = _uniprot_payload(
        primaryAccession="A0TEST0",
        entryType="UniProtKB unreviewed (TrEMBL)",
        uniProtkbId="A0TEST0_HUMAN",
        proteinDescription={
            "submissionNames": [{"fullName": {"value": "Uncharacterized protein"}}]
        },
    )
    monkeypatch.setattr(seed_builder, "_fetch_json", lambda url: payload)
    entry = seed_builder.fetch_uniprot_entry("A0TEST0")
    assert entry["protein_name"] == "Uncharacterized protein"


class _FakeResponse:
    """A urlopen context-manager stand-in for controlled statuses."""

    def __init__(self, status: int, body: bytes = b""):
        self.status = status
        self._body = body

    def read(self) -> bytes:
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _http_error(code: int) -> urllib.error.HTTPError:
    return urllib.error.HTTPError(
        "http://example.invalid/x", code, "reason", hdrs=None, fp=None
    )


def test_interpro_204_is_a_legitimate_no_match(monkeypatch):
    # Finding F2: HTTP 204 ("no content") is the InterPro answer for "this
    # protein has no IPR001487 association" (live-verified 2026-10-31);
    # it legitimately yields an empty location list.
    monkeypatch.setattr(
        urllib.request, "urlopen", lambda *a, **k: _FakeResponse(204)
    )
    assert seed_builder.fetch_ipr001487_locations("P99999") == []


def test_interpro_404_is_a_legitimate_no_match(monkeypatch):
    # Finding F2: HTTP 404 is likewise a deterministic "no match".
    def fake_urlopen(*args, **kwargs):
        raise _http_error(404)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    assert seed_builder.fetch_ipr001487_locations("P99999") == []


def test_transport_failure_is_retried_then_propagates(monkeypatch):
    # Finding F2: a transport failure must NOT be downgraded to "no match";
    # after the retry budget it raises SeedBuildError so a partial InterPro
    # outage halts the build instead of silently dropping proteins.
    calls: list[int] = []

    def fake_urlopen(*args, **kwargs):
        calls.append(1)
        raise urllib.error.URLError("connection refused")

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr(time, "sleep", lambda _seconds: None)
    with pytest.raises(seed_builder.SeedBuildError):
        seed_builder.fetch_ipr001487_locations("P99999")
    assert len(calls) == seed_builder._RETRIES


def _seed_document(human_proteins: int, human_domains: int) -> dict:
    return {
        "schema_version": 1,
        "built_at": "2026-10-31T00:00:00+00:00",
        "retrieval_date": "2026-10-31",
        "builder": "test double",
        "sources": [],
        "counts": {
            "human_proteins": human_proteins,
            "human_domains": human_domains,
            "fungal_proteins": 3,
            "fungal_domains": 6,
            "total_proteins": human_proteins + 3,
            "total_domains": human_domains + 6,
        },
        "records": [],
    }


def test_main_returns_zero_when_counts_match(monkeypatch, tmp_path):
    monkeypatch.setattr(
        seed_builder, "build_seed", lambda: (_seed_document(43, 59), [])
    )
    output = tmp_path / "seed.json"
    assert seed_builder.main(["--output", str(output)]) == 0
    assert output.exists()


def test_main_returns_nonzero_when_counts_deviate(monkeypatch, tmp_path):
    # Finding F2: the degraded table is still written (for review), but the
    # exit code must be non-zero so automation cannot accept it.
    monkeypatch.setattr(
        seed_builder,
        "build_seed",
        lambda: (_seed_document(42, 58), ["live counts differ"]),
    )
    output = tmp_path / "seed.json"
    assert seed_builder.main(["--output", str(output)]) != 0
    assert output.exists()


def test_main_returns_nonzero_on_source_failure(monkeypatch, tmp_path):
    # Finding F2: a source failure (e.g. InterPro outage after retries)
    # halts the build cleanly with a non-zero exit, writing nothing.
    def _boom():
        raise seed_builder.SeedBuildError("failed to fetch interpro")

    monkeypatch.setattr(seed_builder, "build_seed", _boom)
    output = tmp_path / "seed.json"
    assert seed_builder.main(["--output", str(output)]) != 0
    assert not output.exists()
