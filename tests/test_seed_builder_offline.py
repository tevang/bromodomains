"""Offline unit tests for the seed builder's parsing and failure modes.

Every network call is monkeypatched; per design decision 1 the live-API
tests live in test_seed_builder_online.py (marked ``online``). Each test
here traces to a review round-1 finding: F1 (reviewed/unreviewed
classification), F3 (submissionNames name fallback) and F2 (deterministic
"no match" vs transport failure, and degraded-build exit codes). Round-3
traceability: H1 (atomic seed writes; a degraded build is written to a
side path and never overwrites the authoritative seed) and H2 (the exact
exit-code contract through main(): 0 success, 1 source failure, 2 anchor
mismatch halt, 3 degraded counts). Round-4 traceability: J1 (the counts
gate compares the fungal expectations too — a fungal accession dropped
after a 404/204 "no match" leaves the human counts unchanged and must
still degrade to exit 3) and J2 (written files are chmodded 0644 so a
refresh never leaves a 0600 file unreadable to other uids).
"""

from __future__ import annotations

import json
import stat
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


def _seed_document(
    human_proteins: int,
    human_domains: int,
    fungal_proteins: int = 3,
    fungal_domains: int = 6,
) -> dict:
    return {
        "schema_version": 1,
        "built_at": "2026-10-31T00:00:00+00:00",
        "retrieval_date": "2026-10-31",
        "builder": "test double",
        "sources": [],
        "counts": {
            "human_proteins": human_proteins,
            "human_domains": human_domains,
            "fungal_proteins": fungal_proteins,
            "fungal_domains": fungal_domains,
            "total_proteins": human_proteins + fungal_proteins,
            "total_domains": human_domains + fungal_domains,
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
    # Round-4 J2: the refreshed file keeps the committed file's
    # world-readable mode (tempfile.mkstemp creates it 0600 and
    # os.replace preserves the mode; the writer chmods 0644 first).
    assert stat.S_IMODE(output.stat().st_mode) == 0o644
    # A successful build produces no degraded side document.
    assert not (tmp_path / "seed.degraded.json").exists()
    # Atomic write (round-3 H1): no temporary files are left behind.
    assert sorted(p.name for p in tmp_path.iterdir()) == ["seed.json"]


def test_main_returns_3_when_counts_deviate(monkeypatch, tmp_path):
    # Finding F2 / round-3 H2: the exit code must be exactly 3 so
    # automation cannot accept a degraded run as success. Round-3 H1: the
    # degraded table is written for review at a SIDE path only — the
    # committed output path must never be overwritten by a degraded run.
    monkeypatch.setattr(
        seed_builder,
        "build_seed",
        lambda: (_seed_document(42, 58), ["live counts differ"]),
    )
    committed = tmp_path / "seed.json"
    committed.write_text('{"authoritative": true}\n', encoding="utf-8")
    assert seed_builder.main(["--output", str(committed)]) == 3
    # The pre-existing (committed) seed is untouched …
    assert json.loads(committed.read_text(encoding="utf-8")) == {
        "authoritative": True
    }
    # … and the degraded document sits beside it for review.
    degraded = tmp_path / "seed.degraded.json"
    assert degraded.exists()
    document = json.loads(degraded.read_text(encoding="utf-8"))
    assert document["counts"]["human_proteins"] == 42
    assert document["counts"]["human_domains"] == 58
    # Atomic write (round-3 H1): exactly the two documents, no temp files.
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "seed.degraded.json",
        "seed.json",
    ]


def test_main_returns_3_when_a_fungal_accession_is_dropped(monkeypatch, tmp_path):
    # Round-4 J1 (major): _build_records excludes an accession whose
    # IPR001487 lookup answers 404/204 (deterministic "no match", finding
    # F2 — warning + continue). Losing fungal accession P35817 that way
    # leaves the human counts at the expected 43/59, so a human-only
    # counts gate would have written the lossy document over the
    # committed seed and returned 0. The fungal counts (3 proteins /
    # 6 domains, proposal-mandated) gate too: the run is degraded, the
    # exit code is exactly 3, and the committed seed is untouched.
    monkeypatch.setattr(
        seed_builder,
        "build_seed",
        lambda: (
            _seed_document(43, 59, fungal_proteins=2, fungal_domains=4),
            [
                "P35817 (Bromodomain-containing protein 1): no"
                f" {seed_builder.INTERPRO_BROMODOMAIN} locations —"
                " excluded from the seed"
            ],
        ),
    )
    committed = tmp_path / "seed.json"
    committed.write_text('{"authoritative": true}\n', encoding="utf-8")
    assert seed_builder.main(["--output", str(committed)]) == 3
    # The pre-existing (committed) seed is untouched …
    assert json.loads(committed.read_text(encoding="utf-8")) == {
        "authoritative": True
    }
    # … and the lossy document sits at the side path for review, carrying
    # the deviation: human counts on expectation, fungal counts short.
    degraded = tmp_path / "seed.degraded.json"
    assert degraded.exists()
    document = json.loads(degraded.read_text(encoding="utf-8"))
    assert document["counts"]["human_proteins"] == 43
    assert document["counts"]["human_domains"] == 59
    assert document["counts"]["fungal_proteins"] == 2
    assert document["counts"]["fungal_domains"] == 4
    # Atomic write (round-3 H1): exactly the two documents, no temp files.
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "seed.degraded.json",
        "seed.json",
    ]


def test_main_returns_1_on_source_failure(monkeypatch, tmp_path):
    # Finding F2 / round-3 H2: a source failure (e.g. InterPro outage
    # after retries) halts the build cleanly with exit code exactly 1,
    # writing nothing.
    def _boom():
        raise seed_builder.SeedBuildError("failed to fetch interpro")

    monkeypatch.setattr(seed_builder, "build_seed", _boom)
    output = tmp_path / "seed.json"
    assert seed_builder.main(["--output", str(output)]) == 1
    assert not output.exists()
    assert not (tmp_path / "seed.degraded.json").exists()


def test_main_returns_2_on_anchor_mismatch(monkeypatch, tmp_path):
    # Design decision 2 / round-3 H2: when live primary-source data
    # contradicts a spec scenario anchor the entry point halts with exit
    # code exactly 2 and writes NOTHING — no seed and no degraded side
    # document (previously only covered by a direct verify_scenario_
    # anchors call in the online test).
    def _boom():
        raise seed_builder.AnchorMismatchError(
            "Q5A4W8: expected domains 206-317, 383-494; observed none"
        )

    monkeypatch.setattr(seed_builder, "build_seed", _boom)
    output = tmp_path / "seed.json"
    assert seed_builder.main(["--output", str(output)]) == 2
    assert not output.exists()
    assert not (tmp_path / "seed.degraded.json").exists()
