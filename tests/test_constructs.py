"""Construct registry and span-check tests (task 3.3)."""

from __future__ import annotations

import stat

import pytest

from bromodomain_triage.targets import (
    DEFAULT_CONSTRUCTS_PATH,
    FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN,
    Construct,
    check_construct_span,
    load_constructs,
    load_seed,
    register_construct,
    resolve,
)
from bromodomain_triage.targets.constructs import write_constructs


@pytest.fixture(scope="module")
def cabdf1_domains():
    return resolve("Q5A4W8", seed=load_seed())


def test_spec_scenario_truncated_construct_is_flagged(cabdf1_domains):
    # Spec scenario: construct 220-400 vs annotated domain 206-317 must be
    # flagged because residues 206-219 of the domain are missing.
    domain = next(r for r in cabdf1_domains if r.start == 206 and r.end == 317)
    construct = Construct(
        construct_id="spec-scenario:Q5A4W8-220-400",
        accession="Q5A4W8",
        start=220,
        end=400,
        source="add-target-curation spec scenario",
    )
    check = check_construct_span(construct, domain)
    assert check.flag == FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN
    assert not check.spans_domain
    assert check.missing_before == 14  # residues 206-219
    assert check.missing_after == 0
    assert "206-219" in check.confidence_text


def test_spanning_construct_is_not_flagged(cabdf1_domains):
    domain = next(r for r in cabdf1_domains if r.start == 206 and r.end == 317)
    construct = Construct(
        construct_id="spec:Q5A4W8-200-400",
        accession="Q5A4W8",
        start=200,
        end=400,
        source="add-target-curation spec scenario",
    )
    check = check_construct_span(construct, domain)
    assert check.flag is None
    assert check.spans_domain


def test_c_truncated_construct_is_flagged(cabdf1_domains):
    domain = next(r for r in cabdf1_domains if r.start == 206 and r.end == 317)
    construct = Construct(
        construct_id="spec:Q5A4W8-206-300",
        accession="Q5A4W8",
        start=206,
        end=300,
        source="add-target-curation spec scenario",
    )
    check = check_construct_span(construct, domain)
    assert check.flag == FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN
    assert check.missing_after == 17  # residues 301-317
    assert "301-317" in check.confidence_text


def test_disjoint_n_terminal_construct_misses_the_whole_domain(cabdf1_domains):
    # Review round 1 / finding F4: missing counts and ranges are clipped to
    # the domain — a construct ending before the domain misses ALL of the
    # domain, not domain.end - construct.end residues.
    domain = next(r for r in cabdf1_domains if r.start == 206 and r.end == 317)
    construct = Construct(
        construct_id="disjoint-n:Q5A4W8-1-200",
        accession="Q5A4W8",
        start=1,
        end=200,
        source="review finding F4",
    )
    check = check_construct_span(construct, domain)
    assert check.flag == FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN
    assert check.missing_before == 0
    assert check.missing_after == domain.end - domain.start + 1 == 112
    assert "residues 206-317" in check.confidence_text


def test_disjoint_c_terminal_construct_misses_the_whole_domain(cabdf1_domains):
    # Review round 1 / finding F4: symmetric case for a construct starting
    # after the domain — the whole domain is missing N-terminal of it.
    domain = next(r for r in cabdf1_domains if r.start == 206 and r.end == 317)
    construct = Construct(
        construct_id="disjoint-c:Q5A4W8-400-500",
        accession="Q5A4W8",
        start=400,
        end=500,
        source="review finding F4",
    )
    check = check_construct_span(construct, domain)
    assert check.flag == FLAG_CONSTRUCT_DOES_NOT_SPAN_DOMAIN
    assert check.missing_before == domain.end - domain.start + 1 == 112
    assert check.missing_after == 0
    assert "residues 206-317" in check.confidence_text


def test_accession_mismatch_is_rejected(cabdf1_domains):
    construct = Construct(
        construct_id="bad", accession="P35817", start=1, end=200, source="test"
    )
    with pytest.raises(ValueError):
        check_construct_span(construct, cabdf1_domains[0])


def test_construct_identity_is_validated():
    with pytest.raises(ValueError):
        Construct(construct_id="x", accession="Q5A4W8", start=0, end=10, source="t")
    with pytest.raises(ValueError):
        Construct(construct_id="x", accession="Q5A4W8", start=50, end=10, source="t")
    with pytest.raises(ValueError):
        Construct(construct_id=" ", accession="Q5A4W8", start=1, end=10, source="t")


def test_committed_registry_loads():
    # The shipped registry starts empty: boundaries join it as sources
    # report constructs.
    assert load_constructs(DEFAULT_CONSTRUCTS_PATH) == []


def test_registry_round_trip(tmp_path):
    path = tmp_path / "constructs.json"
    write_constructs([], path)
    # Review round 4 / finding J2: writes keep the committed file's
    # world-readable mode (tempfile.mkstemp creates 0600 and os.replace
    # preserves the mode; the writer chmods 0644 first).
    assert stat.S_IMODE(path.stat().st_mode) == 0o644
    construct = Construct(
        construct_id="CHEMBL123:Q5A4W8-220-400",
        accession="Q5A4W8",
        start=220,
        end=400,
        source="ChEMBL assay CHEMBL123",
    )
    register_construct(construct, path)
    (loaded,) = load_constructs(path)
    assert loaded == construct
    with pytest.raises(ValueError, match="already registered"):
        register_construct(construct, path)


def test_interrupted_write_leaves_existing_registry_intact(tmp_path, monkeypatch):
    # Review round 1 / finding F5: the registry write is atomic (temp file +
    # os.replace), so a mid-write failure must neither truncate the existing
    # registry nor leave a temporary file behind.
    path = tmp_path / "constructs.json"
    write_constructs([], path)

    def boom(*args, **kwargs):
        raise RuntimeError("simulated interruption")

    monkeypatch.setattr(
        "bromodomain_triage.targets.constructs.json.dump", boom
    )
    with pytest.raises(RuntimeError, match="simulated interruption"):
        write_constructs([], path)
    assert load_constructs(path) == []
    assert [p.name for p in tmp_path.iterdir()] == ["constructs.json"]
