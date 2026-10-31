"""Online tests for the seed builder entry point.

These call the live UniProt REST and InterPro APIs (public reference data
only) and are EXCLUDED from the offline check via the ``online`` marker
(design decision 1); they exist so the refresh entry point and the
scenario-anchor halt rule stay verifiable against current primary sources.
"""

from __future__ import annotations

import pytest

pytestmark = pytest.mark.online

from bromodomain_triage.targets import seed_builder


def test_live_scenario_anchor_q5a4w8():
    # The acceptance anchors must be reproducible from the primary source.
    assert seed_builder.fetch_ipr001487_locations("Q5A4W8") == [
        (206, 317),
        (383, 494),
    ]


def test_live_uniprot_entry_identity():
    entry = seed_builder.fetch_uniprot_entry("Q5A4W8")
    assert entry["reviewed"] is True
    assert "BDF1" in entry["gene_names"]
    assert "Candida albicans" in entry["organism"]
    assert len(entry["sequence"]) >= 494


def test_live_human_protein_list_includes_keyword_only_entries():
    accessions = seed_builder.fetch_human_accessions()
    assert "O60885" in accessions  # BRD4 (InterPro xref)
    assert "Q9UMN6" in accessions  # KMT2B: IPR001487 match, keyword-only xref


def test_build_seed_verifies_anchors_and_counts():
    seed, warnings = seed_builder.build_seed()
    counts = seed["counts"]
    assert counts["human_proteins"] == 43
    assert counts["human_domains"] == 59
    assert counts["total_domains"] == len(seed["records"]) == 65
    q5 = [r for r in seed["records"] if r["accession"] == "Q5A4W8"]
    assert [(r["start"], r["end"]) for r in q5] == [(206, 317), (383, 494)]
    # Warnings are surfaced, never swallowed; the current primary-source
    # state is expected to produce none.
    assert warnings == []


def test_build_seed_halts_on_anchor_violation():
    with pytest.raises(seed_builder.AnchorMismatchError):
        seed_builder.verify_scenario_anchors(
            [seed_builder.DomainTarget(
                accession="Q5A4W8",
                start=999,
                end=1110,
                domain_sequence="A" * 112,
                organism="Candida albicans",
                protein_name="x",
                interpro_match_id="IPR001487",
                source="test",
                retrieved_at="2026-10-31",
            )],
            retrieval_date="2026-10-31",
        )
