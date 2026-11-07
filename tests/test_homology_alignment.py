from __future__ import annotations

import copy

import pytest

from bromodomain_triage.homology.alignment import (
    build_curated_family_alignment,
    build_identity_report,
    family_fasta,
    needleman_wunsch,
    whole_domain_context,
    write_family_alignment,
)
from bromodomain_triage.homology.artefacts import read_json, validate_family_alignment
from bromodomain_triage.homology.errors import AlignmentError
from bromodomain_triage.targets.seed import load_seed


@pytest.fixture(scope="module")
def curated():
    return load_seed().records


@pytest.fixture(scope="module")
def family(curated):
    return build_curated_family_alignment()


@pytest.fixture(scope="module")
def identity_report(curated):
    return build_identity_report(curated)


def test_famsa_real_65_domain_alignment_is_versioned_and_deterministic(family, tmp_path):
    assert (family["target_count"], family["human_reference_count"], family["fungal_target_count"]) == (65, 59, 6)
    assert len(family["input_sequence_sha256"]) == 64
    assert family["package_versions"] == {"biopython": "1.85", "pyfamsa": "0.5.2"}
    assert family["algorithm"] == "FAMSA"
    assert [row["target_domain_id"] for row in family["sequences"]] == sorted(
        row["target_domain_id"] for row in family["sequences"]
    )
    assert sum(row["aligned_sequence"].count("-") for row in family["sequences"]) > 0
    assert build_curated_family_alignment() == family
    write_family_alignment(family, tmp_path)
    fasta_first = (tmp_path / "family_alignment.fasta").read_bytes()
    json_first = (tmp_path / "family_alignment.json").read_bytes()
    write_family_alignment(build_curated_family_alignment(), tmp_path)
    assert (tmp_path / "family_alignment.fasta").read_bytes() == fasta_first
    assert (tmp_path / "family_alignment.json").read_bytes() == json_first
    assert read_json(tmp_path / "family_alignment.json", validate_family_alignment) == family
    assert family_fasta(family).count(">") == 65


@pytest.mark.parametrize("source_id,target_id,expected", [
    ("Q5A4W8:206-317", "Q5A4W8:383-494", (41, 108)),
    ("Q5A4W8:206-317", "A0AAW0VEM6:130-241", (83, 112)),
    ("Q5A4W8:383-494", "A0AAW0VEM6:299-410", (90, 112)),
])
def test_normative_raw_identity_anchors(curated, source_id, target_id, expected):
    by_id = {r.target_domain_id: r for r in curated}
    result = needleman_wunsch(by_id[source_id].domain_sequence, by_id[target_id].domain_sequence)
    assert (result["match_count"], result["comparable_count"]) == expected
    assert result["match_score"] == 2
    assert result["mismatch_score"] == -1
    assert result["gap_score"] == -2
    assert result["tie_order"] == ["diag", "up", "left"]
    assert result["identity"] == expected[0] / expected[1]
    assert result["coverage"] == expected[1] / max(len(by_id[source_id].domain_sequence), len(by_id[target_id].domain_sequence))


def test_fragment_identity_cannot_hide_coverage():
    result = needleman_wunsch("AC", "AAAAAC")
    assert result["identity"] == 1.0
    assert result["comparable_count"] == 2
    assert result["coverage"] == 2 / 6
    assert result["alignment_length"] >= 6


def test_source_reported_and_computed_context_stay_separate(identity_report, curated):
    by_id = {r.target_domain_id: r for r in curated}
    same = whole_domain_context(
        by_id["Q5A4W8:206-317"], by_id["Q5A4W8:383-494"], 0.38
    )
    assert same["source_reported"] == 0.38
    assert same["computed"]["match_count"] == 41
    assert same["computed"]["identity"] != 0.38
    assert same["source"] == "build-prompt-10"
    broad = identity_report["fungal_to_human_distributions"]
    assert len(broad) == 6
    assert all("source_reported_median_range" in row and "computed_median" in row for row in broad)
    assert any(not row["computed_median_inside_source_reported_range"] for row in broad)
    # The 14-residue human seed entry must expose coverage beside its 1.0 identity.
    short = next(row for row in broad if row["computed_best_target_length"] == 14)
    assert short["computed_best_coverage"] < 1.0


def test_anchor_contradiction_halts(monkeypatch, curated):
    from bromodomain_triage.homology import alignment
    records = copy.deepcopy(curated)
    # DomainTarget is immutable; replace the source sequence while preserving
    # valid boundaries to prove the normative count gate is non-vacuous.
    source = records[next(i for i, r in enumerate(records) if r.target_domain_id == "Q5A4W8:206-317")]
    mutated = type(source)(**{**source.to_dict(), "domain_sequence": "A" * len(source.domain_sequence)})
    records = [mutated if r == source else r for r in records]
    with pytest.raises(AlignmentError, match="anchor mismatch"):
        alignment.build_identity_report(records)
