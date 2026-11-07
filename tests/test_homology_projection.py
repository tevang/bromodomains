from __future__ import annotations

import copy

import pytest

from bromodomain_triage.homology.artefacts import (
    read_json,
    validate_family_alignment,
    validate_pocket_projection,
    validate_reference_manifest,
)
from bromodomain_triage.homology.errors import ReferenceValidationError
from bromodomain_triage.homology.models import CoordinateResidue
from bromodomain_triage.homology.projection import apply_structure_fallback, project_domains
from bromodomain_triage.structures.mmcif import AtomRecord
from bromodomain_triage.targets.model import DomainTarget


@pytest.fixture(scope="module")
def production_projection():
    family = read_json("data/homology/family_alignment.json", validate_family_alignment)
    manifest = read_json("data/homology/reference_manifest.json", validate_reference_manifest)
    # Recompute from curated targets rather than trusting the committed output.
    return project_domains(family, manifest)


def test_all_65_projection_rows_are_complete_ordered_and_audited(production_projection):
    document = production_projection
    validate_pocket_projection(document)
    assert len(document["projections"]) == 65
    assert document["reference_pocket_size"] == 35
    for row in document["projections"]:
        assert len(row["mappings"]) == 35
        assert row["mapped_count"] + sum(m["target_residue_name"] is None for m in row["mappings"]) == 35
        assert row["mapping_coverage"] == row["mapped_count"] / 35
        for mapping in row["mappings"]:
            assert set(mapping["membership"]) == {"kac_5A", "ZA", "BC"}
            assert mapping["reference_uniprot"] is not None
            if mapping["target_residue_name"] is None:
                assert mapping["reason"]
                assert mapping["status"] in ("gap", "unresolved")
            else:
                assert mapping["target_uniprot"] == row["start"] + mapping["target_domain_position"] - 1
                assert mapping["status"] in ("conserved", "substitution")


def test_msa_conservation_substitution_gap_and_membership_are_distinct(production_projection):
    self_row = next(row for row in production_projection["projections"] if row["target_domain_id"] == "Q6PL18:980-1094")
    assert self_row["mapped_count"] == 35
    assert {m["mapping_method"] for m in self_row["mappings"]} == {"msa"}
    assert all(m["status"] == "conserved" for m in self_row["mappings"])
    fungal = next(row for row in production_projection["projections"] if row["target_domain_id"] == "Q5A4W8:206-317")
    assert fungal["mapped_count"] == 32
    assert any(m["status"] == "substitution" for m in fungal["mappings"])
    assert any(m["status"] == "gap" and m["reason"].startswith("msa_gap:") for m in fungal["mappings"])
    assert any(m["membership"]["ZA"] and not m["membership"]["kac_5A"] for m in self_row["mappings"])
    assert any(m["membership"]["BC"] for m in self_row["mappings"])
    assert fungal["structure_fallback"] is None


@pytest.mark.parametrize("field", ["accession", "start", "end", "domain_sequence"])
def test_every_alignment_row_identity_must_match_current_curated_target(field):
    family = read_json("data/homology/family_alignment.json", validate_family_alignment)
    manifest = read_json("data/homology/reference_manifest.json", validate_reference_manifest)
    tampered = copy.deepcopy(family)
    row = tampered["sequences"][0]
    if field in ("start", "end"):
        delta = 1 if field == "start" else -1
        # Shift both bounds to preserve the family schema's length invariant,
        # then require the curated-identity gate to identify the stale field.
        row["start"] += delta
        row["end"] += delta
    elif field == "domain_sequence":
        replacement = "C" if row[field][0] != "C" else "A"
        row[field] = replacement + row[field][1:]
        first_residue = next(i for i, symbol in enumerate(row["aligned_sequence"]) if symbol != "-")
        row["aligned_sequence"] = (
            row["aligned_sequence"][:first_residue] + replacement
            + row["aligned_sequence"][first_residue + 1:]
        )
    else:
        row[field] = "STALE0"
    with pytest.raises(ReferenceValidationError) as error:
        project_domains(tampered, manifest)
    assert "family alignment target identity contradicts curated target" in str(error.value)
    assert f"{field}: alignment=" in str(error.value)


@pytest.mark.parametrize("field", ["start", "domain_sequence"])
def test_reference_manifest_identity_must_match_curated_target(field):
    family = read_json("data/homology/family_alignment.json", validate_family_alignment)
    manifest = read_json("data/homology/reference_manifest.json", validate_reference_manifest)
    tampered = copy.deepcopy(manifest)
    if field == "start":
        tampered["target_domain"][field] += 1
    else:
        sequence = tampered["target_domain"][field]
        tampered["target_domain"][field] = ("C" if sequence[0] != "C" else "A") + sequence[1:]
    if field == "domain_sequence":
        assert len(tampered["target_domain"][field]) == len(manifest["target_domain"][field])
        assert tampered["target_domain"][field] != manifest["target_domain"][field]
    with pytest.raises(
        ReferenceValidationError,
        match=f"reference manifest target identity contradicts curated target: {field}:",
    ):
        project_domains(family, tampered)


def test_ambiguous_msa_position_stays_explicit(production_projection):
    family = read_json("data/homology/family_alignment.json", validate_family_alignment)
    manifest = read_json("data/homology/reference_manifest.json", validate_reference_manifest)
    target_id = "Q5A4W8:206-317"
    column = production_projection["projections"][0]["mappings"][0]["reference_column"]
    document = project_domains(
        family, manifest,
        ambiguity_diagnostics={target_id: {column: "duplicate residue mapping in unit test"}},
    )
    row = next(row for row in document["projections"] if row["target_domain_id"] == target_id)
    mapping = next(m for m in row["mappings"] if m["reference_column"] == column)
    assert mapping["status"] == "unresolved"
    assert mapping["mapping_method"] == "unresolved"
    assert "duplicate residue mapping" in mapping["reason"]


def _target():
    return DomainTarget(
        accession="P12345", start=100, end=104, domain_sequence="AAAAA",
        organism="Test", protein_name="Synthetic", interpro_match_id="IPR001487",
        source="synthetic test only", retrieved_at="2026-01-01",
    )


def _residue(position: int, xyz, label=None):
    return CoordinateResidue(
        domain_position=position, residue_name="ALA",
        atoms=(AtomRecord("CA", tuple(float(v) for v in xyz)),),
        label_seq=label, uniprot_position=100 + position - 1,
    )


def _fallback_fixture(*, anchors=4, pending_xyz=(2.0, 2.0, 2.0), collinear=False):
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    if collinear:
        points = [(0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0)]
    target = _target()
    mappings = []
    reference_coordinates = {}
    target_coordinates = {}
    for column in range(1, anchors + 1):
        mappings.append({
            "reference_column": column, "reference_residue_name": "ALA",
            "target_residue_name": "ALA", "target_domain_position": column,
            "target_uniprot": 100 + column - 1, "mapping_method": "msa",
            "target_label_seq": None, "status": "conserved", "reason": None,
            "_target_object": target,
        })
        reference_coordinates[column] = _residue(column, points[column - 1])
        target_coordinates[column] = _residue(column, points[column - 1], label=column)
    pending_column = anchors + 1
    mappings.append({
        "reference_column": pending_column, "reference_residue_name": "ALA",
        "target_residue_name": None, "target_domain_position": None,
        "target_uniprot": None, "mapping_method": "msa_gap", "status": "gap",
        "target_label_seq": None, "reason": "msa_gap:synthetic gap", "_target_object": target,
    })
    reference_coordinates[pending_column] = _residue(pending_column, pending_xyz)
    target_coordinates[pending_column] = _residue(pending_column, pending_xyz, label=pending_column)
    return mappings, reference_coordinates, target_coordinates


def test_conservative_structure_fallback_fills_only_gap_with_provenance():
    mappings, reference, target = _fallback_fixture()
    audit = apply_structure_fallback(mappings, reference_coordinates=reference, target_coordinates=target)
    assert audit["unresolved_reason"] is None
    assert len(audit["accepted"]) == 1
    assert audit["accepted"][0]["reference_column"] == 5
    assert audit["accepted"][0]["target_domain_position"] == 5
    assert audit["accepted"][0]["CA_distance_angstrom"] == pytest.approx(0.0, abs=1e-12)
    assert mappings[-1]["mapping_method"] == "structure_fallback"
    assert mappings[-1]["target_label_seq"] == 5
    assert mappings[-1]["target_uniprot"] == 104
    assert [m["mapping_method"] for m in mappings[:-1]] == ["msa"] * 4
    assert all("_target_object" not in mapping for mapping in mappings)


def test_structure_fallback_keeps_gap_beyond_3_5A():
    mappings, reference, target = _fallback_fixture(pending_xyz=(3.500001, 0, 0), anchors=4)
    # Move only the target candidate, leaving its reference at 3.500001 A too.
    target[5] = _residue(5, (7.000003, 0, 0), label=5)
    audit = apply_structure_fallback(mappings, reference_coordinates=reference, target_coordinates=target)
    assert audit["accepted"] == []
    assert mappings[-1]["target_residue_name"] is None
    assert "no_mutual_one_to_one_pairs_within_3.5A" in audit["unresolved_reason"]


@pytest.mark.parametrize("kwargs, reason", [
    ({"anchors": 2}, "common_CA_anchors"),
    ({"collinear": True}, "noncollinear_CA_anchors"),
])
def test_structure_fallback_refuses_insufficient_anchor_geometry(kwargs, reason):
    mappings, reference, target = _fallback_fixture(**kwargs)
    audit = apply_structure_fallback(mappings, reference_coordinates=reference, target_coordinates=target)
    assert audit["accepted"] == []
    assert reason in audit["unresolved_reason"]
    assert mappings[-1]["target_residue_name"] is None
