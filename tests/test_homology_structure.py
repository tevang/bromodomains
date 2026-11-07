from __future__ import annotations

import math

import numpy as np
import pytest

from bromodomain_triage.homology.errors import StructureUnavailableError
from bromodomain_triage.homology.models import CoordinateModel, CoordinateResidue
from bromodomain_triage.homology.structure import (
    BACKBONE_ATOMS,
    STANDARD_SIDECHAIN_ATOMS,
    compare_pocket_structures,
)
from bromodomain_triage.structures.mmcif import AtomRecord
from bromodomain_triage.targets.model import DomainTarget


def _target(accession="P12345", start=1, length=4):
    return DomainTarget(
        accession=accession,
        start=start,
        end=start + length - 1,
        domain_sequence="A" * length,
        organism="Test",
        protein_name="Synthetic",
        interpro_match_id="IPR001487",
        source="synthetic test only",
        retrieved_at="2026-01-01",
    )


def _projection(target, residue_names, *, reference_names=None, transform_status=None):
    reference_names = reference_names or residue_names
    mappings = []
    for index, (name, reference_name) in enumerate(zip(residue_names, reference_names), start=1):
        mapped = name is not None
        mappings.append({
            "reference_column": index,
            "reference_label_seq": index,
            "reference_uniprot": index,
            "reference_residue_name": reference_name,
            "membership": {"kac_5A": True, "ZA": False, "BC": False},
            "target_residue_name": name,
            "target_uniprot": target.start + index - 1 if mapped else None,
            "target_domain_position": index if mapped else None,
            "target_label_seq": index if mapped else None,
            "mapping_method": "msa" if mapped else "msa_gap",
            "status": (transform_status or "conserved") if mapped else "gap",
            "reason": None if mapped else "msa_gap:synthetic",
        })
    return {
        "target_domain_id": target.target_domain_id,
        "accession": target.accession,
        "start": target.start,
        "end": target.end,
        "domain_sequence": target.domain_sequence,
        "mapping_coverage": sum(name is not None for name in residue_names) / len(residue_names),
        "mapped_count": sum(name is not None for name in residue_names),
        "mappings": mappings,
    }


def _base(index, collinear=False):
    if collinear:
        return np.array((float(index), 0.0, 0.0))
    return np.array((
        float(index) * 0.73,
        float((index * index) % 7) * 0.41,
        float((index * 3) % 5) * 0.67,
    ))


def _atom_offset(name):
    number = sum(ord(character) for character in name)
    return np.array((0.31 + len(name) * 0.03, 0.017 * number, -0.011 * number))


def _model(target, residue_names, *, omit=None, collinear=False, rigid=None, extra_atoms=False):
    omit = omit or set()
    residues = {}
    for index, name in enumerate(residue_names, start=1):
        if name is None:
            continue
        base = _base(index, collinear)
        names = list(BACKBONE_ATOMS) + list(STANDARD_SIDECHAIN_ATOMS[name])
        if extra_atoms:
            names.append("OXT")
        atoms = []
        for atom_name in names:
            if (index, atom_name) in omit:
                continue
            xyz = base + _atom_offset(atom_name)
            if rigid is not None:
                rotation, translation = rigid
                xyz = np.dot(xyz, rotation) + translation
            atoms.append(AtomRecord(atom_name, tuple(float(value) for value in xyz)))
        residues[index] = CoordinateResidue(
            domain_position=index,
            residue_name=name,
            atoms=tuple(atoms),
            label_seq=index,
            uniprot_position=target.start + index - 1,
        )
    return CoordinateModel(
        target=target,
        residues=residues,
        provenance={
            "coordinate_sha256": "a" * 64,
            "model_type": "experimental",
            "provider": "synthetic-test",
            "source_url": "synthetic://test",
            "licence": "test",
        },
    )


def _compare(source_names, target_names, **kwargs):
    source = _target("P12345", 1, len(source_names))
    target = _target("Q12345", 101, len(target_names))
    source_projection = _projection(source, source_names, reference_names=source_names)
    target_projection = _projection(target, target_names, reference_names=source_names)
    return compare_pocket_structures(
        source_projection,
        target_projection,
        _model(source, source_names, **kwargs.get("source_model", {})),
        _model(target, target_names, **kwargs.get("target_model", {})),
    )


def test_identical_and_rigidly_transformed_pockets_have_perfect_components():
    identical = _compare(["ALA"] * 4, ["ALA"] * 4)
    assert identical["common_backbone_pairs"] == 16
    assert identical["common_sidechain_pairs"] == 4
    assert identical["coordinate_coverage_bb"] == 1.0
    assert identical["coordinate_coverage_sc"] == 1.0
    assert identical["component_S_bb"] == pytest.approx(1.0)
    assert identical["component_S_sc"] == pytest.approx(1.0)
    assert identical["component_S_struct"] == pytest.approx(1.0)
    assert identical["rmsd_backbone_angstrom"] == pytest.approx(0.0, abs=1e-12)
    assert identical["rmsd_sidechain_angstrom"] == pytest.approx(0.0, abs=1e-12)

    theta = math.pi / 3
    rotation = np.array(((math.cos(theta), -math.sin(theta), 0.0),
                         (math.sin(theta), math.cos(theta), 0.0),
                         (0.0, 0.0, 1.0)))
    transformed = _compare(
        ["ALA"] * 4,
        ["ALA"] * 4,
        target_model={"rigid": (rotation, np.array((8.0, -2.0, 3.0))), "extra_atoms": True},
    )
    assert transformed["rmsd_backbone_angstrom"] == pytest.approx(0.0, abs=1e-12)
    assert transformed["rmsd_sidechain_angstrom"] == pytest.approx(0.0, abs=1e-12)
    assert transformed["component_S_struct"] == pytest.approx(1.0)
    assert transformed["common_sidechain_pairs"] == 4  # OXT cannot inflate coverage.


def test_35_percent_identity_can_have_close_structural_agreement():
    # 7/20 identities, with all common CB coordinates rigidly superposable.
    # SER's unmatched OG contributes to expected target side-chain coverage.
    result = _compare(["ALA"] * 20, ["ALA"] * 7 + ["SER"] * 13)
    assert result["coordinate_coverage_bb"] == 1.0
    assert result["common_sidechain_pairs"] == 20
    assert result["expected_source_sidechain_atoms"] == 20
    assert result["expected_target_sidechain_atoms"] == 33
    assert result["coordinate_coverage_sc"] == pytest.approx(20 / 33)
    assert result["component_S_sc"] == pytest.approx(20 / 33)
    assert result["component_S_struct"] == pytest.approx((1 + 20 / 33) / 2)
    assert result["component_S_struct"] > 0.35 + 0.4
    assert result["rmsd_backbone_angstrom"] == pytest.approx(0.0, abs=1e-12)
    assert result["rmsd_sidechain_angstrom"] == pytest.approx(0.0, abs=1e-12)


def test_missing_named_atoms_reduce_coverage_without_changing_expected_counts():
    result = _compare(
        ["ALA", "SER", "THR", "VAL"],
        ["ALA", "SER", "THR", "VAL"],
        target_model={"omit": {(1, "N"), (2, "OG"), (3, "CG2")}},
    )
    assert result["common_backbone_pairs"] == 15
    assert result["coordinate_coverage_bb"] == pytest.approx(15 / 16)
    assert result["common_sidechain_pairs"] == 7
    assert result["expected_source_sidechain_atoms"] == 9
    assert result["expected_target_sidechain_atoms"] == 9
    assert result["coordinate_coverage_sc"] == pytest.approx(7 / 9)
    assert result["component_S_bb"] == pytest.approx(
        (15 / 16) * math.exp(-((result["rmsd_backbone_angstrom"] / 2.0) ** 2))
    )
    assert result["component_S_sc"] == pytest.approx(
        (7 / 9) * math.exp(-((result["rmsd_sidechain_angstrom"] / 3.0) ** 2))
    )


def test_missing_residue_and_sequence_gap_reduce_coverage_explicitly():
    deposited_gap = _compare_with_missing_model_residue()
    assert deposited_gap["reference_count_R"] == 4
    assert deposited_gap["comparable_count_C"] == 4
    assert deposited_gap["common_backbone_pairs"] == 12
    assert deposited_gap["common_sidechain_pairs"] == 3
    assert deposited_gap["expected_source_sidechain_atoms"] == 4
    assert deposited_gap["expected_target_sidechain_atoms"] == 4
    assert deposited_gap["coordinate_coverage_bb"] == pytest.approx(0.75)
    assert deposited_gap["coordinate_coverage_sc"] == pytest.approx(0.75)
    assert deposited_gap["component_S_struct"] == pytest.approx(0.75)
    partial = _compare(["ALA"] * 4, ["ALA", "ALA", None, "ALA"])
    assert partial["reference_count_R"] == 4
    assert partial["comparable_count_C"] == 3
    assert partial["component_S_struct"] == pytest.approx(0.75)


def _compare_with_missing_model_residue():
    source = _target("P12345", 1, 4)
    target = _target("Q12345", 101, 4)
    source_projection = _projection(source, ["ALA"] * 4)
    target_projection = _projection(target, ["ALA"] * 4)
    target_model = _model(target, ["ALA"] * 4)
    residues = dict(target_model.residues)
    del residues[2]
    target_model = CoordinateModel(
        target=target, residues=residues, provenance=target_model.provenance,
    )
    return compare_pocket_structures(source_projection, target_projection, _model(source, ["ALA"] * 4), target_model)


@pytest.mark.parametrize("names, match", [
    (["GLY"] * 4, "fewer_than_3_common_sidechain_atom_pairs"),
])
def test_insufficient_sidechain_atoms_fail_closed(names, match):
    with pytest.raises(StructureUnavailableError, match=match):
        _compare(names, names)


def test_too_few_and_collinear_ca_anchors_fail_closed():
    with pytest.raises(StructureUnavailableError, match="fewer_than_3_common_CA_anchors"):
        _compare(["ALA"] * 2, ["ALA"] * 2)
    with pytest.raises(StructureUnavailableError, match="noncollinear_CA_anchors"):
        _compare(
            ["ALA"] * 4,
            ["ALA"] * 4,
            source_model={"collinear": True},
            target_model={"collinear": True},
        )


def test_nonfinite_geometry_and_reflection_are_rejected(monkeypatch):
    source = _target("P12345", 1, 4)
    target = _target("Q12345", 101, 4)
    source_projection = _projection(source, ["ALA"] * 4)
    target_projection = _projection(target, ["ALA"] * 4)
    source_model = _model(source, ["ALA"] * 4)
    target_model = _model(target, ["ALA"] * 4)
    residue = target_model.residues[1]
    atoms = tuple(
        AtomRecord(atom.atom_name, (math.nan, *atom.xyz[1:]))
        if atom.atom_name == "CA" else atom
        for atom in residue.atoms
    )
    bad_model = CoordinateModel(
        target=target,
        residues={**target_model.residues, 1: CoordinateResidue(1, "ALA", atoms)},
        provenance=target_model.provenance,
    )
    with pytest.raises(StructureUnavailableError, match="non_finite_geometry"):
        compare_pocket_structures(source_projection, target_projection, source_model, bad_model)

    class ReflectionSVD:
        def set(self, source_points, target_points):
            pass

        def run(self):
            pass

        def get_rotran(self):
            return np.diag((-1.0, 1.0, 1.0)), np.zeros(3)

    monkeypatch.setattr("bromodomain_triage.homology.structure.SVDSuperimposer", ReflectionSVD)
    with pytest.raises(StructureUnavailableError, match="reflection_rejected"):
        compare_pocket_structures(source_projection, target_projection, source_model, target_model)


def test_no_structure_returns_no_combined_score():
    with pytest.raises(StructureUnavailableError, match="structure_unavailable"):
        _compare(["ALA"] * 4, ["ALA"] * 4, target_model={"collinear": True})
