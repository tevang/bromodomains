"""Backbone-led pocket superposition and design-rule-1 structural scores."""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any

import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer

from .artefacts import STRUCTURE_RULE_VERSION
from .errors import ReferenceValidationError, StructureUnavailableError
from .models import CoordinateModel, CoordinateResidue

BACKBONE_ATOMS = ("N", "CA", "C", "O")

# Standard deposited heavy-atom names. Counts include atoms that are absent
# from a particular deposit, so missing and chemically non-corresponding atoms
# reduce coverage rather than disappearing from the denominator.
STANDARD_SIDECHAIN_ATOMS: dict[str, tuple[str, ...]] = {
    "ALA": ("CB",),
    "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("CB", "CG", "OD1", "ND2"),
    "ASP": ("CB", "CG", "OD1", "OD2"),
    "CYS": ("CB", "SG"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "GLY": (),
    "HIS": ("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
    "ILE": ("CB", "CG1", "CG2", "CD1"),
    "LEU": ("CB", "CG", "CD1", "CD2"),
    "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "MET": ("CB", "CG", "SD", "CE"),
    "PHE": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "PRO": ("CB", "CG", "CD"),
    "SER": ("CB", "OG"),
    "THR": ("CB", "OG1", "CG2"),
    "TRP": ("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "TYR": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "VAL": ("CB", "CG1", "CG2"),
}


def expected_sidechain_atom_count(residue_name: str) -> int:
    """Expected standard heavy side-chain atoms for one mapped residue."""
    try:
        return len(STANDARD_SIDECHAIN_ATOMS[residue_name.upper()])
    except KeyError as exc:
        raise ReferenceValidationError(
            f"no standard heavy-atom model for mapped residue {residue_name!r}"
        ) from exc


def paired_projection_mappings(
    source_projection: Mapping[str, Any],
    target_projection: Mapping[str, Any],
) -> list[tuple[Mapping[str, Any], Mapping[str, Any]]]:
    """Align source/target pocket rows strictly by common reference columns."""
    source_rows = source_projection.get("mappings")
    target_rows = target_projection.get("mappings")
    if not isinstance(source_rows, list) or not isinstance(target_rows, list):
        raise ReferenceValidationError("pocket comparison requires two projection mapping lists")
    source_by_column = {row.get("reference_column"): row for row in source_rows}
    target_by_column = {row.get("reference_column"): row for row in target_rows}
    if len(source_by_column) != len(source_rows) or len(target_by_column) != len(target_rows):
        raise ReferenceValidationError("duplicate reference columns in pocket projection")
    if set(source_by_column) != set(target_by_column) or not source_by_column:
        raise ReferenceValidationError("source and target reference pocket columns differ or are empty")
    pairs = []
    for column in sorted(source_by_column):
        source = source_by_column[column]
        target = target_by_column[column]
        for field in (
            "reference_label_seq", "reference_uniprot", "reference_residue_name", "membership",
        ):
            if source.get(field) != target.get(field):
                raise ReferenceValidationError(
                    f"reference-column contradiction at {column}: {field} differs"
                )
        pairs.append((source, target))
    return pairs


def _unavailable(reason: str) -> StructureUnavailableError:
    return StructureUnavailableError(f"structure_unavailable:{reason}")


def _common_xyz(
    source_residue: CoordinateResidue,
    target_residue: CoordinateResidue,
    atom_name: str,
    column: int,
) -> tuple[np.ndarray, np.ndarray] | None:
    source_atom = source_residue.atom(atom_name)
    target_atom = target_residue.atom(atom_name)
    if source_atom is None or target_atom is None:
        return None
    source_xyz = np.asarray(source_atom.xyz, dtype=float)
    target_xyz = np.asarray(target_atom.xyz, dtype=float)
    if source_xyz.shape != (3,) or target_xyz.shape != (3,) or not (
        np.isfinite(source_xyz).all() and np.isfinite(target_xyz).all()
    ):
        raise _unavailable(f"non_finite_geometry:column_{column}:{atom_name}")
    return source_xyz, target_xyz


def _noncollinear(points: np.ndarray) -> bool:
    if len(points) < 3 or not np.isfinite(points).all():
        return False
    centered = points - points.mean(axis=0)
    return bool(np.linalg.matrix_rank(centered, tol=1e-8) >= 2)


def _backbone_fit(source: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    superimposer = SVDSuperimposer()
    try:
        superimposer.set(source, target)
        superimposer.run()
        rotation, translation = superimposer.get_rotran()
    except Exception as exc:
        raise _unavailable(f"SVD_failed:{exc}") from exc
    rotation = np.asarray(rotation, dtype=float)
    translation = np.asarray(translation, dtype=float)
    if rotation.shape != (3, 3) or translation.shape != (3,) or not (
        np.isfinite(rotation).all() and np.isfinite(translation).all()
    ):
        raise _unavailable("non_finite_superposition")
    if np.linalg.det(rotation) <= 0.0:
        raise _unavailable("reflection_rejected")
    transformed = np.dot(target, rotation) + translation
    if not np.isfinite(transformed).all():
        raise _unavailable("non_finite_superposition")
    return rotation, translation


def _rmsd(source: np.ndarray, transformed_target: np.ndarray) -> float:
    if len(source) == 0 or source.shape != transformed_target.shape:
        raise _unavailable("empty_or_inconsistent_RMSD_coordinates")
    squared = np.sum((source - transformed_target) ** 2, axis=1)
    value = float(np.sqrt(np.mean(squared)))
    if not math.isfinite(value):
        raise _unavailable("non_finite_RMSD")
    return value


def compare_pocket_structures(
    source_projection: Mapping[str, Any],
    target_projection: Mapping[str, Any],
    source_model: CoordinateModel,
    target_model: CoordinateModel,
) -> dict[str, Any]:
    """Superpose the target backbone onto the source and return structural scores.

    A missing/ambiguous model or insufficient atom geometry raises an exact
    ``structure_unavailable:<reason>`` error. It never returns a sequence-only
    surrogate for the combined sequence-and-structure component.
    """
    if source_model.target.target_domain_id != source_projection.get("target_domain_id"):
        raise _unavailable("source_coordinate_model_target_mismatch")
    if target_model.target.target_domain_id != target_projection.get("target_domain_id"):
        raise _unavailable("target_coordinate_model_target_mismatch")
    pairs = paired_projection_mappings(source_projection, target_projection)
    comparable = [
        (source, target) for source, target in pairs
        if source.get("target_residue_name") is not None
        and target.get("target_residue_name") is not None
        and source.get("target_domain_position") is not None
        and target.get("target_domain_position") is not None
    ]
    if not comparable:
        raise _unavailable("no_common_mapped_pocket_residues")

    backbone_pairs: list[tuple[np.ndarray, np.ndarray]] = []
    sidechain_pairs: list[tuple[np.ndarray, np.ndarray]] = []
    ca_anchors: list[tuple[np.ndarray, np.ndarray]] = []
    expected_source = 0
    expected_target = 0
    for source, target in comparable:
        column = int(source["reference_column"])
        source_position = int(source["target_domain_position"])
        target_position = int(target["target_domain_position"])
        source_residue = source_model.residue(source_position)
        target_residue = target_model.residue(target_position)
        source_name = str(source["target_residue_name"]).upper()
        target_name = str(target["target_residue_name"]).upper()
        # A deposited residue gap contributes zero common atoms but remains in
        # every expected denominator. Other mapped residues can still provide
        # a sufficient, explicitly partial superposition.
        expected_source += expected_sidechain_atom_count(source_name)
        expected_target += expected_sidechain_atom_count(target_name)
        if source_residue is None or target_residue is None:
            continue
        if source_residue.residue_name.upper() != source_name:
            raise _unavailable(f"source_coordinate_residue_contradiction:column_{column}")
        if target_residue.residue_name.upper() != target_name:
            raise _unavailable(f"target_coordinate_residue_contradiction:column_{column}")

        for atom_name in BACKBONE_ATOMS:
            coordinates = _common_xyz(source_residue, target_residue, atom_name, column)
            if coordinates is not None:
                backbone_pairs.append(coordinates)
                if atom_name == "CA":
                    ca_anchors.append(coordinates)
        # Restrict matching to chemically defined side-chain names. Terminal
        # OXT/unknown deposition labels are not silently counted as side chain.
        common_sidechain_names = sorted(
            set(STANDARD_SIDECHAIN_ATOMS[source_name])
            & set(STANDARD_SIDECHAIN_ATOMS[target_name])
        )
        for atom_name in common_sidechain_names:
            coordinates = _common_xyz(source_residue, target_residue, atom_name, column)
            if coordinates is not None:
                sidechain_pairs.append(coordinates)

    if len(ca_anchors) < 3:
        raise _unavailable("fewer_than_3_common_CA_anchors")
    source_ca = np.asarray([pair[0] for pair in ca_anchors], dtype=float)
    target_ca = np.asarray([pair[1] for pair in ca_anchors], dtype=float)
    if not _noncollinear(source_ca) or not _noncollinear(target_ca):
        raise _unavailable("fewer_than_3_noncollinear_CA_anchors")
    if len(backbone_pairs) == 0:
        raise _unavailable("no_common_backbone_atom_pairs")
    if len(sidechain_pairs) < 3:
        raise _unavailable("fewer_than_3_common_sidechain_atom_pairs")

    source_backbone = np.asarray([pair[0] for pair in backbone_pairs], dtype=float)
    target_backbone = np.asarray([pair[1] for pair in backbone_pairs], dtype=float)
    rotation, translation = _backbone_fit(source_backbone, target_backbone)
    transformed_backbone = np.dot(target_backbone, rotation) + translation
    rmsd_backbone = _rmsd(source_backbone, transformed_backbone)

    source_sidechain = np.asarray([pair[0] for pair in sidechain_pairs], dtype=float)
    target_sidechain = np.asarray([pair[1] for pair in sidechain_pairs], dtype=float)
    transformed_sidechain = np.dot(target_sidechain, rotation) + translation
    if not np.isfinite(transformed_sidechain).all():
        raise _unavailable("non_finite_superposition")
    rmsd_sidechain = _rmsd(source_sidechain, transformed_sidechain)

    reference_count = len(pairs)
    comparable_count = len(comparable)
    coverage_sequence = comparable_count / reference_count
    coverage_backbone = len(backbone_pairs) / (4 * comparable_count)
    sidechain_denominator = max(expected_source, expected_target)
    coverage_sidechain = (
        len(sidechain_pairs) / sidechain_denominator if sidechain_denominator else 0.0
    )
    for name, value in (
        ("coordinate_coverage_bb", coverage_backbone),
        ("coordinate_coverage_sc", coverage_sidechain),
    ):
        if not math.isfinite(value) or not 0.0 <= value <= 1.0:
            raise _unavailable(f"invalid_{name}:{value!r}")
    component_bb = coverage_backbone * math.exp(-((rmsd_backbone / 2.0) ** 2))
    component_sc = coverage_sidechain * math.exp(-((rmsd_sidechain / 3.0) ** 2))
    component_struct = coverage_sequence * (component_bb + component_sc) / 2.0
    for name, value in (
        ("component_S_bb", component_bb),
        ("component_S_sc", component_sc),
        ("component_S_struct", component_struct),
    ):
        if not math.isfinite(value) or not 0.0 <= value <= 1.0:
            raise _unavailable(f"invalid_{name}:{value!r}")

    return {
        "status": "ok",
        "structure_unavailable_reason": None,
        "structure_rule_version": STRUCTURE_RULE_VERSION,
        "reference_count_R": reference_count,
        "comparable_count_C": comparable_count,
        "rmsd_backbone_angstrom": rmsd_backbone,
        "rmsd_sidechain_angstrom": rmsd_sidechain,
        "coordinate_coverage_bb": coverage_backbone,
        "coordinate_coverage_sc": coverage_sidechain,
        "component_S_bb": component_bb,
        "component_S_sc": component_sc,
        "component_S_struct": component_struct,
        "common_CA_anchors": len(ca_anchors),
        "common_backbone_pairs": len(backbone_pairs),
        "common_sidechain_pairs": len(sidechain_pairs),
        "expected_source_sidechain_atoms": expected_source,
        "expected_target_sidechain_atoms": expected_target,
        "backbone_fit": "all_common_N_CA_C_O_pairs_target_onto_source",
        "sidechain_evaluation": "same_backbone_transform_common_standard_atom_names",
    }
