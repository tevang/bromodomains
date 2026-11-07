"""Reference-MSA pocket projection and conservative structure fallback."""

from __future__ import annotations

import math
from dataclasses import replace
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import load_seed

from .artefacts import (
    PROJECTION_RULE_VERSION,
    canonical_json,
    sha256_text,
    validate_family_alignment,
    validate_pocket_projection,
    validate_reference_manifest,
    write_json,
)
from .errors import ReferenceValidationError, StructureUnavailableError
from .models import CoordinateResidue
from .pocket import AA3_TO_1

FALLBACK_CUTOFF_A = 3.5
AA1_TO_3 = {value: key for key, value in AA3_TO_1.items()}


def _target_identity(target: DomainTarget) -> dict[str, object]:
    return {
        "target_domain_id": target.target_domain_id,
        "accession": target.accession,
        "start": target.start,
        "end": target.end,
        "domain_sequence": target.domain_sequence,
    }


def _identity_contradictions(
    observed: Mapping, expected: Mapping[str, object], *, observed_label: str,
) -> list[str]:
    return [
        f"{field}: {observed_label}={observed.get(field)!r}, curated={value!r}"
        for field, value in expected.items()
        if observed.get(field) != value
    ]


def _alignment_maps(document: Mapping) -> dict[str, dict]:
    validate_family_alignment(document)
    return {row["target_domain_id"]: row for row in document["sequences"]}


def _column_for_domain_position(row: Mapping, domain_position: int) -> int:
    columns = [index for index, value in enumerate(row["residue_numbers"]) if value == domain_position]
    if len(columns) != 1:
        raise ReferenceValidationError(
            f"{row['target_domain_id']}: domain position {domain_position} occurs at {len(columns)} "
            "alignment columns; reference projection is not unambiguous"
        )
    return columns[0]


def _base_mapping(
    manifest: Mapping,
    reference_residue: Mapping,
    reference_column_zero_based: int,
) -> dict:
    return {
        "reference_column": reference_column_zero_based + 1,
        "reference_label_seq": reference_residue["reference_label_seq"],
        "reference_uniprot": reference_residue["reference_uniprot"],
        "reference_residue_name": reference_residue["residue_name"],
        "membership": dict(reference_residue["membership"]),
        "target_residue_name": None,
        "target_uniprot": None,
        "target_domain_position": None,
        "target_label_seq": None,
        "mapping_method": "unresolved",
        "status": "unresolved",
        "reason": None,
    }


def _set_target_residue(mapping: dict, target: DomainTarget, domain_position: int, method: str) -> None:
    if not 1 <= domain_position <= len(target.domain_sequence):
        raise ReferenceValidationError(
            f"{target.target_domain_id}: projected position {domain_position} outside curated sequence"
        )
    source_name = mapping["reference_residue_name"]
    target_name = AA1_TO_3[target.domain_sequence[domain_position - 1]]
    mapping.update({
        "target_residue_name": target_name,
        "target_uniprot": target.start + domain_position - 1,
        "target_domain_position": domain_position,
        "target_label_seq": None,
        "mapping_method": method,
        "status": "conserved" if source_name == target_name else "substitution",
        "reason": None,
    })


def _status_for_gap(mapping: Mapping) -> str:
    return "gap"


def _ca_xyz(residue: CoordinateResidue) -> np.ndarray | None:
    atom = residue.atom("CA")
    if atom is None or not all(math.isfinite(value) for value in atom.xyz):
        return None
    return np.asarray(atom.xyz, dtype=float)


def _noncollinear(points: np.ndarray) -> bool:
    if len(points) < 3 or not np.isfinite(points).all():
        return False
    centered = points - points.mean(axis=0)
    return bool(np.linalg.matrix_rank(centered, tol=1e-8) >= 2)


def _fit(source: list[CoordinateResidue], target: list[CoordinateResidue]) -> tuple[np.ndarray, np.ndarray]:
    source_points = np.asarray([_ca_xyz(residue) for residue in source], dtype=float)
    target_points = np.asarray([_ca_xyz(residue) for residue in target], dtype=float)
    if len(source_points) < 3 or not _noncollinear(source_points) or not _noncollinear(target_points):
        raise StructureUnavailableError(
            "structure_unavailable:fewer_than_3_noncollinear_CA_anchors"
        )
    superimposer = SVDSuperimposer()
    try:
        superimposer.set(source_points, target_points)
        superimposer.run()
        rotation, translation = superimposer.get_rotran()
    except Exception as exc:
        raise StructureUnavailableError(f"structure_unavailable:SVD_failed:{exc}") from exc
    if not np.isfinite(rotation).all() or not np.isfinite(translation).all():
        raise StructureUnavailableError("structure_unavailable:non_finite_superposition")
    if np.linalg.det(rotation) <= 0.0:
        raise StructureUnavailableError("structure_unavailable:reflection_rejected")
    return rotation, translation


def apply_structure_fallback(
    mappings: list[dict],
    *,
    reference_coordinates: Mapping[int, CoordinateResidue],
    target_coordinates: Mapping[int, CoordinateResidue],
) -> dict:
    """Fill unresolved MSA gaps by iterative, mutual, one-to-one CA matches.

    ``reference_coordinates`` is keyed by one-based alignment column. Only
    unresolved positions are eligible; existing MSA mappings are never
    revised. The return value audits accepted pairs and unresolved reasons.
    """
    pending = [
        mapping for mapping in sorted(mappings, key=lambda row: row["reference_column"])
        if mapping["target_residue_name"] is None
    ]
    claimed_target_positions = {
        mapping["target_domain_position"] for mapping in mappings
        if mapping["target_domain_position"] is not None
    }
    accepted: list[dict] = []
    failure: str | None = None
    while pending:
        anchors = []
        for mapping in mappings:
            position = mapping["target_domain_position"]
            source_residue = reference_coordinates.get(mapping["reference_column"])
            target_residue = target_coordinates.get(position) if position is not None else None
            if source_residue is not None and target_residue is not None:
                if _ca_xyz(source_residue) is not None and _ca_xyz(target_residue) is not None:
                    anchors.append((source_residue, target_residue))
        if len(anchors) < 3:
            failure = "structure_unavailable:fewer_than_3_common_CA_anchors"
            break
        try:
            rotation, translation = _fit(
                [pair[0] for pair in anchors], [pair[1] for pair in anchors]
            )
        except StructureUnavailableError as exc:
            failure = str(exc)
            break
        transformed: dict[int, np.ndarray] = {}
        for position, residue in target_coordinates.items():
            if position in claimed_target_positions:
                continue
            point = _ca_xyz(residue)
            if point is not None:
                transformed[position] = np.dot(point, rotation) + translation
        # Target -> nearest reference tie-break is always alignment column.
        nearest_reference_for_target: dict[int, tuple[float, int]] = {}
        distances: dict[tuple[int, int], float] = {}
        for mapping in pending:
            column = mapping["reference_column"]
            source_residue = reference_coordinates.get(column)
            source_ca = _ca_xyz(source_residue) if source_residue is not None else None
            if source_ca is None:
                continue
            for position, target_ca in transformed.items():
                distance = float(np.linalg.norm(source_ca - target_ca))
                distances[column, position] = distance
                incumbent = nearest_reference_for_target.get(position)
                candidate = (distance, column)
                if incumbent is None or candidate < incumbent:
                    nearest_reference_for_target[position] = candidate
        column_best: dict[int, tuple[float, int]] = {}
        for (column, position), distance in distances.items():
            incumbent = column_best.get(column)
            candidate = (distance, position)
            if incumbent is None or candidate < incumbent:
                column_best[column] = candidate
        newly_accepted = []
        for mapping in pending:
            column = mapping["reference_column"]
            best = column_best.get(column)
            if best is None:
                continue
            distance, position = best
            if distance > FALLBACK_CUTOFF_A:
                continue
            if nearest_reference_for_target.get(position) != (distance, column):
                continue  # conservative mutual-nearest requirement
            if position in claimed_target_positions:
                continue
            newly_accepted.append((mapping, position, distance))
        if not newly_accepted:
            failure = "structure_fallback:no_mutual_one_to_one_pairs_within_3.5A"
            break
        for mapping, position, distance in newly_accepted:
            # Reference-column order and unique claims preserve one-to-one
            # assignment even if arithmetic ties occur.
            if position in claimed_target_positions:
                continue
            domain_start = mapping.get("_target_start")
            # Target sequence comes from a private immutable value attached
            # by project_domains only during this function call.
            target = mapping["_target_object"]
            _set_target_residue(mapping, target, position, "structure_fallback")
            mapping["target_label_seq"] = target_coordinates[position].label_seq
            mapping["fallback_CA_distance_angstrom"] = distance
            claimed_target_positions.add(position)
            accepted.append({
                "reference_column": mapping["reference_column"],
                "target_domain_position": position,
                "CA_distance_angstrom": distance,
            })
        accepted_columns = {row["reference_column"] for row in accepted}
        pending = [mapping for mapping in pending if mapping["reference_column"] not in accepted_columns]
    for mapping in mappings:
        mapping.pop("_target_object", None)
        mapping.pop("_target_start", None)
        if mapping["target_residue_name"] is None:
            mapping["status"] = "gap" if mapping["mapping_method"] == "msa_gap" else "unresolved"
            base_reason = mapping.get("reason") or "unresolved:reference-column mapping is not unique"
            if failure and "structure_fallback_not_resolved" not in base_reason:
                mapping["reason"] = base_reason + f";{failure}"
    return {"accepted": accepted, "unresolved_reason": failure}


def project_domains(
    family: Mapping,
    manifest: Mapping,
    targets: Iterable[DomainTarget] | None = None,
    *,
    coordinate_models: Mapping[str, tuple[Mapping[int, CoordinateResidue], Mapping[int, CoordinateResidue]]] | None = None,
    ambiguity_diagnostics: Mapping[str, Mapping[int, str]] | None = None,
) -> dict:
    """Project every reference pocket residue through the family alignment.

    Optional coordinate_models maps target id to (reference-column residues,
    target-domain-position residues). Structure fallback runs only for MSA
    gaps/ambiguity, never because a score happens to be low.
    """
    validate_reference_manifest(manifest)
    alignment = _alignment_maps(family)
    targets = sorted(
        list(targets if targets is not None else load_seed().records),
        key=lambda target: target.target_domain_id,
    )
    if len(alignment) != len(targets) or set(alignment) != {target.target_domain_id for target in targets}:
        raise ReferenceValidationError("family alignment and curated target IDs differ")
    for target in targets:
        contradictions = _identity_contradictions(
            alignment[target.target_domain_id], _target_identity(target), observed_label="alignment",
        )
        if contradictions:
            raise ReferenceValidationError(
                f"family alignment target identity contradicts curated target {target.target_domain_id}: "
                + "; ".join(contradictions)
            )
    reference_id = manifest["target_domain"]["target_domain_id"]
    if reference_id not in alignment:
        raise ReferenceValidationError(f"reference target {reference_id} is absent from family alignment")
    reference_target = next(
        target for target in targets if target.target_domain_id == reference_id
    )
    expected_identity = _target_identity(reference_target)
    contradictions = _identity_contradictions(
        manifest["target_domain"], expected_identity, observed_label="manifest",
    )
    if contradictions:
        raise ReferenceValidationError(
            "reference manifest target identity contradicts curated target: "
            + "; ".join(contradictions)
        )
    reference_row = alignment[reference_id]
    alignment_contradictions = _identity_contradictions(
        manifest["target_domain"],
        {field: reference_row.get(field) for field in expected_identity},
        observed_label="manifest",
    )
    if alignment_contradictions:
        raise ReferenceValidationError(
            "reference manifest target identity contradicts family alignment row: "
            + "; ".join(alignment_contradictions)
        )
    reference_start = reference_target.start
    columns_by_position = {}
    for residue in manifest["residues"]:
        domain_position = residue["reference_uniprot"] - reference_start + 1
        columns_by_position[domain_position] = _column_for_domain_position(reference_row, domain_position)
    if len(set(columns_by_position.values())) != len(columns_by_position):
        raise ReferenceValidationError("reference pocket residues do not occupy unique family columns")
    projections = []
    ambiguity_diagnostics = ambiguity_diagnostics or {}
    coordinate_models = coordinate_models or {}
    for target in targets:
        target_row = alignment[target.target_domain_id]
        mappings = []
        for source_residue in sorted(manifest["residues"], key=lambda row: columns_by_position[row["reference_uniprot"] - reference_start + 1]):
            domain_position = source_residue["reference_uniprot"] - reference_start + 1
            column = columns_by_position[domain_position]
            mapping = _base_mapping(manifest, source_residue, column)
            diagnostic = ambiguity_diagnostics.get(target.target_domain_id, {}).get(column + 1)
            if diagnostic:
                mapping.update({
                    "mapping_method": "unresolved", "status": "unresolved",
                    "reason": f"ambiguous_msa:{diagnostic}",
                })
            else:
                target_position = target_row["residue_numbers"][column]
                if target_position is None:
                    mapping.update({
                        "mapping_method": "msa_gap", "status": "gap",
                        "reason": f"msa_gap:no target residue at reference alignment column {column + 1}",
                    })
                else:
                    _set_target_residue(mapping, target, target_position, "msa")
            mappings.append(mapping)
        fallback_audit = None
        if target.target_domain_id in coordinate_models and any(
            mapping["target_residue_name"] is None for mapping in mappings
        ):
            for mapping in mappings:
                mapping["_target_object"] = target
            reference_coordinates, target_coordinates = coordinate_models[target.target_domain_id]
            fallback_audit = apply_structure_fallback(
                mappings,
                reference_coordinates=reference_coordinates,
                target_coordinates=target_coordinates,
            )
        mapped_count = sum(mapping["target_residue_name"] is not None for mapping in mappings)
        projections.append({
            "target_domain_id": target.target_domain_id,
            "accession": target.accession,
            "start": target.start,
            "end": target.end,
            "domain_sequence": target.domain_sequence,
            "mapping_coverage": mapped_count / len(mappings),
            "mapped_count": mapped_count,
            "mappings": mappings,
            "structure_fallback": fallback_audit,
        })
    document = {
        "schema_version": 1,
        "rule_version": PROJECTION_RULE_VERSION,
        "family_alignment_sha256": sha256_text(canonical_json(family)),
        "reference_manifest_sha256": sha256_text(canonical_json(manifest)),
        "reference_target_domain_id": reference_id,
        "reference_pocket_size": len(manifest["residues"]),
        "projections": projections,
    }
    validate_pocket_projection(document)
    return document


def write_pocket_projection(document: dict, path: str | Path = "data/homology/pocket_projections.json") -> None:
    write_json(path, document, validate_pocket_projection)
