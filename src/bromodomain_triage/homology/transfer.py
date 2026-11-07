"""Transparent pocket-transfer scores, differences, and immutable records."""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

from .alignment import whole_domain_context
from .artefacts import (
    FAMILY_ALIGNMENT_RULE_VERSION,
    SEQUENCE_RULE_VERSION,
    STRUCTURE_RULE_VERSION,
    TRANSFER_RECORD_SCHEMA_VERSION,
    TRANSFER_RULE_VERSION,
    UNCALIBRATED_REASON,
    WHOLE_DOMAIN_RULE_VERSION,
    canonical_json,
    content_hash,
    sha256_text,
    validate_calibration_status,
    validate_pocket_projection,
    validate_transfer_record,
    write_jsonl,
)
from .errors import ArtefactValidationError, ReferenceValidationError
from .models import CoordinateModel
from .structure import compare_pocket_structures, paired_projection_mappings


def sequence_components(
    source_projection: Mapping[str, Any],
    target_projection: Mapping[str, Any],
) -> dict[str, Any]:
    """Return ``I_seq``, ``c_seq`` and their full-precision product ``S_seq``."""
    pairs = paired_projection_mappings(source_projection, target_projection)
    comparable = [
        (source, target) for source, target in pairs
        if source.get("target_residue_name") is not None
        and target.get("target_residue_name") is not None
        and source.get("target_domain_position") is not None
        and target.get("target_domain_position") is not None
    ]
    if not comparable:
        raise ReferenceValidationError("sequence_unavailable:no_common_mapped_pocket_residues")
    matches = sum(
        str(source["target_residue_name"]).upper() == str(target["target_residue_name"]).upper()
        for source, target in comparable
    )
    reference_count = len(pairs)
    comparable_count = len(comparable)
    identity = matches / comparable_count
    coverage = comparable_count / reference_count
    component = identity * coverage
    return {
        "sequence_rule_version": SEQUENCE_RULE_VERSION,
        "identity_I_seq": identity,
        "coverage_c_seq": coverage,
        "component_S_seq": component,
        "reference_count_R": reference_count,
        "comparable_count_C": comparable_count,
        "match_count": matches,
    }


def _difference_status(source: Mapping[str, Any], target: Mapping[str, Any]) -> str:
    if source.get("target_residue_name") is not None and target.get("target_residue_name") is not None:
        return "substitution"
    if source.get("target_residue_name") is None and target.get("target_residue_name") is None:
        if source.get("status") == "gap" and target.get("status") == "gap":
            return "gap"
        return "unresolved"
    unresolved = target if target.get("target_residue_name") is None else source
    return "gap" if unresolved.get("status") == "gap" else "unresolved"


def residue_differences(
    source_projection: Mapping[str, Any],
    target_projection: Mapping[str, Any],
) -> list[dict[str, Any]]:
    """Enumerate every substitution, gap, or unresolved reference-column pair."""
    differences = []
    for source, target in paired_projection_mappings(source_projection, target_projection):
        if (
            source.get("target_residue_name") is not None
            and target.get("target_residue_name") is not None
            and str(source["target_residue_name"]).upper()
            == str(target["target_residue_name"]).upper()
        ):
            continue
        status = _difference_status(source, target)
        differences.append({
            "reference_column": source["reference_column"],
            "reference_label_seq": source["reference_label_seq"],
            "reference_uniprot": source["reference_uniprot"],
            "reference_residue_name": source["reference_residue_name"],
            "membership": dict(source["membership"]),
            "source_target_domain_id": source_projection["target_domain_id"],
            "claimed_target_domain_id": target_projection["target_domain_id"],
            "source_residue_name": source.get("target_residue_name"),
            "source_uniprot": source.get("target_uniprot"),
            "source_domain_position": source.get("target_domain_position"),
            "source_label_seq": source.get("target_label_seq"),
            "target_residue_name": target.get("target_residue_name"),
            "target_uniprot": target.get("target_uniprot"),
            "target_domain_position": target.get("target_domain_position"),
            "target_label_seq": target.get("target_label_seq"),
            "source_mapping_method": source.get("mapping_method"),
            "target_mapping_method": target.get("mapping_method"),
            "status": status,
            "source_reason": source.get("reason"),
            "target_reason": target.get("reason"),
        })
    return differences


def _coordinate_provenance(model: CoordinateModel) -> dict[str, Any]:
    provenance = dict(model.provenance)
    provenance.update({
        "resolution_angstrom": model.resolution_angstrom,
        "pocket_plddt": dict(model.pocket_plddt),
    })
    return provenance


def _target_record(model: CoordinateModel) -> dict[str, Any]:
    target = model.target
    return {
        "target_domain_id": target.target_domain_id,
        "accession": target.accession,
        "start": target.start,
        "end": target.end,
        "domain_sequence": target.domain_sequence,
        "organism": target.organism,
        "protein_name": target.protein_name,
    }


def _projection_row(document: Mapping[str, Any], target_domain_id: str) -> dict[str, Any]:
    matches = [row for row in document["projections"] if row["target_domain_id"] == target_domain_id]
    if len(matches) != 1:
        raise ReferenceValidationError(
            f"projection must contain exactly one row for {target_domain_id}, found {len(matches)}"
        )
    return matches[0]


def build_transfer_record(
    projection_document: Mapping[str, Any],
    *,
    source_model: CoordinateModel,
    target_model: CoordinateModel,
    source_reported_whole_domain_identity: float | None = None,
    calibration_status: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Build one complete transfer record without whole-protein score terms.

    Structural insufficiency propagates as ``StructureUnavailableError``;
    this function never replaces it with ``S_seq`` or a sequence-only score.
    """
    validate_pocket_projection(projection_document)
    source_projection = _projection_row(projection_document, source_model.target.target_domain_id)
    target_projection = _projection_row(projection_document, target_model.target.target_domain_id)
    sequence = sequence_components(source_projection, target_projection)
    structure = compare_pocket_structures(
        source_projection, target_projection, source_model, target_model,
    )
    similarity = 0.5 * sequence["component_S_seq"] + 0.5 * structure["component_S_struct"]
    distance = 1.0 - similarity
    if not all(math.isfinite(value) and 0.0 <= value <= 1.0 for value in (similarity, distance)):
        raise ReferenceValidationError("combined transfer score is outside [0,1]")

    calibration_id = None
    confidence_value = None
    confidence_reason = UNCALIBRATED_REASON
    confidence_scale = None
    if calibration_status is not None:
        validate_calibration_status(calibration_status)
        if calibration_status["status"] == "calibrated":
            # Local import avoids coupling structural-only users to calibration.
            from .calibration import scale_confidence

            confidence_scale = scale_confidence(calibration_status, similarity)
            calibration_id = calibration_status["calibration_id"]
            confidence_value = confidence_scale["confidence_value"]
            confidence_reason = f"paired-screen one-anchor scale:{calibration_id}"

    differences = residue_differences(source_projection, target_projection)
    document = {
        "schema_version": TRANSFER_RECORD_SCHEMA_VERSION,
        "record_hash": "",
        "transfer_rule_version": TRANSFER_RULE_VERSION,
        "sequence_rule_version": SEQUENCE_RULE_VERSION,
        "structure_rule_version": STRUCTURE_RULE_VERSION,
        "whole_domain_rule_version": WHOLE_DOMAIN_RULE_VERSION,
        "family_alignment_rule_version": FAMILY_ALIGNMENT_RULE_VERSION,
        "source_target": _target_record(source_model),
        "claimed_target": _target_record(target_model),
        "sequence": sequence,
        "structure": structure,
        "transfer_similarity": similarity,
        "transfer_distance": distance,
        "whole_domain_context": whole_domain_context(
            source_model.target,
            target_model.target,
            source_reported_whole_domain_identity,
        ),
        "differences": differences,
        "difference_count": len(differences),
        "coordinate_provenance": {
            "source": _coordinate_provenance(source_model),
            "target": _coordinate_provenance(target_model),
        },
        "pocket_projection": {
            "rule_version": projection_document["rule_version"],
            "family_alignment_sha256": projection_document["family_alignment_sha256"],
            "reference_manifest_sha256": projection_document["reference_manifest_sha256"],
            "reference_target_domain_id": projection_document["reference_target_domain_id"],
            "source_projection_sha256": sha256_text(canonical_json(source_projection)),
            "claimed_projection_sha256": sha256_text(canonical_json(target_projection)),
        },
        "calibration_id": calibration_id,
        "confidence_value": confidence_value,
        "confidence_reason": confidence_reason,
        "confidence_scale": confidence_scale,
    }
    document["record_hash"] = content_hash(document)
    validate_transfer_record(document)
    return document


def write_transfer_records(
    records: Iterable[Mapping[str, Any]],
    path: str | Path = "data/homology/transfer_records.jsonl",
) -> bytes:
    """Write unique transfer records in stable pair/hash order."""
    rows = list(records)
    hashes = [row.get("record_hash") for row in rows]
    if len(hashes) != len(set(hashes)):
        raise ArtefactValidationError("duplicate immutable transfer record hash")
    return write_jsonl(
        path,
        rows,
        validate_transfer_record,
        sort_key=lambda row: (
            row["source_target"]["target_domain_id"],
            row["claimed_target"]["target_domain_id"],
            row["record_hash"],
        ),
    )
