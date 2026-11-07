"""Versioned, deterministic, atomic stores for derived homology artefacts.

All timestamps in these records are *source* provenance. Serialisation never
inserts wall-clock time, randomly generated identifiers, or environment paths.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import tempfile
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from typing import Any

from .errors import ArtefactValidationError

FAMILY_ALIGNMENT_SCHEMA_VERSION = 1
REFERENCE_MANIFEST_SCHEMA_VERSION = 1
POCKET_PROJECTION_SCHEMA_VERSION = 1
TRANSFER_RECORD_SCHEMA_VERSION = 1
CALIBRATION_STATUS_SCHEMA_VERSION = 1

FAMILY_ALIGNMENT_RULE_VERSION = "famsa-family-v1"
POCKET_RULE_VERSION = "aly-pocket-v1"
PROJECTION_RULE_VERSION = "reference-column-projection-v1"
SEQUENCE_RULE_VERSION = "reference-pocket-sequence-v1"
STRUCTURE_RULE_VERSION = "1"
TRANSFER_RULE_VERSION = "equal-seq-struct-v1"
WHOLE_DOMAIN_RULE_VERSION = "needleman-wunsch-v1:+2/-1/-2:diag-up-left"
CALIBRATION_RULE_VERSION = "paired-orthologue-one-anchor-v1"
UNCALIBRATED_REASON = "uncalibrated:no paired orthologue observations"

Validator = Callable[[Mapping[str, Any]], None]


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8"))


def canonical_json(document: Mapping[str, Any]) -> str:
    """Round-trip-safe, finite JSON with stable keys and separators."""
    try:
        text = json.dumps(
            document,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        )
    except (TypeError, ValueError) as exc:
        raise ArtefactValidationError(f"non-canonical JSON value: {exc}") from exc
    return text + "\n"


def content_hash(record: Mapping[str, Any]) -> str:
    """Hash a transfer record without its self-referential ``record_hash``."""
    payload = {key: value for key, value in record.items() if key != "record_hash"}
    return sha256_text(canonical_json(payload))


def _atomic_write(path: Path, payload: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(payload)
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def atomic_write_text(path: str | Path, text: str) -> bytes:
    """Atomically write already-deterministic UTF-8 text."""
    payload = text.encode("utf-8")
    _atomic_write(Path(path), payload.decode("utf-8"))
    return payload


def _require(document: Mapping[str, Any], fields: Iterable[str], context: str) -> None:
    if not isinstance(document, Mapping):
        raise ArtefactValidationError(f"{context}: expected an object")
    missing = sorted(set(fields) - set(document))
    if missing:
        raise ArtefactValidationError(f"{context}: missing fields: {', '.join(missing)}")


def _version(document: Mapping[str, Any], expected: int, context: str) -> None:
    if document.get("schema_version") != expected:
        raise ArtefactValidationError(
            f"{context}: schema_version must be {expected}, got {document.get('schema_version')!r}"
        )


def _nonempty(value: object, field: str, context: str) -> None:
    if not isinstance(value, str) or not value:
        raise ArtefactValidationError(f"{context}: {field} must be a non-empty string")


def _sha(value: object, field: str, context: str) -> None:
    if not (isinstance(value, str) and len(value) == 64):
        raise ArtefactValidationError(f"{context}: {field} must be a sha256 hex digest")
    try:
        int(value, 16)
    except ValueError as exc:
        raise ArtefactValidationError(f"{context}: {field} must be hexadecimal") from exc


def validate_family_alignment(document: Mapping[str, Any]) -> None:
    context = "family_alignment"
    _version(document, FAMILY_ALIGNMENT_SCHEMA_VERSION, context)
    _require(document, (
        "rule_version", "algorithm", "package_versions", "input_sequence_sha256",
        "target_count", "human_reference_count", "fungal_target_count", "alignment_length",
        "sequences",
    ), context)
    if document["algorithm"] != "FAMSA" or document["rule_version"] != FAMILY_ALIGNMENT_RULE_VERSION:
        raise ArtefactValidationError(f"{context}: unsupported alignment rule")
    _sha(document["input_sequence_sha256"], "input_sequence_sha256", context)
    versions = document["package_versions"]
    _require(versions, ("biopython", "pyfamsa"), f"{context}.package_versions")
    rows = document["sequences"]
    if not isinstance(rows, list) or len(rows) != document["target_count"]:
        raise ArtefactValidationError(f"{context}: target_count does not match sequences")
    ids = [row.get("target_domain_id") for row in rows if isinstance(row, Mapping)]
    if ids != sorted(ids) or len(ids) != len(set(ids)):
        raise ArtefactValidationError(f"{context}: sequences must have unique target-domain order")
    length = document["alignment_length"]
    for index, row in enumerate(rows):
        where = f"{context}.sequences[{index}]"
        _require(row, (
            "target_domain_id", "accession", "start", "end", "organism",
            "domain_sequence", "aligned_sequence", "residue_numbers",
        ), where)
        if len(row["aligned_sequence"]) != length or len(row["residue_numbers"]) != length:
            raise ArtefactValidationError(f"{where}: alignment/residue-number length mismatch")
        if "".join(c for c in row["aligned_sequence"] if c != "-") != row["domain_sequence"]:
            raise ArtefactValidationError(f"{where}: aligned sequence contradicts curated sequence")
        if len(row["domain_sequence"]) != row["end"] - row["start"] + 1:
            raise ArtefactValidationError(f"{where}: curated boundaries/sequence mismatch")


def validate_reference_manifest(document: Mapping[str, Any]) -> None:
    context = "reference_manifest"
    _version(document, REFERENCE_MANIFEST_SCHEMA_VERSION, context)
    _require(document, (
        "rule_version", "cutoff_angstrom", "source", "target_domain", "uniprot_mapping",
        "loop_boundaries", "residues",
    ), context)
    if document["rule_version"] != POCKET_RULE_VERSION or document["cutoff_angstrom"] != 5.0:
        raise ArtefactValidationError(f"{context}: pocket must use the versioned 5.0 A rule")
    _require(document["source"], (
        "pdb_id", "chain_label", "chain_auth", "model", "ligand_instance", "ligand_comp_id",
        "coordinate_sha256", "source_url", "licence", "selection_rule",
    ), f"{context}.source")
    _sha(document["source"]["coordinate_sha256"], "source.coordinate_sha256", context)
    if document["source"]["ligand_comp_id"] != "ALY":
        raise ArtefactValidationError(f"{context}.source: ligand must be ALY")
    _require(document["target_domain"], (
        "target_domain_id", "accession", "start", "end", "domain_sequence",
    ), f"{context}.target_domain")
    _require(document["uniprot_mapping"], ("method", "evidence"), f"{context}.uniprot_mapping")
    loops = document["loop_boundaries"]
    for loop in ("ZA", "BC"):
        _require(loops.get(loop, {}), ("start_label_seq", "end_label_seq", "evidence"), f"{context}.{loop}")
        evidence = loops[loop]["evidence"]
        _nonempty(evidence, "evidence", f"{context}.{loop}")
        public_audit = (
            evidence.startswith("PDB ")
            and "_struct_conf" in evidence
            and "doi:" in evidence
            and f"{loop}=inter-" in evidence
        )
        synthetic_test_audit = evidence.startswith("synthetic explicit ")
        if not (public_audit or synthetic_test_audit):
            raise ArtefactValidationError(
                f"{context}.{loop}: loop boundaries need deposited helix/topology evidence "
                "(or an explicitly synthetic test audit), not an unsupported assignment"
            )
    if not document["residues"]:
        raise ArtefactValidationError(f"{context}: reference pocket is empty")
    for index, residue in enumerate(document["residues"]):
        where = f"{context}.residues[{index}]"
        _require(residue, (
            "reference_label_seq", "reference_uniprot", "residue_name", "membership",
            "kac_5A", "minimum_distance_angstrom",
        ), where)
        _require(residue["membership"], ("kac_5A", "ZA", "BC"), f"{where}.membership")
        if residue["kac_5A"]:
            if not isinstance(residue["minimum_distance_angstrom"], (int, float)):
                raise ArtefactValidationError(f"{where}: contact residue lacks measured distance")
            if not math.isfinite(residue["minimum_distance_angstrom"]) or not (
                0.0 <= residue["minimum_distance_angstrom"] <= 5.0
            ):
                raise ArtefactValidationError(f"{where}: contact distance is outside 5.0 A")
        elif (
            residue["minimum_distance_angstrom"] is not None
            and isinstance(residue["minimum_distance_angstrom"], (int, float))
            and math.isfinite(residue["minimum_distance_angstrom"])
            and residue["minimum_distance_angstrom"] <= 5.0
        ):
            raise ArtefactValidationError(f"{where}: <=5 A residue must carry kac_5A membership")
        if not any(residue["membership"].values()):
            raise ArtefactValidationError(f"{where}: residue has no pocket/loop membership")


def validate_pocket_projection(document: Mapping[str, Any]) -> None:
    context = "pocket_projection"
    _version(document, POCKET_PROJECTION_SCHEMA_VERSION, context)
    _require(document, (
        "rule_version", "family_alignment_sha256", "reference_manifest_sha256",
        "reference_target_domain_id", "reference_pocket_size", "projections",
    ), context)
    if document["rule_version"] != PROJECTION_RULE_VERSION:
        raise ArtefactValidationError(f"{context}: unsupported projection rule")
    _sha(document["family_alignment_sha256"], "family_alignment_sha256", context)
    _sha(document["reference_manifest_sha256"], "reference_manifest_sha256", context)
    rows = document["projections"]
    ids = [row.get("target_domain_id") for row in rows if isinstance(row, Mapping)]
    if ids != sorted(ids) or len(ids) != len(set(ids)):
        raise ArtefactValidationError(f"{context}: projections must have unique target-domain order")
    for index, row in enumerate(rows):
        where = f"{context}.projections[{index}]"
        _require(row, (
            "target_domain_id", "accession", "start", "end", "domain_sequence",
            "mapping_coverage", "mapped_count", "mappings",
        ), where)
        mappings = row["mappings"]
        if len(mappings) != document["reference_pocket_size"] or row["mapped_count"] != sum(
            item.get("target_residue_name") is not None for item in mappings
        ):
            raise ArtefactValidationError(f"{where}: incomplete projection or mapped_count mismatch")
        expected_coverage = row["mapped_count"] / len(mappings) if mappings else 0.0
        if row["mapping_coverage"] != expected_coverage:
            raise ArtefactValidationError(f"{where}: mapping_coverage mismatch")
        columns = [item.get("reference_column") for item in mappings]
        if columns != sorted(columns) or len(columns) != len(set(columns)):
            raise ArtefactValidationError(f"{where}: reference columns are not unique and ordered")
        for item in mappings:
            _require(item, (
                "reference_column", "reference_label_seq", "reference_uniprot",
                "reference_residue_name", "membership", "target_residue_name",
                "target_uniprot", "target_domain_position", "mapping_method", "status",
                "reason",
            ), f"{where}.mappings")
            if item["target_residue_name"] is not None:
                if item["mapping_method"] not in ("msa", "structure_fallback"):
                    raise ArtefactValidationError(f"{where}: mapped residue lacks a mapping method")
                if item["target_domain_position"] is None or item["target_uniprot"] is None:
                    raise ArtefactValidationError(f"{where}: mapped residue lacks target numbering")
            elif item["mapping_method"] not in ("msa_gap", "unresolved"):
                raise ArtefactValidationError(f"{where}: unresolved residue has an invalid method")
            if item["status"] == "gap" and item["target_residue_name"] is not None:
                raise ArtefactValidationError(f"{where}: gap cannot carry target residue identity")


def validate_transfer_record(document: Mapping[str, Any]) -> None:
    context = "transfer_record"
    _version(document, TRANSFER_RECORD_SCHEMA_VERSION, context)
    _require(document, (
        "record_hash", "transfer_rule_version", "sequence_rule_version", "structure_rule_version",
        "whole_domain_rule_version", "family_alignment_rule_version", "pocket_projection",
        "source_target", "claimed_target", "sequence", "structure", "transfer_similarity",
        "transfer_distance", "whole_domain_context", "differences", "difference_count",
        "coordinate_provenance", "calibration_id", "confidence_value", "confidence_reason",
        "confidence_scale",
    ), context)
    _sha(document["record_hash"], "record_hash", context)
    if document["record_hash"] != content_hash(document):
        raise ArtefactValidationError(f"{context}: record_hash does not match immutable content")
    for field, expected in (
        ("transfer_rule_version", TRANSFER_RULE_VERSION),
        ("sequence_rule_version", SEQUENCE_RULE_VERSION),
        ("structure_rule_version", STRUCTURE_RULE_VERSION),
        ("whole_domain_rule_version", WHOLE_DOMAIN_RULE_VERSION),
        ("family_alignment_rule_version", FAMILY_ALIGNMENT_RULE_VERSION),
    ):
        if document[field] != expected:
            raise ArtefactValidationError(f"{context}: invalid {field}")
    projection = document["pocket_projection"]
    _require(projection, (
        "rule_version", "family_alignment_sha256", "reference_manifest_sha256",
        "reference_target_domain_id", "source_projection_sha256", "claimed_projection_sha256",
    ), f"{context}.pocket_projection")
    if projection["rule_version"] != PROJECTION_RULE_VERSION:
        raise ArtefactValidationError(f"{context}.pocket_projection: invalid rule_version")
    for field in (
        "family_alignment_sha256", "reference_manifest_sha256",
        "source_projection_sha256", "claimed_projection_sha256",
    ):
        _sha(projection[field], field, f"{context}.pocket_projection")
    _nonempty(
        projection["reference_target_domain_id"], "reference_target_domain_id",
        f"{context}.pocket_projection",
    )
    for target_field in ("source_target", "claimed_target"):
        _require(document[target_field], (
            "target_domain_id", "accession", "start", "end", "domain_sequence",
        ), f"{context}.{target_field}")
    _require(document["sequence"], (
        "identity_I_seq", "coverage_c_seq", "component_S_seq", "reference_count_R",
        "comparable_count_C", "match_count",
    ), f"{context}.sequence")
    _require(document["structure"], (
        "status", "structure_unavailable_reason", "rmsd_backbone_angstrom",
        "rmsd_sidechain_angstrom", "coordinate_coverage_bb", "coordinate_coverage_sc",
        "component_S_bb", "component_S_sc", "component_S_struct", "common_backbone_pairs",
        "common_sidechain_pairs", "expected_source_sidechain_atoms",
        "expected_target_sidechain_atoms",
    ), f"{context}.structure")
    if document["structure"]["status"] != "ok":
        raise ArtefactValidationError(f"{context}: only complete combined records are transferable")
    for field in ("transfer_similarity", "transfer_distance"):
        value = document[field]
        if not isinstance(value, (int, float)) or not math.isfinite(value) or not 0.0 <= value <= 1.0:
            raise ArtefactValidationError(f"{context}: {field} must be finite in [0,1]")
    if abs(document["transfer_distance"] - (1.0 - document["transfer_similarity"])) > 1e-15:
        raise ArtefactValidationError(f"{context}: transfer_distance is not its exact complement")
    for field in ("source", "target"):
        _require(document["coordinate_provenance"].get(field, {}), (
            "coordinate_sha256", "model_type", "provider", "source_url", "licence",
        ), f"{context}.coordinate_provenance.{field}")
    if document["difference_count"] != len(document["differences"]):
        raise ArtefactValidationError(f"{context}: difference_count mismatch")
    scale = document["confidence_scale"]
    if document["calibration_id"] is None:
        if document["confidence_value"] is not None or scale is not None:
            raise ArtefactValidationError(
                f"{context}: uncalibrated confidence and confidence_scale must be null"
            )
        if document["confidence_reason"] != UNCALIBRATED_REASON:
            raise ArtefactValidationError(f"{context}: uncalibrated reason is missing")
    else:
        _nonempty(document["calibration_id"], "calibration_id", context)
        _require(scale, (
            "calibration_id", "confidence_value", "similarity", "anchor_pair_id",
            "anchor_similarity", "anchor_agreement", "anchor_numerator", "anchor_denominator",
            "formula_version", "formula", "library_id", "source_target_domain_id",
            "claimed_target_domain_id",
        ), f"{context}.confidence_scale")
        if scale["calibration_id"] != document["calibration_id"]:
            raise ArtefactValidationError(f"{context}: calibration id/scale linkage mismatch")
        if scale["formula_version"] != CALIBRATION_RULE_VERSION or scale["formula"] != (
            "A0 if S>=S0 else A0*S/S0"
        ):
            raise ArtefactValidationError(f"{context}: unsupported calibrated-confidence rule")
        if document["confidence_reason"] != f"paired-screen one-anchor scale:{document['calibration_id']}":
            raise ArtefactValidationError(f"{context}: calibrated confidence reason is incoherent")
        # Library/domain ids identify the observed calibration anchor. They
        # deliberately need not equal the transfer being scaled: decision 9
        # uses that observed high-similarity anchor for other domain pairs.
        for field in ("similarity", "anchor_similarity", "anchor_agreement", "confidence_value"):
            value = scale[field]
            if not isinstance(value, (int, float)) or not math.isfinite(value) or not 0.0 <= value <= 1.0:
                raise ArtefactValidationError(f"{context}.confidence_scale: invalid {field}")
        if scale["anchor_similarity"] == 0.0:
            raise ArtefactValidationError(f"{context}.confidence_scale: zero anchor similarity")
        if scale["similarity"] != document["transfer_similarity"] or scale["confidence_value"] != (
            document["confidence_value"]
        ):
            raise ArtefactValidationError(f"{context}: confidence-scale value/linkage mismatch")
        numerator = scale["anchor_numerator"]
        denominator = scale["anchor_denominator"]
        if (
            not isinstance(numerator, int) or isinstance(numerator, bool)
            or not isinstance(denominator, int) or isinstance(denominator, bool)
            or denominator <= 0 or not 0 <= numerator <= denominator
            or scale["anchor_agreement"] != numerator / denominator
        ):
            raise ArtefactValidationError(f"{context}.confidence_scale: invalid anchor counts")
        expected = (
            scale["anchor_agreement"] if scale["similarity"] >= scale["anchor_similarity"]
            else scale["anchor_agreement"] * scale["similarity"] / scale["anchor_similarity"]
        )
        if scale["confidence_value"] != expected:
            raise ArtefactValidationError(f"{context}: confidence_value violates the calibrated scale")
        for field in (
            "anchor_pair_id", "library_id", "source_target_domain_id", "claimed_target_domain_id",
        ):
            _nonempty(scale[field], field, f"{context}.confidence_scale")


def validate_calibration_status(document: Mapping[str, Any]) -> None:
    context = "calibration_status"
    _version(document, CALIBRATION_STATUS_SCHEMA_VERSION, context)
    _require(document, (
        "status", "rule_version", "reason", "organisms", "calibration_id", "anchor",
    ), context)
    if document["rule_version"] != CALIBRATION_RULE_VERSION:
        raise ArtefactValidationError(f"{context}: unsupported calibration rule")
    if document["status"] == "awaiting_paired_screen":
        if document["calibration_id"] is not None or document["anchor"] is not None:
            raise ArtefactValidationError(f"{context}: awaiting status cannot contain an anchor")
        forbidden = sorted(set(document) & {
            "observed_count", "paired_definitive_count", "agreement", "observations",
            "both_active", "both_inactive",
        })
        if forbidden:
            raise ArtefactValidationError(
                f"{context}: no observation counts/data may be shipped while awaiting: {forbidden}"
            )
    elif document["status"] == "calibrated":
        _nonempty(document["calibration_id"], "calibration_id", context)
        _require(document["anchor"], (
            "pair_id", "similarity", "agreement", "anchor_numerator", "anchor_denominator",
            "both_active", "both_inactive", "one_active_one_inactive", "library_id",
            "source_target_domain_id", "claimed_target_domain_id", "formula_version",
        ), f"{context}.anchor")
    else:
        raise ArtefactValidationError(f"{context}: unknown status {document['status']!r}")


def awaiting_calibration_status() -> dict[str, Any]:
    """The honest repository state; it deliberately contains no observations."""
    return {
        "schema_version": CALIBRATION_STATUS_SCHEMA_VERSION,
        "status": "awaiting_paired_screen",
        "rule_version": CALIBRATION_RULE_VERSION,
        "reason": "no paired Candida albicans/Candida auris library observations in committed data",
        "organisms": ["Candida albicans", "Candida auris"],
        "calibration_id": None,
        "anchor": None,
    }


def write_json(path: str | Path, document: Mapping[str, Any], validator: Validator) -> bytes:
    validator(document)
    payload = canonical_json(document).encode("utf-8")
    _atomic_write(Path(path), payload.decode("utf-8"))
    return payload


def read_json(path: str | Path, validator: Validator) -> dict[str, Any]:
    try:
        with open(path, encoding="utf-8") as handle:
            document = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise ArtefactValidationError(f"{path}: cannot load valid JSON: {exc}") from exc
    validator(document)
    return document


def write_jsonl(
    path: str | Path,
    records: Iterable[Mapping[str, Any]],
    validator: Validator,
    *,
    sort_key: Callable[[Mapping[str, Any]], object] | None = None,
) -> bytes:
    rows = list(records)
    for index, row in enumerate(rows):
        try:
            validator(row)
        except ArtefactValidationError as exc:
            raise ArtefactValidationError(f"record {index}: {exc}") from exc
    if sort_key is not None:
        rows.sort(key=sort_key)
    payload = "".join(canonical_json(row) for row in rows).encode("utf-8")
    _atomic_write(Path(path), payload.decode("utf-8"))
    return payload


def read_jsonl(path: str | Path, validator: Validator) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    try:
        with open(path, encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, start=1):
                if not line.strip():
                    continue
                try:
                    row = json.loads(line)
                except json.JSONDecodeError as exc:
                    raise ArtefactValidationError(f"{path}:{line_number}: malformed JSON") from exc
                try:
                    validator(row)
                except ArtefactValidationError as exc:
                    raise ArtefactValidationError(f"{path}:{line_number}: {exc}") from exc
                rows.append(row)
    except OSError as exc:
        raise ArtefactValidationError(f"{path}: cannot read: {exc}") from exc
    return rows
