from __future__ import annotations

import copy
import json

import pytest

from bromodomain_triage.homology.artefacts import (
    awaiting_calibration_status,
    content_hash,
    read_json,
    read_jsonl,
    validate_calibration_status,
    validate_family_alignment,
    validate_pocket_projection,
    validate_reference_manifest,
    validate_transfer_record,
    write_json,
    write_jsonl,
)
from bromodomain_triage.homology.errors import ArtefactValidationError
from tests.homology_helpers import (
    family_document,
    manifest_document,
    projection_document,
    transfer_document,
)


def test_versioned_stores_validate_and_rewrite_byte_identically(tmp_path):
    cases = [
        ("family.json", family_document(), validate_family_alignment),
        ("reference.json", manifest_document(), validate_reference_manifest),
        ("pockets.json", projection_document(), validate_pocket_projection),
        ("calibration.json", awaiting_calibration_status(), validate_calibration_status),
    ]
    for name, document, validator in cases:
        path = tmp_path / name
        first = write_json(path, document, validator)
        second = write_json(path, copy.deepcopy(document), validator)
        assert first == second
        assert read_json(path, validator) == json.loads(first)
    transfer_path = tmp_path / "transfers.jsonl"
    record = transfer_document()
    first = write_jsonl(transfer_path, [record], validate_transfer_record)
    assert first == write_jsonl(transfer_path, [copy.deepcopy(record)], validate_transfer_record)
    assert read_jsonl(transfer_path, validate_transfer_record) == [record]
    assert not list(tmp_path.glob(".*.tmp"))


@pytest.mark.parametrize("mutate, message", [
    (lambda d: d.pop("input_sequence_sha256"), "input_sequence_sha256"),
    (lambda d: d["sequences"][0].update(aligned_sequence="A-"), "contradicts curated"),
    (lambda d: d.update(package_versions={"biopython": "1.85"}), "pyfamsa"),
])
def test_family_validation_fails_closed(mutate, message):
    document = family_document()
    mutate(document)
    with pytest.raises(ArtefactValidationError, match=message):
        validate_family_alignment(document)


def test_manifest_requires_loop_evidence_and_fresh_contact_distances():
    document = manifest_document()
    document["loop_boundaries"]["ZA"]["evidence"] = ""
    with pytest.raises(ArtefactValidationError, match="evidence"):
        validate_reference_manifest(document)
    document = manifest_document()
    document["residues"][0]["minimum_distance_angstrom"] = 5.01
    with pytest.raises(ArtefactValidationError, match="outside 5.0"):
        validate_reference_manifest(document)


def test_transfer_hash_and_unavailable_structures_cannot_be_faked():
    good = transfer_document()
    assert good["record_hash"] == content_hash(good)
    bad = copy.deepcopy(good)
    bad["transfer_similarity"] = 0.25
    with pytest.raises(ArtefactValidationError, match="record_hash"):
        validate_transfer_record(bad)
    unavailable = transfer_document()
    unavailable["structure"]["status"] = "structure_unavailable"
    unavailable["transfer_similarity"] = unavailable["sequence"]["component_S_seq"]
    unavailable["transfer_distance"] = 0.0
    unavailable["record_hash"] = content_hash(unavailable)
    with pytest.raises(ArtefactValidationError, match="complete combined"):
        validate_transfer_record(unavailable)


@pytest.mark.parametrize("mutate, message", [
    (lambda d: d.pop("family_alignment_rule_version"), "family_alignment_rule_version"),
    (lambda d: d.pop("pocket_projection"), "pocket_projection"),
    (lambda d: d.pop("confidence_scale"), "confidence_scale"),
    (lambda d: d.update(family_alignment_rule_version="invented-rule"), "invalid family_alignment_rule_version"),
    (lambda d: d["pocket_projection"].update(rule_version="invented-rule"), "invalid rule_version"),
    (lambda d: d["pocket_projection"].update(family_alignment_sha256="bad"), "family_alignment_sha256"),
    (lambda d: d.update(confidence_scale={}), "uncalibrated confidence and confidence_scale"),
])
def test_transfer_provenance_validation_survives_recomputed_hash_tampering(mutate, message):
    document = transfer_document()
    mutate(document)
    document["record_hash"] = content_hash(document)
    with pytest.raises(ArtefactValidationError, match=message):
        validate_transfer_record(document)


def test_transfer_store_orders_by_immutable_identity(tmp_path):
    first = transfer_document()
    second = copy.deepcopy(first)
    second["claimed_target"]["target_domain_id"] = "Q12345:5-6"
    second["record_hash"] = content_hash(second)
    expected_order = sorted([first, second], key=lambda row: row["record_hash"])
    path = tmp_path / "ordered.jsonl"
    write_jsonl(path, [second, first], validate_transfer_record, sort_key=lambda row: row["record_hash"])
    assert read_jsonl(path, validate_transfer_record) == expected_order


def test_awaiting_calibration_rejects_synthetic_observations():
    document = awaiting_calibration_status()
    document["observed_count"] = 1
    with pytest.raises(ArtefactValidationError, match="no observation counts"):
        validate_calibration_status(document)
