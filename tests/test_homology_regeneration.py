from __future__ import annotations

import copy
import shutil
from pathlib import Path

import pytest

from bromodomain_triage.homology.artefacts import (
    content_hash,
    read_json,
    read_jsonl,
    validate_family_alignment,
    validate_pocket_projection,
    validate_reference_manifest,
    validate_transfer_record,
    write_json,
    write_jsonl,
)
from bromodomain_triage.homology.errors import ArtefactValidationError
from bromodomain_triage.homology.regeneration import (
    CORE_FILENAMES,
    TRANSFER_FILENAME,
    regenerate_artefacts,
    verify_committed_artefacts,
)

EXPECTED_HASHES = {
    "family_alignment.fasta": "68e3ed4509b9120f9b864a1cc7a13d8aa7078195bad879a1cd048be058e22898",
    "family_alignment.json": "44bd46ebade3840475094b573f275484c8faa5703eaa5fb37998ec9b30aa816a",
    "reference_manifest.json": "c81fc8d0b7d67d964f91e9686069f4ce7401583005919932747717e2b8af1d4b",
    "pocket_projections.json": "723b6f9fd64b3cde67a8b62c260e9e6eec3cd2a531d4c479eef9900a3e3992eb",
    "whole_domain_identity_report.json": "b654def0bab4cf79cc8f5d31aea46287dde524b9b88de8389485b0ce3a240055",
    "calibration_status.json": "1c1480439158c77b3f02264be7c89e62d4a80cd962b5f98402f9d6489d1226e2",
    "transfer_records.jsonl": "dde86209822ef3004fffe299291a659bcb8dedef0ae9de6aca08f51eeed1286c",
}
SOURCE = "data/homology"


def _copy_committed(tmp_path):
    destination = tmp_path / "homology"
    shutil.copytree(SOURCE, destination)
    return destination


def test_committed_artefacts_rebuild_from_curated_inputs_with_exact_embedded_hashes():
    assert verify_committed_artefacts(SOURCE) == EXPECTED_HASHES


def test_production_composition_rewrites_every_committed_artefact_byte_exactly(tmp_path):
    manifest = read_json(f"{SOURCE}/reference_manifest.json", validate_reference_manifest)
    records = read_jsonl(f"{SOURCE}/{TRANSFER_FILENAME}", validate_transfer_record)
    output = tmp_path / "regenerated"
    assert regenerate_artefacts(manifest, output, transfer_records=records) == EXPECTED_HASHES
    for name in CORE_FILENAMES + (TRANSFER_FILENAME,):
        assert (output / name).read_bytes() == Path(SOURCE, name).read_bytes()


def test_tampered_family_input_cannot_pass_as_regenerated(tmp_path):
    directory = _copy_committed(tmp_path)
    path = directory / "family_alignment.json"
    family = read_json(path, validate_family_alignment)
    family["sequences"][0]["organism"] = "tampered but schema-valid"
    write_json(path, family, validate_family_alignment)
    with pytest.raises(ArtefactValidationError, match="committed alignment/reference inputs differ"):
        verify_committed_artefacts(directory)


def test_tampered_projection_mapping_cannot_pass_byte_regeneration(tmp_path):
    directory = _copy_committed(tmp_path)
    path = directory / "pocket_projections.json"
    projection = read_json(path, validate_pocket_projection)
    projection["unexpected_stale_content"] = True
    write_json(path, projection, validate_pocket_projection)
    with pytest.raises(ArtefactValidationError, match="reproduction mismatch: pocket_projections.json"):
        verify_committed_artefacts(directory)


def test_tampered_projection_embedded_hash_is_rejected_before_self_consistency(tmp_path):
    directory = _copy_committed(tmp_path)
    path = directory / "pocket_projections.json"
    projection = read_json(path, validate_pocket_projection)
    projection["family_alignment_sha256"] = "0" * 64
    write_json(path, projection, validate_pocket_projection)
    with pytest.raises(ArtefactValidationError, match="stale/tampered family_alignment_sha256"):
        verify_committed_artefacts(directory)


def test_recomputed_transfer_hash_cannot_hide_stale_projection_linkage(tmp_path):
    directory = _copy_committed(tmp_path)
    path = directory / TRANSFER_FILENAME
    records = read_jsonl(path, validate_transfer_record)
    tampered = copy.deepcopy(records[0])
    tampered["pocket_projection"]["family_alignment_sha256"] = "0" * 64
    tampered["record_hash"] = content_hash(tampered)
    write_jsonl(path, [tampered], validate_transfer_record)
    with pytest.raises(ArtefactValidationError, match="stale/tampered projection family_alignment_sha256"):
        verify_committed_artefacts(directory)
