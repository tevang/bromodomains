from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from bromodomain_triage.homology.artefacts import (
    UNCALIBRATED_REASON,
    content_hash,
    read_json,
    read_jsonl,
    validate_calibration_status,
    validate_pocket_projection,
    validate_reference_manifest,
    validate_transfer_record,
)
from bromodomain_triage.homology.coordinates import fetch_rcsb_mmcif, model_from_mmcif
from bromodomain_triage.homology.ledger import write_homology_inferences
from bromodomain_triage.homology.models import CoordinateModel, CoordinateResidue
from bromodomain_triage.homology.regeneration import CORE_FILENAMES, regenerate_artefacts
from bromodomain_triage.homology.structure import BACKBONE_ATOMS, STANDARD_SIDECHAIN_ATOMS
from bromodomain_triage.homology.transfer import (
    build_transfer_record,
    residue_differences,
    sequence_components,
    write_transfer_records,
)
from bromodomain_triage.structures.mmcif import AtomRecord
from bromodomain_triage.targets.seed import load_seed
from tests.test_homology_structure import _atom_offset, _base

SOURCE_ID = "Q6PL18:980-1094"
TARGET_ID = "Q92793:1084-1194"
REAL_RECORD_HASH = "a7b274c5c837114b47fb332a0c56c50bc7358c5fca2edd5c976b4559a3ec89e9"
CACHE = Path(".work/homology/coordinates")


def _production_projection():
    return read_json("data/homology/pocket_projections.json", validate_pocket_projection)


def _real_models():
    targets = {target.target_domain_id: target for target in load_seed().records}
    models = {}
    for pdb_id, target_id in (("4QSP", SOURCE_ID), ("3P1C", TARGET_ID)):
        text, provenance = fetch_rcsb_mmcif(
            pdb_id, allow_external_egress=False, work_dir=".work/homology",
        )
        models[pdb_id] = model_from_mmcif(
            text,
            target=targets[target_id],
            chain_label="A",
            provenance=provenance,
            pdb_id=pdb_id,
        )
    return models


def _projection_row(document, target_id):
    return next(row for row in document["projections"] if row["target_domain_id"] == target_id)


def test_real_transfer_record_offline_reload_reproduces_scores_and_differences():
    projection = _production_projection()
    records = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)
    assert len(records) == 1
    record = records[0]
    assert record["record_hash"] == REAL_RECORD_HASH == content_hash(record)
    assert record["source_target"]["target_domain_id"] == SOURCE_ID
    assert record["claimed_target"]["target_domain_id"] == TARGET_ID
    assert record["coordinate_provenance"]["source"]["coordinate_sha256"] == (
        "2f4ee0a95d5baa4f37801d1c9e9fcd00ab62859b73031007f855180c3f2db0cc"
    )
    assert record["coordinate_provenance"]["target"]["coordinate_sha256"] == (
        "bd5bdbe651405186bcd06f6e5b456abbc35b07407387df4b567845308baa5061"
    )
    source = _projection_row(projection, SOURCE_ID)
    target = _projection_row(projection, TARGET_ID)
    assert sequence_components(source, target) == record["sequence"]
    assert residue_differences(source, target) == record["differences"]
    assert record["difference_count"] == len(record["differences"]) == 20
    structure = record["structure"]
    expected_bb = structure["coordinate_coverage_bb"] * math.exp(
        -((structure["rmsd_backbone_angstrom"] / 2.0) ** 2)
    )
    expected_sc = structure["coordinate_coverage_sc"] * math.exp(
        -((structure["rmsd_sidechain_angstrom"] / 3.0) ** 2)
    )
    expected_struct = record["sequence"]["coverage_c_seq"] * (expected_bb + expected_sc) / 2
    assert structure["component_S_bb"] == expected_bb
    assert structure["component_S_sc"] == expected_sc
    assert structure["component_S_struct"] == expected_struct
    assert record["transfer_similarity"] == (
        0.5 * record["sequence"]["component_S_seq"] + 0.5 * expected_struct
    )
    assert record["transfer_distance"] == 1.0 - record["transfer_similarity"]
    assert record["calibration_id"] is None
    assert record["confidence_value"] is None
    assert record["confidence_reason"] == UNCALIBRATED_REASON


@pytest.mark.skipif(
    not ((CACHE / "4QSP.cif").exists() and (CACHE / "3P1C.cif").exists()),
    reason="gitignored public coordinate cache is not present in a clean checkout",
)
def test_cached_public_models_offline_reproduce_entire_production_set_byte_exactly(tmp_path):
    structure_records = [
        json.loads(line)
        for line in Path("data/structures/structure_evidence.jsonl").read_text().splitlines()
        if line.strip()
    ]

    def cached_rcsb(pdb_id):
        return fetch_rcsb_mmcif(
            pdb_id, allow_external_egress=False, work_dir=".work/homology",
        )

    models = _real_models()
    recomputed = build_transfer_record(
        _production_projection(), source_model=models["4QSP"], target_model=models["3P1C"],
    )
    committed = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    assert recomputed == committed
    generated = regenerate_artefacts(
        output_directory=tmp_path,
        transfer_records=[recomputed],
        reference_records=structure_records,
        mmcif_loader=cached_rcsb,
    )
    assert read_json(tmp_path / "reference_manifest.json", validate_reference_manifest) == read_json(
        "data/homology/reference_manifest.json", validate_reference_manifest,
    )
    assert set(generated) == set(CORE_FILENAMES) | {"transfer_records.jsonl"}
    for name in generated:
        assert (tmp_path / name).read_bytes() == Path("data/homology", name).read_bytes()


def _synthetic_model_from_projection(target, projection):
    """Rigid named-atom geometry from real curated mappings; test-only data."""
    residues = {}
    atom_names = {}
    for mapping in projection["mappings"]:
        name = mapping["target_residue_name"]
        if name is None:
            continue
        position = mapping["target_domain_position"]
        base = _base(mapping["reference_column"])
        names = list(BACKBONE_ATOMS) + list(STANDARD_SIDECHAIN_ATOMS[name])
        atom_names[position] = names
        atoms = tuple(
            AtomRecord(atom_name, tuple(float(value) for value in base + _atom_offset(atom_name)))
            for atom_name in names
        )
        residues[position] = CoordinateResidue(
            domain_position=position,
            residue_name=name,
            atoms=atoms,
            label_seq=position,
            uniprot_position=mapping["target_uniprot"],
        )
    # A deterministic rigid transform proves the target path uses the same SVD.
    assert atom_names  # mutation guard: empty models cannot masquerade as valid.
    return CoordinateModel(
        target=target,
        residues={position: CoordinateResidue(
            domain_position=residue.domain_position,
            residue_name=residue.residue_name,
            atoms=tuple(
                AtomRecord(atom.atom_name, tuple(float(value) for value in np.asarray(atom.xyz) + 2.0))
                for atom in residue.atoms
            ),
            label_seq=residue.label_seq,
            uniprot_position=residue.uniprot_position,
        ) for position, residue in residues.items()},
        provenance={
            "coordinate_sha256": "c" * 64,
            "model_type": "experimental",
            "provider": "synthetic-offline-test",
            "source_url": "synthetic://no-network",
            "licence": "test fixture only",
        },
    )


def test_curated_projection_to_transfer_ledger_and_awaiting_calibration_e2e(
    ledger, make_row, monkeypatch, tmp_path,
):
    def no_network(*args, **kwargs):
        raise AssertionError(f"offline acceptance attempted network access: {args!r}")

    monkeypatch.setattr("urllib.request.urlopen", no_network)
    projection = _production_projection()
    source_row = _projection_row(projection, SOURCE_ID)
    target_row = _projection_row(projection, TARGET_ID)
    targets = {target.target_domain_id: target for target in load_seed().records}
    source_model = _synthetic_model_from_projection(targets[SOURCE_ID], source_row)
    target_model = _synthetic_model_from_projection(targets[TARGET_ID], target_row)
    record = build_transfer_record(
        projection, source_model=source_model, target_model=target_model,
        calibration_status=read_json("data/homology/calibration_status.json", validate_calibration_status),
    )
    assert record["source_target"]["target_domain_id"] == SOURCE_ID
    assert record["claimed_target"]["target_domain_id"] == TARGET_ID
    assert record["record_hash"] != REAL_RECORD_HASH  # synthetic geometry is not production evidence.
    assert record["confidence_value"] is None
    output = tmp_path / "synthetic-transfer.jsonl"
    assert write_transfer_records([record], output) == output.read_bytes()
    assert read_jsonl(output, validate_transfer_record) == [record]

    domain = targets[SOURCE_ID]
    (source_ledger_id,) = ledger.append(make_row(
        target_domain_id=SOURCE_ID,
        target_sequence=domain.domain_sequence,
        measured_on=SOURCE_ID,
        provenance_kind="doi",
        provenance_ref="10.0000/synthetic-offline-only",
    ))
    stored_source = ledger.query({"id": source_ledger_id})[0]
    report = write_homology_inferences(
        [{"source_row": stored_source, "transfer_record": record}],
        ledger,
        run_id="synthetic-offline-e2e",
    )
    assert len(report.written_ids) == 1
    inferred = ledger.query({"id": report.written_ids[0]})[0]
    assert inferred["evidence_type"] == "inferred_by_homology"
    assert inferred["measured_on"] == SOURCE_ID
    assert inferred["target_domain_id"] == TARGET_ID
    assert inferred["confidence_value"] is None
    assert float(inferred["transfer_distance"]) == record["transfer_distance"]
    assert ledger.query({"evidence_type": "direct_measurement"}) == [stored_source]
    replay = write_homology_inferences(
        [{"source_row": stored_source, "transfer_record": record}],
        ledger,
        run_id="synthetic-offline-e2e-replay",
    )
    assert replay.written_ids == []


@pytest.mark.online
def test_selected_public_reference_and_target_endpoints_build_real_transfer(tmp_path):
    targets = {target.target_domain_id: target for target in load_seed().records}
    models = {}
    for pdb_id, target_id in (("4QSP", SOURCE_ID), ("3P1C", TARGET_ID)):
        text, provenance = fetch_rcsb_mmcif(
            pdb_id,
            allow_external_egress=True,
            work_dir=tmp_path,
            refresh=True,
        )
        assert provenance["operation"] == "retrieved"
        models[pdb_id] = model_from_mmcif(
            text,
            target=targets[target_id],
            chain_label="A",
            provenance=provenance,
            pdb_id=pdb_id,
        )
    recomputed = build_transfer_record(
        _production_projection(), source_model=models["4QSP"], target_model=models["3P1C"],
    )
    committed = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    assert recomputed["sequence"] == committed["sequence"]
    assert recomputed["structure"] == committed["structure"]
    assert recomputed["differences"] == committed["differences"]
    assert recomputed["transfer_similarity"] == committed["transfer_similarity"]
    assert recomputed["transfer_distance"] == committed["transfer_distance"]
