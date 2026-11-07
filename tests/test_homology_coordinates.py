from __future__ import annotations

import json
from dataclasses import replace

import pytest

from bromodomain_triage.homology.alignment import needleman_wunsch
from bromodomain_triage.homology.coordinates import (
    fetch_alphafold_mmcif,
    fetch_rcsb_mmcif,
    ingest_local_prediction_bundle,
    model_from_mmcif,
    select_experimental_model,
)
from bromodomain_triage.homology.errors import CoordinateValidationError, ExternalEgressDenied
from bromodomain_triage.targets.seed import TargetSeed
from tests.structures_helpers import FIXTURE_DOMAIN, read_fixture


def provenance(text, model_type="experimental"):
    import hashlib
    return {
        "coordinate_sha256": hashlib.sha256(text.encode()).hexdigest(),
        "provider": "RCSB" if model_type == "experimental" else "synthetic-predictor",
        "model_type": model_type,
        "source_url": "synthetic://model",
        "licence": "synthetic test only",
    }


def with_resolution(text, value):
    return text.replace(
        "loop_\n_entity.id", f"_refine.ls_d_res_high {value}\nloop_\n_entity.id", 1
    )


def complete_public_model_fixture():
    """Synthetic transport payload with an explicit complete UniProt map."""
    text = read_fixture("mini_9ZZZ.cif")
    text = text.replace("ATOM   1  C CA  . GLY", "ATOM   1  C CA  . ALA", 1)
    original_segment = "1 1 9ZZZ A    2 ? 8   ? P12346 101 ? 107 ? 101 107"
    complete_segment = "1 1 9ZZZ A    1 ? 8   ? P12346 100 ? 107 ? 100 107"
    assert original_segment in text
    return text.replace(original_segment, complete_segment, 1)


def test_default_deny_precedes_any_transport(tmp_path):
    calls = []
    def spy(url):
        calls.append(url)
        raise AssertionError("transport must never be reached")
    with pytest.raises(ExternalEgressDenied, match="before transport"):
        fetch_rcsb_mmcif("4QSP", transport=spy, work_dir=tmp_path)
    with pytest.raises(ExternalEgressDenied, match="before transport"):
        fetch_alphafold_mmcif(FIXTURE_DOMAIN, transport=spy, work_dir=tmp_path)
    assert calls == []
    assert list(tmp_path.rglob("*")) == []


def test_external_prediction_accepts_only_exact_public_curated_target(tmp_path):
    calls = []
    def spy(url):
        calls.append(url)
        return complete_public_model_fixture().encode()
    synthetic_seed = TargetSeed(1, "synthetic", "synthetic", (FIXTURE_DOMAIN,))
    other = replace(FIXTURE_DOMAIN, accession="Q99999")
    with pytest.raises(ExternalEgressDenied, match="public curated target"):
        fetch_alphafold_mmcif(
            other, allow_external_egress=True, transport=spy, work_dir=tmp_path, seed=synthetic_seed,
        )
    assert calls == []
    text, prov = fetch_alphafold_mmcif(
        FIXTURE_DOMAIN, allow_external_egress=True, transport=spy,
        work_dir=tmp_path, seed=synthetic_seed,
    )
    assert calls == ["https://alphafold.ebi.ac.uk/files/AF-P12346-F1-model_v4.cif"]
    assert prov["model_type"] == "predicted"
    assert prov["provider"] == "alphafold2"
    assert prov["operation"] == "public_model_retrieval"
    assert prov["retrieval_not_local_inference"] is True
    model = model_from_mmcif(
        text, target=FIXTURE_DOMAIN, chain_label="A", provenance=prov,
        require_complete_domain=True,
    )
    assert len(model.residues) == 8
    assert model.pocket_plddt["minimum"] == 20.0
    assert model.pocket_plddt["mean"] == 20.0
    # Explicit egress is not needed for an offline cache read, and no second
    # transport occurs.
    _, cached = fetch_alphafold_mmcif(
        FIXTURE_DOMAIN, transport=spy, work_dir=tmp_path, seed=synthetic_seed,
    )
    assert cached["operation"] == "cache"
    assert len(calls) == 1


def test_experimental_model_sequence_mapping_resolution_and_missing_coordinates():
    text = with_resolution(complete_public_model_fixture(), 1.75)
    model = model_from_mmcif(
        text, target=FIXTURE_DOMAIN, chain_label="A", provenance=provenance(text), pdb_id="9ZZZ",
    )
    assert model.resolution_angstrom == 1.75
    assert set(model.residues) == set(range(1, 9))
    assert model.residues[1].uniprot_position == 100
    assert model.residues[6].atom("CA").b_factor == 20.0
    partial_text = "\n".join(
        line for line in text.splitlines()
        if not line.startswith("ATOM   2  C CA")
    ) + "\n"
    partial = model_from_mmcif(
        partial_text, target=FIXTURE_DOMAIN, chain_label="A",
        provenance=provenance(partial_text), pdb_id="9ZZZ",
    )
    assert 2 not in partial.residues
    assert len(partial.residues) == 7


def test_model_sequence_contradiction_and_malformed_prediction_halt():
    text = complete_public_model_fixture().replace("ATOM   2  C CA  . ALA", "ATOM   2  C CA  . GLY", 1)
    with pytest.raises(CoordinateValidationError, match="contradicts curated"):
        model_from_mmcif(
            text, target=FIXTURE_DOMAIN, chain_label="A", provenance=provenance(text), pdb_id="9ZZZ",
        )
    predicted = complete_public_model_fixture()
    partial = "\n".join(line for line in predicted.splitlines() if not line.startswith("ATOM   2 ")) + "\n"
    with pytest.raises(CoordinateValidationError, match="lacks 1 curated"):
        model_from_mmcif(
            partial, target=FIXTURE_DOMAIN, chain_label="A",
            provenance=provenance(partial, "predicted"), require_complete_domain=True,
        )


def test_deterministic_experimental_ranking_coverage_resolution_then_ids():
    required = set(range(1, 9))
    full_low_res = with_resolution(complete_public_model_fixture(), 2.0)
    full_high_res = with_resolution(complete_public_model_fixture(), 1.5)
    partial_high_res = "\n".join(
        line for line in full_high_res.splitlines() if not line.startswith("ATOM   2 ")
    ) + "\n"
    bodies = {
        "9AAA": (full_low_res, provenance(full_low_res)),
        "9BBB": (full_high_res, provenance(full_high_res)),
        "9CCC": (partial_high_res, provenance(partial_high_res)),
    }
    candidates = [
        {"target_domain_id": FIXTURE_DOMAIN.target_domain_id, "pdb_id": pdb, "domain_chain_label": "A"}
        for pdb in bodies
    ]
    model, audit = select_experimental_model(
        FIXTURE_DOMAIN, candidates, required_domain_positions=required,
        mmcif_loader=lambda pdb: bodies[pdb],
    )
    assert model.resolution_angstrom == 1.5
    assert audit["selected"] == "9BBB/A"
    assert audit["pocket_CA_coverage"] == 1.0
    # Same coverage and resolution: identifiers decide, never transfer score.
    bodies["9AAA"] = bodies["9BBB"]
    model, audit = select_experimental_model(
        FIXTURE_DOMAIN, candidates[:2], required_domain_positions=required,
        mmcif_loader=lambda pdb: bodies[pdb],
    )
    assert audit["selected"] == "9AAA/A"
    # Usable pocket coverage outranks a much better resolution.
    model, audit = select_experimental_model(
        FIXTURE_DOMAIN, candidates[1:], required_domain_positions=required,
        mmcif_loader=lambda pdb: bodies[pdb],
    )
    assert audit["selected"] == "9BBB/A"


@pytest.mark.parametrize("provider", ["boltz", "chai1"])
def test_local_boltz_chai_bundle_validation_and_inference_label(tmp_path, provider):
    text = complete_public_model_fixture()
    import hashlib
    directory = tmp_path / "bundle"
    directory.mkdir()
    (directory / "model.cif").write_text(text, encoding="utf-8")
    manifest = {
        "provider": provider, "model_version": "test-model-version",
        "target_domain_id": FIXTURE_DOMAIN.target_domain_id, "accession": FIXTURE_DOMAIN.accession,
        "start": FIXTURE_DOMAIN.start, "end": FIXTURE_DOMAIN.end,
        "domain_sequence": FIXTURE_DOMAIN.domain_sequence, "chain_label": "A",
        "numbering": "struct_ref_seq", "coordinate_file": "model.cif",
        "coordinate_sha256": hashlib.sha256(text.encode()).hexdigest(),
        "source_licence": "synthetic test only", "coordinate_format": "mmcif",
        "generation": {
            "mode": "local_inference", "command": "synthetic unit-test command",
            "generated_at": "2026-01-01T00:00:00Z", "model_source": "synthetic fixture",
        },
    }
    (directory / "prediction_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    synthetic_seed = TargetSeed(1, "synthetic", "synthetic", (FIXTURE_DOMAIN,))
    model = ingest_local_prediction_bundle(directory, FIXTURE_DOMAIN, seed=synthetic_seed)
    assert model.provenance["operation"] == "local_inference"
    assert model.provenance["retrieval_not_local_inference"] is False
    assert model.pocket_plddt["count"] == 8
    manifest["coordinate_sha256"] = "0" * 64
    (directory / "prediction_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(CoordinateValidationError, match="content hash mismatch"):
        ingest_local_prediction_bundle(directory, FIXTURE_DOMAIN, seed=synthetic_seed)
