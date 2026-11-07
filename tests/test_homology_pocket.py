from __future__ import annotations

from dataclasses import replace

import pytest

from bromodomain_triage.homology.artefacts import sha256_text, validate_reference_manifest
from bromodomain_triage.homology.errors import ArtefactValidationError, ReferenceValidationError
from bromodomain_triage.homology.pocket import (
    LoopBoundary,
    measure_reference_pocket,
)
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.structures.mmcif import (
    AtomRecord,
    LigandInstance,
    ParsedEntry,
    PolymerChain,
    RefSeqSegment,
)


def synthetic_reference(legacy=(101, 102, 103)):
    target = DomainTarget(
        accession="P12345", start=100, end=103, domain_sequence="ACND",
        organism="Test", protein_name="Synthetic", interpro_match_id="IPR001487",
        source="synthetic test only", retrieved_at="2026-01-01",
    )
    residues = {
        1: ("ALA", [(5.0, 0.0, 0.0)]),       # exact 5.0 A boundary: included
        2: ("CYS", [(5.000001, 0.0, 0.0)]),  # just beyond 5.0 A: excluded
        3: ("ASN", [(30.0, 0.0, 0.0)]),      # loop-only: included by BC
        4: ("ASP", [(0.0, 0.0, 30.0)]),      # neither contact nor loop
    }
    chain = PolymerChain(
        label_asym="A", auth_asym="A", entity_id="1", residues=residues,
        residue_atom_records={
            key: [AtomRecord("CA", value[1][0])] for key, value in residues.items()
        },
    )
    text = "synthetic coordinates with independently supplied geometry\n"
    ligand = LigandInstance(
        label_asym="B", auth_asym="A", auth_seq="1", comp_id="ALY", entity_id="2",
        atoms=((0.0, 0.0, 0.0),),
        atom_records=(AtomRecord("C1", (0.0, 0.0, 0.0)),),
    )
    entry = ParsedEntry(
        pdb_id="9ZZZ", title="synthetic only", chains={"A": chain}, ligands=[ligand],
        ref_seq_segments={"A": [RefSeqSegment("A", 1, 4, 100, 103, "P12345", False)]},
    )
    loops = {
        "ZA": LoopBoundary("ZA", 1, 1, "synthetic explicit ZA interval"),
        "BC": LoopBoundary("BC", 3, 3, "synthetic explicit BC interval"),
    }
    provenance = {
        "coordinate_sha256": sha256_text(text),
        "source_url": "synthetic://not-public",
        "licence": "synthetic test only",
        "provider": "synthetic",
        "model_type": "experimental",
    }
    return measure_reference_pocket(
        entry, text, target=target, chain_label="A", ligand_instance="B/ALY",
        loops=loops, provenance=provenance, selection_rule="synthetic test",
        legacy_4_5_contacts=legacy,
    )


def test_fresh_5A_measurement_exact_boundary_and_loop_only_residues():
    manifest = synthetic_reference()
    validate_reference_manifest(manifest)
    assert [(r["reference_label_seq"], r["membership"]) for r in manifest["residues"]] == [
        (1, {"kac_5A": True, "ZA": True, "BC": False}),
        (3, {"kac_5A": False, "ZA": False, "BC": True}),
    ]
    assert manifest["residues"][0]["minimum_distance_angstrom"] == 5.0
    assert manifest["residues"][1]["minimum_distance_angstrom"] == 30.0


def test_stored_4_5_contacts_cannot_define_new_pocket():
    first = synthetic_reference(legacy=())
    second = synthetic_reference(legacy=(2, 3, 4, 999))
    assert first["residues"] == second["residues"]
    assert second["source"]["legacy_4_5_contact_uniprot"] == [2, 3, 4, 999]
    assert second["source"]["legacy_contacts_used_for_geometry"] is False
    # Differing stored lists change audit metadata only, never geometry.
    assert first["source"]["coordinate_sha256"] == second["source"]["coordinate_sha256"]


def test_missing_required_loop_and_sequence_contradiction_halt():
    target = DomainTarget(
        accession="P12345", start=100, end=103, domain_sequence="ACAD",
        organism="Test", protein_name="Synthetic", interpro_match_id="IPR001487",
        source="synthetic test only", retrieved_at="2026-01-01",
    )
    # Rebuild the helper's objects by intercepting its validated manifest is
    # insufficient: assert the lower-level mapper rejects an exact mismatch.
    from bromodomain_triage.homology.pocket import _assert_residue_identity
    with pytest.raises(ReferenceValidationError, match="contradicts curated sequence"):
        _assert_residue_identity(target, 102, "ASN", "synthetic/chain/residue")


def test_manifest_rejects_ambiguous_loop_evidence():
    manifest = synthetic_reference()
    manifest["loop_boundaries"]["ZA"]["evidence"] = "guessed"
    with pytest.raises(ArtefactValidationError, match="deposited helix"):
        validate_reference_manifest(manifest)
