from __future__ import annotations

from dataclasses import replace

import pytest

from bromodomain_triage.homology.artefacts import read_json, sha256_text, validate_reference_manifest
from bromodomain_triage.homology.errors import ArtefactValidationError, ReferenceValidationError
from bromodomain_triage.homology.pocket import (
    AA3_TO_1,
    LoopBoundary,
    derive_audited_loops,
    measure_reference_pocket,
    select_experimental_reference,
)
from bromodomain_triage.homology.regeneration import regenerate_artefacts
from bromodomain_triage.targets.model import DomainTarget
from bromodomain_triage.targets.seed import load_seed
from bromodomain_triage.structures.mmcif import (
    AtomRecord,
    LigandInstance,
    ParsedEntry,
    PolymerChain,
    RefSeqSegment,
    parse_mmcif,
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


AA1_TO_3 = {value: key for key, value in AA3_TO_1.items()}
# Hand-specified topology: two preceding long helices disambiguate alpha_Z to
# the nearest H_Z; alpha_B ends exactly at the KAc Asn (label 85).
TOPOLOGY_HELICES = (
    ("H_PRE", "1", 1, 30),
    ("H_Z", "1", 35, 50),
    ("H_A", "1", 55, 64),
    ("H_B", "1", 70, 85),
    ("H_C", "1", 90, 100),
    ("H_CLASS2", "2", 105, 110),
)


def _topology_target():
    return next(
        target for target in load_seed().records
        if target.target_domain_id == "Q6PL18:980-1094"
    )


def _topology_mmcif(
    pdb_id="9ZZZ", chain="A", ligand="B", *, helices=TOPOLOGY_HELICES,
    missing_labels=(), extra_ligands=(),
):
    target = _topology_target()
    assert target.domain_sequence[84] == "N"  # hand anchor: 980 + 85 - 1 = 1064
    lines = [
        f"data_{pdb_id}",
        f"_entry.id {pdb_id}",
        "_struct.title 'synthetic audited-loop topology fixture'",
        "loop_", "_entity.id", "_entity.type", "_entity.pdbx_description",
        "1 polymer 'curated Q6PL18 test sequence'",
        "2 non-polymer ALY",
        "loop_", "_struct_ref_seq.align_id", "_struct_ref_seq.pdbx_strand_id",
        "_struct_ref_seq.seq_align_beg", "_struct_ref_seq.pdbx_seq_align_beg_ins_code",
        "_struct_ref_seq.seq_align_end", "_struct_ref_seq.pdbx_seq_align_end_ins_code",
        "_struct_ref_seq.pdbx_db_accession", "_struct_ref_seq.db_align_beg",
        "_struct_ref_seq.pdbx_db_align_beg_ins_code", "_struct_ref_seq.db_align_end",
        "_struct_ref_seq.pdbx_db_align_end_ins_code",
        f"1 {chain} 1 ? 115 ? Q6PL18 980 ? 1094 ?",
        "loop_", "_struct_conf.conf_type_id", "_struct_conf.id",
        "_struct_conf.pdbx_PDB_helix_class", "_struct_conf.beg_label_asym_id",
        "_struct_conf.beg_label_seq_id", "_struct_conf.end_label_asym_id",
        "_struct_conf.end_label_seq_id",
    ]
    lines.extend(
        f"HELX_P {helix_id} {helix_class} {chain} {start} {chain} {end}"
        for helix_id, helix_class, start, end in helices
    )
    lines.extend([
        "loop_", "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
        "_atom_site.label_atom_id", "_atom_site.label_alt_id", "_atom_site.label_comp_id",
        "_atom_site.label_asym_id", "_atom_site.label_entity_id", "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
        "_atom_site.Cartn_z", "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
        "_atom_site.pdbx_formal_charge", "_atom_site.auth_seq_id", "_atom_site.auth_comp_id",
        "_atom_site.auth_asym_id", "_atom_site.auth_atom_id", "_atom_site.pdbx_PDB_model_num",
    ])
    serial = 1
    for label, residue in enumerate(target.domain_sequence, start=1):
        if label in missing_labels:
            continue
        comp = AA1_TO_3[residue]
        z = 4.0 if label == 84 else 100.0 + label
        lines.append(
            f"ATOM {serial} C CA . {comp} {chain} 1 {label} ? 0.0 0.0 {z:.1f} "
            f"1.00 20.00 ? {target.start + label - 1} {comp} {chain} CA 1"
        )
        serial += 1
    lines.append(
        f"HETATM {serial} C C1 . ALY {ligand} 2 . ? 0.0 0.0 0.0 "
        f"1.00 20.00 ? 999 ALY {chain} C1 1"
    )
    for extra_ligand in extra_ligands:
        serial += 1
        lines.append(
            f"HETATM {serial} C C1 . ALY {extra_ligand} 2 . ? 0.0 0.0 0.0 "
            f"1.00 20.00 ? 999 ALY {chain} C1 1"
        )
    return "\n".join(lines) + "\n"


def _topology_provenance(text):
    return {
        "coordinate_sha256": sha256_text(text), "source_url": "synthetic://topology",
        "licence": "synthetic test only", "provider": "synthetic",
        "model_type": "experimental", "operation": "injected-fixture",
    }


def _topology_candidate(pdb_id="9ZZZ", chain="A", ligand="B", contacts=(999999,)):
    return {
        "retained": True, "ccd": "ALY", "target_domain_id": "Q6PL18:980-1094",
        "domain_chain_label": chain, "kac_asn_position": 1064, "pdb_id": pdb_id,
        "ligand_instance": f"{ligand}/ALY", "contact_residues": list(contacts),
    }


def _injected_topology_loader(bodies):
    def load(pdb_id):
        text = bodies[pdb_id]
        return text, _topology_provenance(text)
    return load


def test_struct_conf_topology_kac_anchor_and_longer_alpha_z_are_hand_derived():
    text = _topology_mmcif()
    entry = parse_mmcif("9ZZZ", text)
    loops = derive_audited_loops(text, entry, "A", _topology_target(), 1064)
    assert (loops["ZA"].start_label_seq, loops["ZA"].end_label_seq) == (51, 54)
    assert (loops["BC"].start_label_seq, loops["BC"].end_label_seq) == (86, 89)
    assert "alpha_Z=H_Z[35-50]" in loops["ZA"].evidence
    assert "alpha_A=H_A[55-64]" in loops["ZA"].evidence
    assert "alpha_B=H_B[70-85]" in loops["ZA"].evidence
    assert "alpha_C=H_C[90-100]" in loops["ZA"].evidence
    assert "H_PRE" not in loops["ZA"].evidence
    assert "H_CLASS2" not in loops["ZA"].evidence


@pytest.mark.parametrize("helices, message", [
    (
        tuple((h, "2" if h == "H_B" else c, s, e) for h, c, s, e in TOPOLOGY_HELICES),
        "expected exactly one class-1 alpha_B helix ending at KAc Asn label 85",
    ),
    (
        TOPOLOGY_HELICES + (("H_B_DUP", "1", 72, 85),),
        "expected exactly one class-1 alpha_B helix ending at KAc Asn label 85",
    ),
    (
        (("H_SHORT", "1", 48, 49), ("H_A", "1", 55, 64),
         ("H_B", "1", 70, 85), ("H_C", "1", 90, 100)),
        "no preceding longer alpha_Z helix",
    ),
    (
        tuple((h, c, 60 if h == "H_B" else s, e) for h, c, s, e in TOPOLOGY_HELICES),
        "overlapping/incoherent helix topology",
    ),
])
def test_incoherent_missing_or_ambiguous_topology_fails_closed(helices, message):
    text = _topology_mmcif(helices=helices)
    with pytest.raises(ReferenceValidationError, match=message):
        derive_audited_loops(text, parse_mmcif("9ZZZ", text), "A", _topology_target(), 1064)


def test_incomplete_kac_anchor_coordinates_fail_before_loop_assignment():
    text = _topology_mmcif(missing_labels=(85,))
    with pytest.raises(ReferenceValidationError, match="KAc Asn coordinates absent"):
        derive_audited_loops(text, parse_mmcif("9ZZZ", text), "A", _topology_target(), 1064)


def test_missing_required_loop_coordinate_guard_cannot_shrink_pocket():
    text = _topology_mmcif(missing_labels=(51,))
    entry = parse_mmcif("9ZZZ", text)
    loops = derive_audited_loops(text, entry, "A", _topology_target(), 1064)
    with pytest.raises(ReferenceValidationError, match="ZA residue 51 has no usable coordinates"):
        measure_reference_pocket(
            entry, text, target=_topology_target(), chain_label="A", ligand_instance="B/ALY",
            loops=loops, provenance=_topology_provenance(text), selection_rule="synthetic test",
        )


def test_reference_selection_is_4qsp_first_then_stable_pdb_chain_ligand():
    texts = {
        "4QSP": _topology_mmcif("4QSP"),
        # Both A/ALY and B/ALY are fully usable: selection must follow stable
        # candidate order rather than succeeding only after an absent ligand.
        "9AAA": _topology_mmcif("9AAA", ligand="A", extra_ligands=("B",)),
    }
    loader = _injected_topology_loader(texts)
    selected = select_experimental_reference(
        [_topology_candidate("9AAA"), _topology_candidate("4QSP")], mmcif_loader=loader,
    )
    assert selected["source"]["pdb_id"] == "4QSP"
    assert selected["source"]["retrieval_operation"] == "injected-fixture"
    # The stored 4.5 A contacts are audit only and cannot invent pocket members.
    assert selected["source"]["legacy_4_5_contact_uniprot"] == [999999]
    assert selected["source"]["legacy_contacts_used_for_geometry"] is False
    assert {r["reference_uniprot"] for r in selected["residues"]}.isdisjoint({999999})

    selected = select_experimental_reference([
        _topology_candidate("9AAA", chain="B", ligand="A"),
        _topology_candidate("9AAA", chain="A", ligand="B"),
        _topology_candidate("9AAA", chain="A", ligand="A"),
    ], mmcif_loader=loader)
    assert (selected["source"]["pdb_id"], selected["source"]["chain_label"],
            selected["source"]["ligand_instance"]) == ("9AAA", "A", "A/ALY")


def test_all_reference_candidate_failures_are_aggregated_in_stable_order():
    calls = []
    bodies = {"9AAA": "invalid nine-aaa", "9BBB": "invalid nine-bbb"}

    def loader(pdb_id):
        calls.append(pdb_id)
        text = bodies[pdb_id]
        return text, _topology_provenance(text)

    with pytest.raises(ReferenceValidationError) as error:
        select_experimental_reference([
            _topology_candidate("9BBB", chain="B"),
            _topology_candidate("9AAA", chain="B"),
            _topology_candidate("9AAA", chain="A", ligand="A"),
        ], mmcif_loader=loader)
    assert calls == ["9AAA", "9AAA", "9BBB"]
    message = str(error.value)
    assert message.startswith("no scientifically usable experimental ALY reference; production halted:")
    assert "- 9AAA/A/A/ALY: MmcifParseError:" in message
    assert "- 9AAA/B/B/ALY: MmcifParseError:" in message
    assert "- 9BBB/B/B/ALY: MmcifParseError:" in message


def test_production_regeneration_calls_selection_and_loop_derivation_without_public_cache(tmp_path):
    text = _topology_mmcif("4QSP")
    hashes = regenerate_artefacts(
        output_directory=tmp_path,
        reference_records=[_topology_candidate("4QSP")],
        mmcif_loader=_injected_topology_loader({"4QSP": text}),
    )
    assert hashes["reference_manifest.json"] == sha256_text(
        (tmp_path / "reference_manifest.json").read_text()
    )
    manifest = read_json(tmp_path / "reference_manifest.json", validate_reference_manifest)
    assert (manifest["loop_boundaries"]["ZA"]["start_label_seq"],
            manifest["loop_boundaries"]["ZA"]["end_label_seq"]) == (51, 54)
    assert (manifest["loop_boundaries"]["BC"]["start_label_seq"],
            manifest["loop_boundaries"]["BC"]["end_label_seq"]) == (86, 89)
    assert manifest["source"]["pdb_id"] == "4QSP"
    assert manifest["source"]["retrieval_operation"] == "injected-fixture"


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
