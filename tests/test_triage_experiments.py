"""Evidence-derived next experiments for actual disclosed match rows."""

from __future__ import annotations

from copy import deepcopy

import pytest

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.matches import load_fixture_hits
from bromodomain_triage.promiscuity.availability import read_availability_store
from bromodomain_triage.triage.evidence import (
    load_exact_structure_evidence,
    load_match_rows,
)
from bromodomain_triage.triage.experiments import derive_next_experiment
from bromodomain_triage.triage.tiers import (
    TIER_LABELS,
    TierDecision,
    containment_count,
    mmp_count,
    nearest_neighbours,
    nearest_tanimoto,
)

SCREEN = {
    "evidence_type": "direct_measurement",
    "provenance_kind": "internal_plate_well",
    "provenance_ref": "test/screen",
    "compound_id": "query",
    "target_domain_id": "Q5A4W8:383-494",
    "assay_observable": "weighted CSP",
}


def _decision(row, tier: str, qualifying=(), allowed=("pdb", "chembl")):
    return TierDecision(
        tier,
        TIER_LABELS[tier],
        "test",
        (SCREEN,),
        qualifying,
        {name: nearest_tanimoto(row, name) for name in allowed},
        {name: containment_count(row, name) for name in allowed},
        {name: mmp_count(row, name) for name in allowed},
    )


def _nearest_refs(row, binder_set: str):
    binder_id = nearest_neighbours(row, binder_set)[0]["binder_compound_id"]
    ref = {
        "evidence_type": "structural_pose" if binder_set == "pdb" else "direct_measurement",
        "provenance_kind": "pdb_id" if binder_set == "pdb" else "chembl_activity_id",
        "provenance_ref": f"test-{binder_set}-analogue",
        "compound_id": binder_id,
        "target_domain_id": "Q6PL18:980-1094",
    }
    return {binder_set: {binder_id: (ref,)}}


@pytest.fixture(scope="module")
def disclosed():
    matches = load_match_rows()
    structures = load_exact_structure_evidence()
    return {
        hit.hit: (
            matches[standardise_structure(hit.smiles).inchikey],
            structures[standardise_structure(hit.smiles).inchikey],
        )
        for hit in load_fixture_hits()
    }


@pytest.mark.parametrize(
    "hit, analogue_set, expected_experiment",
    [
        ("Plate 4 B5", "pdb", "Counter-screen"),
        ("Plate 4 E6", "chembl", "SPR"),
        ("Plate 5 F8", "chembl", "SPR"),
    ],
)
def test_a_b_hits_have_growth_analogue_and_discriminating_experiment(
    disclosed, hit, analogue_set, expected_experiment
):
    row, structure = disclosed[hit]
    qualifier = () if analogue_set == "pdb" else (analogue_set,)
    decision = _decision(row, "A" if analogue_set == "pdb" else "B", qualifier)
    proposal = derive_next_experiment(
        decision, row, structure, _nearest_refs(row, analogue_set), SCREEN
    )
    assert proposal is not None
    assert proposal.growth_vector
    assert proposal.nearest_analogue
    assert expected_experiment in proposal.discriminating_experiment
    assert proposal.evidence_refs
    assert proposal.growth_vector_id.startswith("growth-")
    assert proposal.availability.growth_vector_id == proposal.growth_vector_id
    assert proposal.availability.status == "availability-unavailable: mcp-zinc not configured"
    assert proposal.availability.catalogue_count is None
    assert proposal.availability.make_on_demand_count is None
    repeated = derive_next_experiment(
        decision, row, structure, _nearest_refs(row, analogue_set), SCREEN
    )
    assert repeated.growth_vector_id == proposal.growth_vector_id
    assert repeated.growth_vector_context == proposal.growth_vector_context
    records = read_availability_store()
    assert len(records) == 3
    selected = [record for record in records.values() if record["growth_vector_id"] == proposal.growth_vector_id]
    assert len(selected) == 1
    assert selected[0]["state"] == "not_configured"
    assert selected[0]["failure_reason"] == "mcp-zinc not configured"
    assert selected[0]["response"] is None and selected[0]["counts"] is None
    assert selected[0]["availability_record_id"] == proposal.availability.availability_record_id
    assert not ({"query_smiles", "query_variable", "query_structure"} & set(proposal.growth_vector_context))
    if proposal.growth_vector_context["kind"] == "mmp":
        assert proposal.growth_vector_context["seed_compound_id"] == proposal.growth_vector_context["binder_compound_id"]
        assert proposal.growth_vector_context["attachment"] == "[*:1]"
    if hit == "Plate 4 B5":
        assert "[*:1]" in proposal.growth_vector
    if hit == "Plate 4 E6":
        assert "no extending MMP variable" in proposal.growth_vector
    if hit == "Plate 5 F8":
        assert "MHQMGRWLTOOIHZ-UHFFFAOYSA-N" in proposal.nearest_analogue


@pytest.mark.parametrize(
    "hit", ["Plate 1 E7", "Plate 11 D6", "Plate 5 E9", "Plate 2 B8", "Plate 4 F6"]
)
def test_c_d_hits_have_no_next_experiment(disclosed, hit):
    row, structure = disclosed[hit]
    tier = "D" if hit in {"Plate 2 B8", "Plate 4 F6"} else "C"
    assert derive_next_experiment(_decision(row, tier), row, structure, {}, SCREEN) is None


def test_next_experiment_uses_highest_nn_analogue_that_carries_refs(disclosed):
    row, structure = disclosed["Plate 4 B5"]
    row = deepcopy(row)
    row["sets"]["pdb"]["nearest_neighbours"] = [
        {"binder_compound_id": "uncited-highest", "tanimoto": 0.99},
        {"binder_compound_id": "cited-lower", "tanimoto": 0.88},
    ]
    cited_ref = {
        "evidence_type": "structural_pose",
        "provenance_kind": "pdb_id",
        "provenance_ref": "test/cited-lower",
        "compound_id": "cited-lower",
        "target_domain_id": "Q6PL18:980-1094",
    }
    proposal = derive_next_experiment(
        _decision(row, "A"),
        row,
        structure,
        {"pdb": {"cited-lower": (cited_ref,)}},
        SCREEN,
    )
    assert proposal is not None
    assert proposal.nearest_analogue.startswith("cited-lower (pdb Tanimoto 0.880000")
    assert "uncited-highest" not in proposal.nearest_analogue
