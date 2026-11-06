"""Synthetic tier boundaries, MMP isolation, promiscuity, and citation failures."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from bromodomain_triage.triage.evidence import ExactStructureEvidence
from bromodomain_triage.triage.tiers import (
    CitationError,
    evaluate_tier,
    nearest_tanimoto,
)


def _ref(name: str, *, compound_id: str | None = None) -> dict:
    return {
        "evidence_type": "direct_measurement",
        "provenance_kind": "chembl_activity_id",
        "provenance_ref": name,
        "compound_id": compound_id or name,
        "target_domain_id": "O60885:56-166",
    }


SCREEN = {
    "evidence_type": "direct_measurement",
    "provenance_kind": "internal_plate_well",
    "provenance_ref": "DSI-test/Plate 1/A1",
    "compound_id": "QUERY",
    "target_domain_id": "Q5A4W8:383-494",
    "assay_observable": "weighted CSP",
}


def _set(containment: int, nn: float, *, mmp: int = 0, cite: bool = True) -> dict:
    hits = []
    for index in range(containment):
        binder = f"contained-{index}"
        hits.append(
            {
                "binder_compound_id": binder,
                "associations": [
                    {
                        "target_domain_id": "O60885:56-166",
                        "evidence_refs": [_ref(f"containment-{index}", compound_id=binder)],
                    }
                ]
                if cite
                else [],
            }
        )
    return {
        "containment": {"n_total": containment, "hits": hits},
        "nearest_neighbours": [{"binder_compound_id": "nearest", "tanimoto": nn}],
        "mmp": {"n_total": mmp, "hits": []},
    }


def _row(pdb=(0, 0.2), chembl=(0, 0.2), *, mmp_pdb=0, mmp_chembl=0) -> dict:
    return {
        "sets": {
            "pdb": _set(*pdb, mmp=mmp_pdb),
            "chembl": _set(*chembl, mmp=mmp_chembl),
        }
    }


def _nearest_refs(*sets: str) -> dict:
    return {name: {"nearest": [_ref(f"{name}-nn")]} for name in sets}


MOTIF = SimpleNamespace(motif_id="test-motif")
MOTIF_REFS = {"test-motif": [_ref("motif-contact")]}


def test_a_precedes_b_and_uses_direct_seeded_domain_pose():
    decision = evaluate_tier(
        _row(pdb=(1, 1.0)),
        direct_pose_refs=[_ref("direct-pose")],
        nearest_evidence_refs=_nearest_refs("pdb"),
        screen_evidence_ref=SCREEN,
    )
    assert decision.tier == "A"
    assert any(ref["provenance_ref"] == "direct-pose" for ref in decision.evidence_refs)
    assert decision.nn_tanimoto["pdb"] == 1.0


def test_five_non_bromodomain_entries_are_promiscuity_never_tier_a():
    structure = ExactStructureEvidence(
        (), ("1AAA", "2BBB", "3CCC", "4DDD", "5EEE"), "2026-01-01", "test"
    )
    decision = evaluate_tier(_row(), screen_evidence_ref=SCREEN)
    assert decision.tier == "D"
    assert len(structure.non_bromodomain_entries) == 5
    assert structure.promiscuity_flag == "appears in ≥3 unrelated fragment campaigns"


def test_e6_boundary_is_inclusive_when_same_set_has_containment():
    decision = evaluate_tier(
        _row(pdb=(2, 0.349999), chembl=(20, 0.35)),
        motifs=[MOTIF],
        motif_evidence_refs=MOTIF_REFS,
        nearest_evidence_refs=_nearest_refs("chembl"),
        screen_evidence_ref=SCREEN,
    )
    assert decision.tier == "B"
    assert decision.qualifying_sets == ("chembl",)
    assert decision.nn_tanimoto["chembl"] == 0.35


def test_e7_drifted_nn_below_threshold_keeps_containment_at_c():
    decision = evaluate_tier(
        _row(chembl=(1, 0.34)),
        motifs=[MOTIF],
        motif_evidence_refs=MOTIF_REFS,
        screen_evidence_ref=SCREEN,
    )
    assert decision.tier == "C"
    assert decision.containment["chembl"] == 1


def test_substructure_without_proximity_and_mmp_only_are_not_b():
    without_proximity = evaluate_tier(
        _row(pdb=(2, 0.34), mmp_pdb=10),
        nearest_evidence_refs=_nearest_refs("pdb"),
        screen_evidence_ref=SCREEN,
    )
    mmp_only = evaluate_tier(
        _row(pdb=(0, 0.8), mmp_pdb=100),
        nearest_evidence_refs=_nearest_refs("pdb"),
        screen_evidence_ref=SCREEN,
    )
    assert without_proximity.tier == "D"
    assert mmp_only.tier == "D"
    assert mmp_only.mmp_context["pdb"] == 100


def test_high_nn_without_containment_is_not_b_and_nn_is_still_reported():
    decision = evaluate_tier(
        _row(chembl=(0, 0.99)),
        nearest_evidence_refs=_nearest_refs("chembl"),
        screen_evidence_ref=SCREEN,
    )
    assert decision.tier == "D"
    assert decision.nn_tanimoto["chembl"] == 0.99
    assert nearest_tanimoto(_row(chembl=(0, 0.99)), "pdb") == 0.2


def test_pdb_only_ablation_removes_only_chembl_b_support():
    decision = evaluate_tier(
        _row(pdb=(0, 0.47), chembl=(1, 0.51)),
        motifs=[MOTIF],
        motif_evidence_refs=MOTIF_REFS,
        nearest_evidence_refs=_nearest_refs("pdb"),
        screen_evidence_ref=SCREEN,
        allowed_sets=("pdb",),
    )
    assert decision.tier == "C"
    assert set(decision.nn_tanimoto) == {"pdb"}


@pytest.mark.parametrize("kind", ["containment", "nearest", "motif", "screen"])
def test_empty_or_missing_citations_fail_the_build(kind):
    kwargs = {
        "motifs": [MOTIF],
        "motif_evidence_refs": MOTIF_REFS,
        "nearest_evidence_refs": _nearest_refs("chembl"),
        "screen_evidence_ref": SCREEN,
    }
    row = _row(chembl=(1, 0.5))
    if kind == "containment":
        row["sets"]["chembl"]["containment"]["hits"][0]["associations"] = []
        kwargs["motifs"] = []
    elif kind == "nearest":
        kwargs["nearest_evidence_refs"] = {}
        kwargs["motifs"] = []
    elif kind == "motif":
        row = _row()
        kwargs["motif_evidence_refs"] = {}
    else:
        kwargs["screen_evidence_ref"] = None
    with pytest.raises(CitationError):
        evaluate_tier(row, **kwargs)
