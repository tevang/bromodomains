from __future__ import annotations

from types import SimpleNamespace

import pytest

from bromodomain_triage.triage.assessments import TriageReport
from bromodomain_triage.validation.comparisons import (
    ComparisonError, compare_atad2, compare_conclusions, extract_conclusions,
)
from bromodomain_triage.validation.execution import FIVE_R4Z_SELECTOR

SUBJECT = FIVE_R4Z_SELECTOR.compound_id
ANALOGUE = "UIHJJMSWZNYBQU-OYHNWAKOSA-N"
TARGET = FIVE_R4Z_SELECTOR.target_domain_id
SELECTED = FIVE_R4Z_SELECTOR.as_dict()
OTHER = {**SELECTED, "provenance_ref": "4A9J/TYL/B"}
ANALOGUE_REF = {**SELECTED, "compound_id": ANALOGUE, "provenance_ref": "5N2M/8J2/A"}
SCREEN = {
    "evidence_type": "direct_measurement", "provenance_kind": "in_house_nmr_screen",
    "provenance_ref": "screen/Plate4/B5", "compound_id": SUBJECT, "target_domain_id": TARGET,
}


def _report(refs=(), *, analogue=False, tier="A"):
    structural = ([ANALOGUE_REF] if analogue else list(refs))
    tier_decision = SimpleNamespace(tier=tier, evidence_refs=(SCREEN, *refs))
    assessment = SimpleNamespace(
        hit="Plate 4 B5", compound_id=SUBJECT, tier=tier_decision,
    )
    claims = {"Plate 4 B5:tier": tuple(refs)}
    if structural:
        claims["Plate 4 B5:motifs"] = tuple(structural)
    return TriageReport(
        assessments=(assessment,), tension_statement="", best_measured_hit=None,
        best_supported_hit="Plate 4 B5", claim_refs=claims,
    )


def _target(rows):
    return next(row for row in rows if row.identity.conclusion_kind == "target_association")


def test_independent_route_survives_without_selected_row_and_exact_analogue_ids_differ():
    baseline = _report([SELECTED, OTHER])
    holdout = _report([OTHER])
    rows = compare_conclusions(baseline, holdout, FIVE_R4Z_SELECTOR)
    route = _target(rows)
    assert route.outcome == "independently_reproduced"
    assert route.identity.route_kind == "exact_subject"
    assert [key.provenance_ref for key in route.surviving_evidence_keys] == ["4A9J/TYL/B"]
    aggregate = compare_atad2(rows)
    assert aggregate.status == "survives_via_other_evidence"
    assert aggregate.exact_subject_conclusion_ids == (route.identity.conclusion_id,)
    assert aggregate.analogue_conclusion_ids == ()

    analogue_baseline = _report(analogue=True)
    analogue_holdout = _report(analogue=True)
    analogue_rows = compare_conclusions(analogue_baseline, analogue_holdout, FIVE_R4Z_SELECTOR)
    assert _target(analogue_rows).identity.route_kind == "analogue_context"
    analogue_aggregate = compare_atad2(analogue_rows)
    assert analogue_aggregate.exact_subject_conclusion_ids == ()
    assert analogue_aggregate.analogue_conclusion_ids == (_target(analogue_rows).identity.conclusion_id,)


def test_sole_selected_record_loss_is_retrieval_not_reasoning():
    rows = compare_conclusions(_report([SELECTED]), _report([]), FIVE_R4Z_SELECTOR)
    route = _target(rows)
    assert route.outcome == "single_record_retrieval"
    assert route.baseline_evidence_keys[0].as_dict() == SELECTED
    assert route.surviving_evidence_keys == ()
    assert compare_atad2(rows).status == "not_reached_without_held_out_row"


def test_multiroute_loss_is_not_mislabelled_single_record_retrieval():
    rows = compare_conclusions(_report([SELECTED, OTHER]), _report([]), FIVE_R4Z_SELECTOR)
    assert _target(rows).outcome == "lost_multiroute_or_threshold_dependent"
    assert compare_atad2(rows).status == "not_reached_without_held_out_row"


def test_holdout_only_route_is_visible_but_not_survival():
    rows = compare_conclusions(_report([OTHER]), _report([OTHER, ANALOGUE_REF]), FIVE_R4Z_SELECTOR)
    analogue = next(row for row in rows if row.identity.route_kind == "analogue_context")
    assert analogue.outcome == "new_holdout_only"
    assert analogue.identity.conclusion_id not in compare_atad2(rows).surviving_conclusion_ids


def test_execution_failure_marks_every_baseline_conclusion_not_assessable():
    rows = compare_conclusions(
        _report([SELECTED, OTHER]), None, FIVE_R4Z_SELECTOR, holdout_execution_failed=True,
    )
    assert rows and all(row.outcome == "not_assessable_execution_failure" for row in rows)
    assert compare_atad2(rows, execution_failed=True).status == "not_assessable_execution_failure"
    with pytest.raises(ComparisonError):
        compare_conclusions(None, _report([]), FIVE_R4Z_SELECTOR, holdout_execution_failed=True)


def test_selected_evidence_in_holdout_fails_instead_of_becoming_survival():
    with pytest.raises(ComparisonError, match="leaked"):
        compare_conclusions(_report([SELECTED]), _report([SELECTED]), FIVE_R4Z_SELECTOR)


def test_tier_rank_and_evidence_keys_are_stable_and_serialized_without_local_ids():
    baseline = _report([OTHER])
    extracted = extract_conclusions(baseline)
    tier = next(row for row in extracted if row.identity.conclusion_kind == "tier")
    assert tier.rank == 1 and tier.tier == "A"
    assert tier.identity.subject_compound_id == SUBJECT
    assert tier.identity.conclusion_id.startswith("tier:")
    assert "5R4Z" not in tier.identity.conclusion_id
    rows = compare_conclusions(baseline, _report([OTHER], tier="B"), FIVE_R4Z_SELECTOR)
    compared_tier = next(row for row in rows if row.identity.conclusion_kind == "tier")
    assert (compared_tier.baseline_tier, compared_tier.holdout_tier) == ("A", "B")
