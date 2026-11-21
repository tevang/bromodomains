from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace

import pytest

from bromodomain_triage.triage.assessments import TriageReport
from bromodomain_triage.validation.controls import (
    evaluate_negative_controls, evaluate_regression, load_regression_fixture,
)
from bromodomain_triage.validation.models import DriftReason, RegressionPin

FIXTURE = load_regression_fixture("data/validation/eight_hit_tiers.json")
SUBJECT = "ZDALGCTWWSVNDR-UHFFFAOYSA-N"
ANALOGUE = "UIHJJMSWZNYBQU-OYHNWAKOSA-N"


def _drift(**changes):
    values = dict(
        hit="Plate 4 B5", rule_version=FIXTURE.rule_version,
        input_set_id=FIXTURE.input_set_id, old_rank=1, new_rank=1,
        old_tier="A", new_tier="B", reason="scientific rule calibration changed this reviewed tier",
    )
    values.update(changes)
    return DriftReason(**values)


def test_real_external_pins_pass_and_exactly_applicable_drift_can_be_authorized():
    assert evaluate_regression(FIXTURE.pins, FIXTURE).passed
    observed = tuple(replace(pin, tier="B") if pin.hit == "Plate 4 B5" else pin for pin in FIXTURE.pins)
    unauthorized = evaluate_regression(observed, FIXTURE)
    assert not unauthorized.passed
    finding = next(row for row in unauthorized.findings if row.hit == "Plate 4 B5")
    assert (finding.expected_tier, finding.observed_tier) == ("A", "B")
    assert finding.reason == "missing_drift_reason"
    authorized = evaluate_regression(observed, replace(FIXTURE, drift_reasons=(_drift(),)))
    assert authorized.passed
    assert authorized.applied_drift_reasons == (_drift(),)


@pytest.mark.parametrize("kind,expected_reason", [
    ("stale", "stale_drift_reason"),
    ("duplicate", "duplicate_drift_reason"),
    ("inapplicable", "inapplicable_drift_reason"),
])
def test_invalid_drift_records_fail_closed_with_expected_and_observed_values(kind, expected_reason):
    observed = tuple(replace(pin, tier="B") if pin.hit == "Plate 4 B5" else pin for pin in FIXTURE.pins)
    if kind == "stale":
        reasons = (_drift(rule_version="old-rule"),)
    elif kind == "duplicate":
        reasons = (_drift(), _drift())
    else:
        reasons = (_drift(old_rank=2),)
    result = evaluate_regression(observed, replace(FIXTURE, drift_reasons=reasons))
    assert not result.passed
    assert any(row.reason == expected_reason for row in result.findings)
    finding = next(row for row in result.findings if row.code == "unexplained_tier_drift")
    assert (finding.expected_rank, finding.observed_rank) == (1, 1)
    assert (finding.expected_tier, finding.observed_tier) == ("A", "B")


def test_hit_set_and_rank_changes_report_both_sides():
    missing = evaluate_regression(FIXTURE.pins[:-1], FIXTURE)
    assert not missing.passed
    assert any(row.hit == "Plate 4 F6" and row.observed_rank is None for row in missing.findings)
    extra = evaluate_regression((*FIXTURE.pins, RegressionPin(hit="Extra hit", rank=9, tier="D")), FIXTURE)
    assert any(row.hit == "Extra hit" and row.expected_rank is None for row in extra.findings)
    moved = tuple(replace(pin, rank=9) if pin.hit == "Plate 4 B5" else pin for pin in FIXTURE.pins)
    ranked = evaluate_regression(moved, FIXTURE)
    finding = next(row for row in ranked.findings if row.hit == "Plate 4 B5")
    assert (finding.expected_rank, finding.observed_rank) == (1, 9)


def test_unused_inapplicable_drift_cannot_silence_a_matching_baseline():
    result = evaluate_regression(FIXTURE.pins, replace(FIXTURE, drift_reasons=(_drift(new_tier="D"),)))
    assert not result.passed
    assert any(row.code == "inapplicable_drift_reason" for row in result.findings)


def _ref(provenance_kind, provenance_ref, compound=ANALOGUE, target="Q6PL18:980-1094"):
    return {
        "evidence_type": "structural_pose" if provenance_kind == "pdb_id" else "direct_measurement",
        "provenance_kind": provenance_kind, "provenance_ref": provenance_ref,
        "compound_id": compound, "target_domain_id": target,
    }


def _assessment(hit, tier, qualifying=(), *, recurrence_count=0, flag="", overlap=False):
    subject = SUBJECT
    recurrence_refs = tuple(_ref("pdb_id", f"REC{i}/L/A", subject, "P12345:1-100") for i in range(recurrence_count))
    tier_refs = [_ref("in_house_nmr_screen", f"screen/{hit}", subject)]
    if tier == "B":
        tier_refs.append(_ref("chembl_activity_id", "CHEMBL-activity-1", ANALOGUE))
    if overlap and recurrence_refs:
        tier_refs.append(recurrence_refs[0])
    return SimpleNamespace(
        hit=hit, compound_id=subject,
        tier=SimpleNamespace(tier=tier, qualifying_sets=tuple(qualifying), evidence_refs=tuple(tier_refs)),
        structure=SimpleNamespace(bromodomain_entries=(), non_bromodomain_entries=tuple(f"N{i}" for i in range(recurrence_count))),
        recurrence=SimpleNamespace(evidence_refs=recurrence_refs, promiscuity_liability=bool(flag)),
        promiscuity_flag=flag,
    )


def _reports(*, b8_tier="D", f6_tier="D", f8_tier="B", recurrence_count=5,
             flag="appears in ≥3 unrelated fragment campaigns", qualifying=("chembl",),
             ablation_tier="C", overlap=False):
    baseline = TriageReport(
        assessments=(
            _assessment("Plate 2 B8", b8_tier),
            _assessment("Plate 4 F6", f6_tier),
            _assessment("Plate 5 F8", f8_tier, qualifying, recurrence_count=recurrence_count, flag=flag, overlap=overlap),
        ), tension_statement="", best_measured_hit=None,
        best_supported_hit="Plate 4 B5", claim_refs={},
    )
    ablated = TriageReport(
        assessments=(_assessment("Plate 5 F8", ablation_tier, recurrence_count=recurrence_count, flag=flag),),
        tension_statement="", best_measured_hit=None, best_supported_hit="Plate 5 F8",
        claim_refs={}, allowed_sets=("pdb",),
    )
    return baseline, ablated


def test_negative_controls_require_d_d_b_c_and_five_disjoint_recurrence_citations():
    result = evaluate_negative_controls(*_reports())
    assert result.passed
    f8 = next(row for row in result.checks if row.hit == "Plate 5 F8")
    assert f8.recurrence_citation_count == 5
    assert f8.promiscuity_flag and f8.qualifying_sets == ("chembl",)


@pytest.mark.parametrize("changes,failure_text", [
    ({"b8_tier": "C"}, "observed_tier=C"),
    ({"f6_tier": "B"}, "observed_tier=B"),
    ({"recurrence_count": 4}, "4/True"),
    ({"flag": ""}, "5/False"),
    ({"qualifying": ()}, "ChEMBL"),
    ({"overlap": True}, "recurrence references entered tier support"),
    ({"f8_tier": "A"}, "observed_tier=A"),
])
def test_every_negative_control_mismatch_fails_with_hit_and_observed_values(changes, failure_text):
    result = evaluate_negative_controls(*_reports(**changes))
    assert not result.passed
    assert any(failure_text in failure for check in result.checks for failure in check.failures)


def test_pdb_only_f8_ablation_mismatch_fails_overall():
    result = evaluate_negative_controls(*_reports(ablation_tier="B"))
    assert not result.passed
    assert result.ablation_f8_tier == "B"


def test_non_bromodomain_reference_in_positive_support_fails_with_observed_route():
    baseline, ablation = _reports()
    b8 = next(row for row in baseline.assessments if row.hit == "Plate 2 B8")
    b8.tier.evidence_refs = (
        *b8.tier.evidence_refs, _ref("pdb_id", "NONBRD/LIG/A"),
    )
    result = evaluate_negative_controls(baseline, ablation)
    check = next(row for row in result.checks if row.hit == "Plate 2 B8")
    assert not result.passed and not check.passed
    assert any(
        "Plate 2 B8" in failure and "observed_tier=D" in failure
        and "pdb_id:NONBRD/LIG/A" in failure
        for failure in check.failures
    )


def test_reported_bromodomain_entry_on_d_control_fails_with_observed_entry():
    baseline, ablation = _reports()
    f6 = next(row for row in baseline.assessments if row.hit == "Plate 4 F6")
    f6.structure.bromodomain_entries = ("5R4Z/GWA/A",)
    result = evaluate_negative_controls(baseline, ablation)
    check = next(row for row in result.checks if row.hit == "Plate 4 F6")
    assert not result.passed and not check.passed
    assert check.failures == (
        "Plate 4 F6: observed_bromodomain_entries=['5R4Z/GWA/A']",
    )
