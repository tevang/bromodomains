from __future__ import annotations

from dataclasses import replace

import pytest

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.validation.execution import FIVE_R4Z_SELECTOR
from bromodomain_triage.validation.models import (
    ArtifactBinding, Atad2Comparison, CalibrationReport, ConclusionComparison,
    ConclusionIdentity, EvidenceKey, ExecutionLineage, NegativeControlCheck,
    NegativeControlResult, RegressionResult, ValidationGate, ValidationResult,
)

SHA = "0" * 64
OTHER_SHA = "1" * 64
PHASES = ("acquisition", "curation", "inference", "feedback", "assessment", "citation_resolution")


def _key(**changes):
    values = FIVE_R4Z_SELECTOR.as_dict()
    values.update(changes)
    return EvidenceKey(**values)


def _lineage(stage="baseline"):
    return ExecutionLineage(
        stage=stage, status="completed", completed_phases=(
            ("assessment", "citation_resolution") if stage == "ablation" else PHASES
        ), input_hashes={"inputs.json": SHA},
        artifact_hashes={"report.json": OTHER_SHA}, snapshot_id=SHA,
    )


def _association(outcome="independently_reproduced", *, holdout=True):
    identity = ConclusionIdentity(
        conclusion_id="target_association:stable-test-route", conclusion_kind="target_association",
        hit="Plate 4 B5", claim_kind="motifs",
        subject_compound_id=FIVE_R4Z_SELECTOR.compound_id,
        route_kind="exact_subject", evidence_compound_id=FIVE_R4Z_SELECTOR.compound_id,
        target_domain_id=FIVE_R4Z_SELECTOR.target_domain_id,
    )
    other = _key(provenance_ref="4A9J/TYL/B")
    return ConclusionComparison(
        identity=identity, baseline_present=True, holdout_present=holdout,
        outcome=outcome, baseline_evidence_keys=(_key(), other),
        surviving_evidence_keys=(other,) if holdout else (),
    )


def _result():
    association = _association()
    atad2 = Atad2Comparison(
        hit="Plate 4 B5", target_domain_id=FIVE_R4Z_SELECTOR.target_domain_id,
        status="survives_via_other_evidence",
        baseline_conclusion_ids=(association.identity.conclusion_id,),
        surviving_conclusion_ids=(association.identity.conclusion_id,),
        exact_subject_conclusion_ids=(association.identity.conclusion_id,),
    )
    gates = tuple(ValidationGate(name=name, passed=True, reason="checked") for name in (
        "baseline_regression", "held_out_execution", "atad2_comparison",
        "negative_controls", "report_integrity",
    ))
    return ValidationResult(
        selector=FIVE_R4Z_SELECTOR, baseline=_lineage("baseline"),
        holdout=replace(_lineage("holdout"), snapshot_id=OTHER_SHA), ablation=_lineage("ablation"),
        conclusions=(association,), atad2=atad2,
        calibration=CalibrationReport(
            status="awaiting_paired_screen", reason="no real paired observations",
            input_hashes={"calibration_status.json": SHA},
        ),
        regression=RegressionResult(fixture_fingerprint=SHA),
        negative_controls=NegativeControlResult(
            checks=tuple(NegativeControlCheck(hit=hit, observed_tier=tier) for hit, tier in (
                ("Plate 2 B8", "D"), ("Plate 4 F6", "D"), ("Plate 5 F8", "B"),
            )), ablation_f8_tier="C",
        ),
        artifacts=tuple(ArtifactBinding(stage=stage, artifact_hashes={"artifact.json": SHA}) for stage in (
            "baseline", "holdout", "ablation", "calibration", "regression", "negative_controls",
        )), gates=gates,
    )


def test_selector_and_documents_round_trip_strictly_with_canonical_finite_json():
    selector = FIVE_R4Z_SELECTOR
    restored = type(selector).from_dict(selector.to_dict())
    assert restored == selector
    assert restored.canonical_json() == selector.canonical_json()
    assert restored.fingerprint == selector.fingerprint
    with pytest.raises(ContractError, match="unknown field"):
        type(selector).from_dict({**selector.to_dict(), "unexpected": "value"})


@pytest.mark.parametrize("field,value", [
    ("compound_id", "not-an-inchikey"), ("target_domain_id", "Q6PL18"),
    ("provenance_ref", "/absolute/local/evidence"),
])
def test_malformed_evidence_identities_fail_closed(field, value):
    values = FIVE_R4Z_SELECTOR.as_dict()
    values[field] = value
    with pytest.raises(ContractError):
        EvidenceKey(**values)


def test_structure_bearing_artifact_identities_and_environment_conclusion_ids_are_rejected():
    with pytest.raises(Exception, match="prohibited payload key"):
        ArtifactBinding(stage="baseline", artifact_hashes={"query_structure": SHA})
    for conclusion_id in ("/private/run/conclusion", "route-123e4567-e89b-12d3-a456-426614174000"):
        with pytest.raises(ContractError):
            ConclusionIdentity(
                conclusion_id=conclusion_id, conclusion_kind="tier", hit="Plate 4 B5",
                claim_kind="tier", subject_compound_id=FIVE_R4Z_SELECTOR.compound_id,
                route_kind="not_applicable",
            )


def test_real_lineage_requires_acquisition_all_inference_assessment_and_citation_gate():
    with pytest.raises(ContractError, match="lacks required real phases"):
        ExecutionLineage(
            stage="baseline", status="completed", completed_phases=("assessment",),
            input_hashes={"inputs.json": SHA}, artifact_hashes={"report.json": SHA}, snapshot_id=SHA,
        )
    with pytest.raises(ContractError):
        replace(_lineage("ablation"), completed_phases=())
    with pytest.raises(ContractError, match="snapshot_id"):
        replace(_lineage("ablation"), snapshot_id="")
    failed = ExecutionLineage(
        stage="holdout", status="failed", completed_phases=(),
        input_hashes={"inputs.json": SHA}, artifact_hashes={}, failure_reason="worker failed",
    )
    assert failed.status == "failed"


def test_conclusion_contract_rejects_contradictory_outcomes():
    independent = _association()
    with pytest.raises(ContractError):
        replace(independent, outcome="new_holdout_only")
    with pytest.raises(ContractError):
        replace(independent, holdout_present=False)
    with pytest.raises(ContractError):
        replace(independent, surviving_evidence_keys=())


def test_overall_gate_and_scientific_status_contradictions_fail():
    result = _result()
    assert result.passed
    gates = tuple(replace(gate, passed=False) if gate.name == "held_out_execution" else gate for gate in result.gates)
    with pytest.raises(ContractError, match="contradictory held_out_execution"):
        replace(result, gates=gates, passed=False)
    with pytest.raises(ContractError, match="completed holdout"):
        replace(result, atad2=replace(result.atad2, status="not_assessable_execution_failure",
                                      surviving_conclusion_ids=(), exact_subject_conclusion_ids=()))
