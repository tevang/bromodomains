from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest

from bromodomain_triage.orchestration.persistence import sha256_file
from bromodomain_triage.orchestration.runner import CanonicalInputPaths
from bromodomain_triage.validation.controls import load_regression_fixture
from bromodomain_triage.validation.execution import CanonicalValidationRun
from bromodomain_triage.validation.models import (
    ConclusionReport,
    ExecutionLineage,
    RegressionResult,
)
from bromodomain_triage.validation.result import (
    ArtifactIntegrityError,
    compose_result,
    read_validation_result,
    render_summary,
    write_validation_result,
)
from tests.test_validation_models import PHASES, SHA, _association, _lineage, _result


def _run(stage, root, lineage):
    csv_path = root / f"{stage}-source.csv"
    dossier_path = root / f"{stage}-source.md"
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    csv_path.write_text(f"{stage},report\n", encoding="utf-8")
    dossier_path.write_text(f"{stage} report\n", encoding="utf-8")
    lineage = replace(lineage, artifact_hashes={
        "validation_report.csv": sha256_file(csv_path),
        "validation_dossier.md": sha256_file(dossier_path),
    })
    result = SimpleNamespace(csv_path=csv_path, dossier_path=dossier_path)
    return CanonicalValidationRun(
        stage=stage, result=result, lineage=lineage, paths=CanonicalInputPaths(),
        run_root=root / "run-root" / stage, input_root=root / "inputs",
    )


def _sections(tmp_path):
    prototype = _result()
    baseline = _run("baseline", tmp_path, prototype.baseline)
    holdout = _run("holdout", tmp_path, replace(prototype.holdout, snapshot_id="b" * 64))
    ablation_csv = tmp_path / "ablation-source.csv"
    ablation_md = tmp_path / "ablation-source.md"
    ablation_matches = tmp_path / "ablation-matches.jsonl"
    ablation_csv.write_text("ablation,report\n", encoding="utf-8")
    ablation_md.write_text("ablation report\n", encoding="utf-8")
    ablation_matches.write_text('{"examined":"chemotype-match"}\n', encoding="utf-8")
    ablation = SimpleNamespace(
        report=SimpleNamespace(), csv_path=ablation_csv, dossier_path=ablation_md,
        match_path=ablation_matches,
        lineage=replace(prototype.ablation, snapshot_id=prototype.baseline.snapshot_id, artifact_hashes={
            "ablation.csv": sha256_file(ablation_csv), "ablation.md": sha256_file(ablation_md),
            "chemotype_matches.jsonl": sha256_file(ablation_matches),
        }),
    )
    conclusions = ConclusionReport(
        selector=prototype.selector, comparisons=prototype.conclusions, atad2=prototype.atad2,
    )
    fixture = load_regression_fixture("data/validation/eight_hit_tiers.json")
    regression = replace(prototype.regression, fixture_fingerprint=fixture.fingerprint)
    return dict(
        baseline=baseline, holdout=holdout, holdout_lineage=holdout.lineage,
        ablation=ablation, conclusions=conclusions, calibration=prototype.calibration,
        regression=regression, regression_fixture_path="data/validation/eight_hit_tiers.json",
        negative_controls=prototype.negative_controls,
    )


def _write(tmp_path, sections=None):
    return write_validation_result(output_root=tmp_path / "output", **(sections or _sections(tmp_path)))


def test_actual_reports_are_copied_and_all_result_summary_hashes_verify(tmp_path):
    written = _write(tmp_path)
    restored = read_validation_result(tmp_path / "output")
    assert restored == written.result
    assert (tmp_path / "output" / "baseline" / "report.csv").read_bytes() == b"baseline,report\n"
    assert written.result_sha256 == sha256_file(written.result_path)
    assert written.summary_sha256 == sha256_file(written.summary_path)
    assert f"Result JSON SHA-256: `{written.result_sha256}`" in written.summary_path.read_text(encoding="utf-8")
    for stage in ("baseline", "holdout", "ablation"):
        binding = next(row for row in written.result.artifacts if row.stage == stage)
        assert {f"{stage}/report.csv", f"{stage}/report.md"}.issubset(binding.artifact_hashes)


def test_ablation_binds_baseline_snapshot_and_examined_match_artifact(tmp_path):
    sections = _sections(tmp_path)
    written = _write(tmp_path, sections)
    result = written.result
    assert result.ablation.snapshot_id == sections["baseline"].lineage.snapshot_id
    binding = next(row for row in result.artifacts if row.stage == "ablation")
    assert binding.artifact_hashes["ablation/matches.jsonl"] == sha256_file(
        sections["ablation"].match_path,
    )
    assert result.ablation.artifact_hashes["chemotype_matches.jsonl"] == binding.artifact_hashes[
        "ablation/matches.jsonl"
    ]
    assert (
        tmp_path / "output" / "ablation" / "matches.jsonl"
    ).read_bytes() == sections["ablation"].match_path.read_bytes()


def test_ablation_match_tampering_and_binding_omission_fail_closed(tmp_path):
    output = _write(tmp_path).result_path.parent
    match = output / "ablation" / "matches.jsonl"
    match.write_text('{"tampered":true}\n', encoding="utf-8")
    with pytest.raises(ArtifactIntegrityError, match="ablation/matches.jsonl"):
        read_validation_result(output)

    output = _write(tmp_path / "omitted").result_path.parent
    document = json.loads((output / "result.json").read_text(encoding="utf-8"))
    binding = next(row for row in document["artifacts"] if row["stage"] == "ablation")
    del binding["artifact_hashes"]["ablation/matches.jsonl"]
    (output / "result.json").write_text(json.dumps(document, sort_keys=True) + "\n", encoding="utf-8")
    with pytest.raises(ArtifactIntegrityError, match="ablation artifact bindings omit or add"):
        read_validation_result(output)


def test_normalized_scientific_and_gate_content_is_byte_stable_across_output_roots(tmp_path):
    first = _write(tmp_path / "first").result
    second = _write(tmp_path / "second").result
    assert first.canonical_json() == second.canonical_json()
    assert render_summary(first, result_sha256=SHA) == render_summary(second, result_sha256=SHA)


def test_awaiting_calibration_and_either_atad2_direction_pass_without_preferring_survival(tmp_path):
    passing = _write(tmp_path / "awaiting").result
    assert passing.calibration.status == "awaiting_paired_screen"
    assert passing.atad2.status == "survives_via_other_evidence" and passing.passed

    sections = _sections(tmp_path / "loss")
    lost = replace(
        sections["conclusions"].comparisons[0], holdout_present=False,
        outcome="lost_multiroute_or_threshold_dependent", surviving_evidence_keys=(),
    )
    atad2 = replace(
        sections["conclusions"].atad2, status="not_reached_without_held_out_row",
        surviving_conclusion_ids=(), exact_subject_conclusion_ids=(), analogue_conclusion_ids=(),
    )
    sections["conclusions"] = ConclusionReport(
        selector=sections["conclusions"].selector, comparisons=(lost,), atad2=atad2,
    )
    loss = _write(tmp_path / "loss", sections).result
    assert loss.atad2.status == "not_reached_without_held_out_row" and loss.passed


def test_failed_holdout_is_an_infrastructure_failure_not_scientific_non_survival(tmp_path):
    sections = _sections(tmp_path)
    failed = ExecutionLineage(
        stage="holdout", status="failed", completed_phases=(),
        input_hashes=sections["holdout_lineage"].input_hashes, artifact_hashes={},
        failure_reason="holdout_execution_failed:CitationError",
    )
    not_assessable = tuple(
        replace(row, holdout_present=False, outcome="not_assessable_execution_failure",
                surviving_evidence_keys=(), holdout_tier=None, holdout_rank=None)
        for row in sections["conclusions"].comparisons
    )
    atad2 = replace(
        sections["conclusions"].atad2, status="not_assessable_execution_failure",
        surviving_conclusion_ids=(), exact_subject_conclusion_ids=(), analogue_conclusion_ids=(),
    )
    sections["conclusions"] = ConclusionReport(
        selector=sections["conclusions"].selector, comparisons=not_assessable, atad2=atad2,
    )
    sections["holdout"] = None
    sections["holdout_lineage"] = failed
    result = _write(tmp_path, sections).result
    assert not result.passed
    assert result.atad2.status == "not_assessable_execution_failure"
    assert all(row.outcome == "not_assessable_execution_failure" for row in result.conclusions)
    assert next(gate for gate in result.gates if gate.name == "held_out_execution").passed is False


def test_summary_requires_actual_result_hash_and_cannot_self_certify(tmp_path):
    result = _result()
    with pytest.raises(ValueError):
        render_summary(result, result_sha256="not-a-result-hash")


def test_file_tampering_fails_closed(tmp_path):
    output = _write(tmp_path).result_path.parent
    target = output / "baseline" / "lineage.json"
    target.write_text(target.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(ArtifactIntegrityError, match="artifact hash contradiction"):
        read_validation_result(output)


def test_embedded_lineage_tampering_contradicts_bound_section_even_when_hashes_are_untouched(tmp_path):
    output = _write(tmp_path).result_path.parent
    document = json.loads((output / "result.json").read_text(encoding="utf-8"))
    document["baseline"]["input_hashes"] = {"inputs.json": "f" * 64}
    (output / "result.json").write_text(json.dumps(document, sort_keys=True) + "\n", encoding="utf-8")
    with pytest.raises(ArtifactIntegrityError, match="embedded result section contradicts"):
        read_validation_result(output)


def test_omitting_a_real_report_from_artifact_bindings_fails_closed(tmp_path):
    output = _write(tmp_path).result_path.parent
    document = json.loads((output / "result.json").read_text(encoding="utf-8"))
    baseline = next(row for row in document["artifacts"] if row["stage"] == "baseline")
    del baseline["artifact_hashes"]["baseline/report.csv"]
    (output / "result.json").write_text(json.dumps(document, sort_keys=True) + "\n", encoding="utf-8")
    with pytest.raises(ArtifactIntegrityError, match="omit or add required real artifacts"):
        read_validation_result(output)


def test_summary_result_hash_contradiction_fails_even_with_a_consistent_sidecar(tmp_path):
    written = _write(tmp_path)
    output = written.result_path.parent
    summary = written.summary_path.read_text(encoding="utf-8").replace(
        written.result_sha256, "0" * 64,
    )
    written.summary_path.write_text(summary, encoding="utf-8")
    (output / "summary.sha256").write_text(
        f"{sha256_file(written.summary_path)}  summary.md\n", encoding="ascii",
    )
    with pytest.raises(ArtifactIntegrityError, match="does not bind the actual result JSON"):
        read_validation_result(output)


def test_compose_rejects_contradictory_execution_and_scientific_states():
    result = _result()
    with pytest.raises(Exception, match="failed holdout cannot receive"):
        compose_result(
            baseline=result.baseline,
            holdout=ExecutionLineage(
                stage="holdout", status="failed", completed_phases=(),
                input_hashes=result.holdout.input_hashes, artifact_hashes={}, failure_reason="worker failed",
            ),
            ablation=result.ablation,
            conclusions=ConclusionReport(
                selector=result.selector, comparisons=result.conclusions, atad2=result.atad2,
            ),
            calibration=result.calibration, regression=result.regression,
            negative_controls=result.negative_controls, artifacts=result.artifacts,
        )
