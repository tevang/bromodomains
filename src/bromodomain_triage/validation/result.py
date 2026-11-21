"""Deterministic artifact binding, overall gates, and human-readable reporting."""
from __future__ import annotations

import json
import shutil
from dataclasses import dataclass
from pathlib import Path

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.persistence import atomic_write_bytes, sha256_file

from .execution import CanonicalValidationRun
from .models import (
    ArtifactBinding,
    CalibrationReport,
    ConclusionReport,
    ExecutionLineage,
    NegativeControlResult,
    RegressionResult,
    ValidationDocument,
    ValidationGate,
    ValidationResult,
    RegressionFixture,
)


class ArtifactIntegrityError(ValueError):
    """A reported lineage or file hash does not match the artifacts on disk."""


@dataclass(frozen=True)
class WrittenValidation:
    result: ValidationResult
    result_path: Path
    summary_path: Path
    result_sha256: str
    summary_sha256: str


def _write_model(model: ValidationDocument, path: Path) -> None:
    model.write_json(path)


def _binding(stage: str, root: Path, names: list[str]) -> ArtifactBinding:
    return ArtifactBinding(
        stage=stage,
        artifact_hashes={name: sha256_file(root / name) for name in names},
    )


def compose_result(
    *, baseline: ExecutionLineage, holdout: ExecutionLineage,
    ablation: ExecutionLineage, conclusions: ConclusionReport,
    calibration: CalibrationReport, regression: RegressionResult,
    negative_controls: NegativeControlResult, artifacts: tuple[ArtifactBinding, ...],
) -> ValidationResult:
    """Compose gates from completed sections; ATAD2 direction is not a gate value."""
    if holdout.status == "completed" and conclusions.atad2.status == "not_assessable_execution_failure":
        raise ContractError("completed holdout has an execution-failure ATAD2 classification")
    if holdout.status == "failed" and conclusions.atad2.status != "not_assessable_execution_failure":
        raise ContractError("failed holdout cannot receive a scientific ATAD2 classification")
    gates = (
        ValidationGate(
            name="baseline_regression",
            passed=baseline.status == "completed" and regression.passed,
            reason=(
                f"baseline={baseline.status}; regression_findings={len(regression.findings)}"
            ),
        ),
        ValidationGate(
            name="held_out_execution", passed=holdout.status == "completed",
            reason=f"holdout={holdout.status}; failure={holdout.failure_reason or 'none'}",
        ),
        ValidationGate(
            name="atad2_comparison",
            passed=conclusions.atad2.status != "not_assessable_execution_failure",
            reason=f"observed_status={conclusions.atad2.status}; no direction is preferred",
        ),
        ValidationGate(
            name="negative_controls",
            passed=negative_controls.passed and ablation.status == "completed",
            reason=f"ablation={ablation.status}; F8={negative_controls.ablation_f8_tier}",
        ),
        ValidationGate(
            name="report_integrity", passed=calibration.status != "failed",
            reason=f"calibration={calibration.status}; artifact bindings are hash checked",
        ),
    )
    return ValidationResult(
        selector=conclusions.selector, baseline=baseline, holdout=holdout,
        ablation=ablation, conclusions=conclusions.comparisons, atad2=conclusions.atad2,
        calibration=calibration, regression=regression, negative_controls=negative_controls,
        artifacts=artifacts, gates=gates, passed=all(gate.passed for gate in gates),
    )


def _bound_document(root: Path, name: str, model: type[ValidationDocument]) -> ValidationDocument:
    try:
        payload = json.loads((root / name).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ArtifactIntegrityError(f"bound document is absent or malformed: {name}") from exc
    return model.from_dict(payload)


def verify_result_artifacts(result: ValidationResult, output_root: str | Path) -> None:
    """Verify required bound files and their equality with the embedded sections."""
    root = Path(output_root)
    expected_names = {
        "baseline": {"baseline/lineage.json", "baseline/report.csv", "baseline/report.md"},
        "holdout": {"holdout/lineage.json", "holdout/conclusions.json"},
        "ablation": {"ablation/lineage.json", "ablation/report.csv", "ablation/report.md", "ablation/matches.jsonl"},
        "calibration": {"calibration/calibration.json"},
        "regression": {"regression/regression.json", "regression/fixture.json"},
        "negative_controls": {"negative_controls/negative_controls.json"},
    }
    if result.holdout.status == "completed":
        expected_names["holdout"] |= {"holdout/report.csv", "holdout/report.md"}
    bindings = {binding.stage: binding for binding in result.artifacts}
    for stage, required in expected_names.items():
        if set(bindings[stage].artifact_hashes) != required:
            raise ArtifactIntegrityError(f"{stage} artifact bindings omit or add required real artifacts")
    seen = set()
    for binding in result.artifacts:
        for name, expected in binding.artifact_hashes.items():
            path = root / name
            resolved = path.resolve()
            try:
                resolved.relative_to(root.resolve())
            except ValueError as exc:
                raise ArtifactIntegrityError(f"artifact binding escapes output root: {name}") from exc
            if name in seen or path.is_symlink() or not path.is_file():
                raise ArtifactIntegrityError(f"required artifact is duplicated, unsafe, or missing: {name}")
            seen.add(name)
            observed = sha256_file(path)
            if observed != expected:
                raise ArtifactIntegrityError(
                    f"artifact hash contradiction for {binding.stage}/{name}: expected={expected}, observed={observed}"
                )
    section_documents = (
        ("baseline/lineage.json", ExecutionLineage, result.baseline),
        ("holdout/lineage.json", ExecutionLineage, result.holdout),
        ("ablation/lineage.json", ExecutionLineage, result.ablation),
        (
            "holdout/conclusions.json", ConclusionReport,
            ConclusionReport(selector=result.selector, comparisons=result.conclusions, atad2=result.atad2),
        ),
        ("calibration/calibration.json", CalibrationReport, result.calibration),
        ("regression/regression.json", RegressionResult, result.regression),
        ("negative_controls/negative_controls.json", NegativeControlResult, result.negative_controls),
    )
    for name, model, expected in section_documents:
        if _bound_document(root, name, model) != expected:
            raise ArtifactIntegrityError(f"embedded result section contradicts its bound artifact: {name}")
    fixture = _bound_document(root, "regression/fixture.json", RegressionFixture)
    if fixture.fingerprint != result.regression.fixture_fingerprint:
        raise ArtifactIntegrityError("regression result fingerprint contradicts its bound fixture")


def write_validation_result(
    *, output_root: str | Path, baseline: CanonicalValidationRun,
    holdout: CanonicalValidationRun | None, holdout_lineage: ExecutionLineage,
    ablation, conclusions: ConclusionReport, calibration: CalibrationReport,
    regression: RegressionResult, regression_fixture_path: str | Path,
    negative_controls: NegativeControlResult,
) -> WrittenValidation:
    """Persist real section artifacts first, then bind and render the result."""
    root = Path(output_root)
    root.mkdir(parents=True, exist_ok=False)
    _write_model(baseline.lineage, root / "baseline" / "lineage.json")
    _write_model(holdout_lineage, root / "holdout" / "lineage.json")
    _write_model(ablation.lineage, root / "ablation" / "lineage.json")
    _write_model(conclusions, root / "holdout" / "conclusions.json")
    _write_model(calibration, root / "calibration" / "calibration.json")
    _write_model(regression, root / "regression" / "regression.json")
    fixture_destination = root / "regression" / "fixture.json"
    fixture_destination.parent.mkdir(parents=True, exist_ok=True)
    fixture_bytes = Path(regression_fixture_path).read_bytes()
    from bromodomain_triage.orchestration.persistence import atomic_write_bytes as _atomic
    _atomic(fixture_destination, fixture_bytes, mode=0o644)
    _write_model(negative_controls, root / "negative_controls" / "negative_controls.json")

    for name in ("validation_report.csv", "validation_dossier.md"):
        if name not in baseline.lineage.artifact_hashes:
            raise ArtifactIntegrityError(f"baseline lineage lacks {name}")
    baseline_names = ["baseline/lineage.json"]
    for actual, expected_hash, destination in (
        (baseline.result.csv_path, baseline.lineage.artifact_hashes["validation_report.csv"], "baseline/report.csv"),
        (baseline.result.dossier_path, baseline.lineage.artifact_hashes["validation_dossier.md"], "baseline/report.md"),
    ):
        if not actual.is_file() or sha256_file(actual) != expected_hash:
            raise ArtifactIntegrityError("baseline report differs from its completed execution lineage")
        bound = root / destination
        bound.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(actual, bound)
        baseline_names.append(destination)
    # Holdout failed runs have no caller-facing report to bind; their failed
    # lineage and not-assessable comparison remain real, explicit artifacts.
    holdout_names = ["holdout/lineage.json", "holdout/conclusions.json"]
    if holdout_lineage.status == "completed":
        if holdout is not None:
            for key, actual, destination in (
                ("validation_report.csv", holdout.result.csv_path, "holdout/report.csv"),
                ("validation_dossier.md", holdout.result.dossier_path, "holdout/report.md"),
            ):
                if not actual.is_file() or sha256_file(actual) != holdout_lineage.artifact_hashes.get(key):
                    raise ArtifactIntegrityError("holdout report differs from its execution lineage")
                bound = root / destination
                bound.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(actual, bound)
                holdout_names.append(destination)
        else:
            raise ArtifactIntegrityError("completed holdout lacks rendered real reports")
    for key, actual, destination in (
        ("ablation.csv", ablation.csv_path, "ablation/report.csv"),
        ("ablation.md", ablation.dossier_path, "ablation/report.md"),
        ("chemotype_matches.jsonl", ablation.match_path, "ablation/matches.jsonl"),
    ):
        if not actual.is_file() or sha256_file(actual) != ablation.lineage.artifact_hashes.get(key):
            raise ArtifactIntegrityError("ablation report differs from its execution lineage")
        bound = root / destination
        bound.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(actual, bound)
    artifacts = (
        _binding("baseline", root, baseline_names),
        _binding("holdout", root, holdout_names),
        _binding("ablation", root, [
            "ablation/lineage.json", "ablation/report.csv", "ablation/report.md",
            "ablation/matches.jsonl",
        ]),
        _binding("calibration", root, ["calibration/calibration.json"]),
        _binding("regression", root, ["regression/regression.json", "regression/fixture.json"]),
        _binding("negative_controls", root, ["negative_controls/negative_controls.json"]),
    )
    result = compose_result(
        baseline=baseline.lineage, holdout=holdout_lineage, ablation=ablation.lineage,
        conclusions=conclusions, calibration=calibration, regression=regression,
        negative_controls=negative_controls, artifacts=artifacts,
    )
    verify_result_artifacts(result, root)
    result_path = root / "result.json"
    result.write_json(result_path)
    result_sha = sha256_file(result_path)
    summary = render_summary(result, result_sha256=result_sha)
    summary_path = root / "summary.md"
    atomic_write_bytes(summary_path, summary.encode("utf-8"), mode=0o644)
    summary_sha = sha256_file(summary_path)
    (root / "summary.sha256").write_text(f"{summary_sha}  summary.md\n", encoding="ascii")
    return WrittenValidation(result, result_path, summary_path, result_sha, summary_sha)


def read_validation_result(output_root: str | Path, *, verify: bool = True) -> ValidationResult:
    root = Path(output_root)
    try:
        document = json.loads((root / "result.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ArtifactIntegrityError("validation result is absent or malformed") from exc
    result = ValidationResult.from_dict(document)
    if verify:
        verify_result_artifacts(result, root)
        summary = root / "summary.md"
        sidecar = root / "summary.sha256"
        if not summary.is_file() or not sidecar.is_file() or sidecar.read_text(encoding="ascii") != f"{sha256_file(summary)}  summary.md\n":
            raise ArtifactIntegrityError("validation summary hash is missing or contradictory")
        if f"Result JSON SHA-256: `{sha256_file(root / 'result.json')}`" not in summary.read_text(encoding="utf-8"):
            raise ArtifactIntegrityError("validation summary does not bind the actual result JSON")
    return result


def render_summary(result: ValidationResult, *, result_sha256: str) -> str:
    if not isinstance(result_sha256, str) or len(result_sha256) != 64:
        raise ValueError("summary requires the actual result SHA-256")
    lines = [
        "# Offline validation result", "",
        f"- Overall gate result: **{'PASS' if result.passed else 'FAIL'}**",
        f"- Result JSON SHA-256: `{result_sha256}`",
        f"- Held-out evidence: `{result.selector.provenance_kind}:{result.selector.provenance_ref}`",
        f"- Scientific ATAD2 outcome: **{result.atad2.status}** (neither direction is preferred)",
        f"- ATAD2 surviving routes: {len(result.atad2.surviving_conclusion_ids)} "
        f"(exact subject={len(result.atad2.exact_subject_conclusion_ids)}, "
        f"analogue/context={len(result.atad2.analogue_conclusion_ids)})",
        f"- Calibration: **{result.calibration.status}** — {result.calibration.reason}",
        f"- Baseline regression: {'PASS' if result.regression.passed else 'FAIL'}; "
        f"findings={len(result.regression.findings)}",
        f"- Negative controls: {'PASS' if result.negative_controls.passed else 'FAIL'}; "
        f"PDB-only Plate 5 F8 observed tier={result.negative_controls.ablation_f8_tier}", "",
        "## Independent gates", "",
    ]
    lines.extend(f"- {gate.name}: **{'PASS' if gate.passed else 'FAIL'}** — {gate.reason}" for gate in result.gates)
    lines.extend(["", "## Conclusion outcomes", ""])
    counts = {}
    for row in result.conclusions:
        counts[row.outcome] = counts.get(row.outcome, 0) + 1
    lines.extend(f"- {name}: {counts.get(name, 0)}" for name in (
        "independently_reproduced", "single_record_retrieval",
        "lost_multiroute_or_threshold_dependent", "new_holdout_only",
        "not_assessable_execution_failure",
    ))
    if result.regression.findings:
        lines.extend(["", "## Regression findings", ""])
        for finding in result.regression.findings:
            lines.append(
                f"- {finding.hit}: {finding.code}; expected rank/tier="
                f"{finding.expected_rank}/{finding.expected_tier}; observed="
                f"{finding.observed_rank}/{finding.observed_tier}; {finding.reason}"
            )
    lines.extend(["", "## Artifact bindings", ""])
    for binding in result.artifacts:
        lines.append(f"- `{binding.stage}`")
        for name, digest in sorted(binding.artifact_hashes.items()):
            lines.append(f"  - `{name}`: `{digest}`")
    lines.extend([
        "", "All execution was local and egress-denied. Public artifacts contain stable evidence identities,",
        "not run-local row UUIDs, absolute paths, or query-side structures.", "",
    ])
    return "\n".join(lines)


__all__ = [
    "ArtifactIntegrityError", "WrittenValidation", "compose_result", "read_validation_result",
    "render_summary", "verify_result_artifacts", "write_validation_result",
]
