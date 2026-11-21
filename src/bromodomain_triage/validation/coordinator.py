"""End-to-end offline baseline, 5R4Z holdout, calibration, and control coordinator."""
from __future__ import annotations

from pathlib import Path

from bromodomain_triage.orchestration.persistence import sha256_file
from bromodomain_triage.orchestration.runner import CanonicalInputPaths

from .calibration import report_calibration
from .comparisons import compare_atad2, compare_conclusions
from .controls import (
    evaluate_negative_controls,
    evaluate_regression,
    load_regression_fixture,
    pins_from_report,
    run_pdb_only_ablation,
)
from .execution import (
    FIVE_R4Z_SELECTOR,
    HoldoutError,
    assert_committed_unchanged,
    committed_hashes,
    execute_canonical_stage,
    failed_execution_lineage,
    prepare_holdout,
    run_baseline,
    run_holdout,
)
from .models import ConclusionReport, EvidenceSelector
from .result import WrittenValidation, write_validation_result

DEFAULT_REGRESSION_FIXTURE = (
    Path(__file__).resolve().parents[3] / "data" / "validation" / "eight_hit_tiers.json"
)


class ValidationExecutionError(RuntimeError):
    """A required real stage cannot produce a truthful validation document."""


def run_validation(
    *, run_root: str | Path, output_root: str | Path,
    paths: CanonicalInputPaths = CanonicalInputPaths(),
    selector: EvidenceSelector = FIVE_R4Z_SELECTOR,
    regression_fixture_path: str | Path = DEFAULT_REGRESSION_FIXTURE,
) -> WrittenValidation:
    """Run canonical validation with fixed two-worker, zero-feedback, deny-egress policy."""
    run_root = Path(run_root)
    output_root = Path(output_root)
    if run_root.exists() or output_root.exists():
        raise ValidationExecutionError("validation run and output roots must be new, unique directories")
    run_root.mkdir(parents=True)
    fixture_path = Path(regression_fixture_path)
    fixture_hash = sha256_file(fixture_path)
    before = committed_hashes(paths)
    try:
        baseline = run_baseline(
            paths, run_parent=run_root / "orchestrated",
            output_root=run_root / "reports" / "baseline", run_id="baseline",
        )
        ablation = run_pdb_only_ablation(
            baseline, output_root=run_root / "reports" / "ablation",
        )
        regression = evaluate_regression(
            pins_from_report(baseline.result.report), load_regression_fixture(fixture_path),
        )
        negative_controls = evaluate_negative_controls(baseline.result.report, ablation.report)
        calibration = report_calibration(paths.homology_dir)
        preparation = prepare_holdout(
            baseline, private_root=run_root / "private-holdout", selector=selector,
        )
        holdout = None
        try:
            holdout = run_holdout(
                preparation, run_parent=run_root / "orchestrated",
                output_root=run_root / "reports" / "holdout", run_id="holdout",
            )
            holdout_lineage = holdout.lineage
            comparisons = compare_conclusions(
                baseline.result.report, holdout.result.report, selector,
            )
            atad2 = compare_atad2(comparisons)
        except Exception as exc:
            # Inference, citation, and leakage failures remain infrastructure
            # states. No missing ATAD2 route is inferred from this branch.
            holdout_lineage = failed_execution_lineage(
                "holdout", input_hashes=preparation.source_hashes, error=exc,
            )
            comparisons = compare_conclusions(
                baseline.result.report, None, selector, holdout_execution_failed=True,
            )
            atad2 = compare_atad2(comparisons, execution_failed=True)
        conclusions = ConclusionReport(
            selector=selector, comparisons=comparisons, atad2=atad2,
        )
        written = write_validation_result(
            output_root=output_root, baseline=baseline, holdout=holdout,
            holdout_lineage=holdout_lineage, ablation=ablation,
            conclusions=conclusions, calibration=calibration, regression=regression,
            regression_fixture_path=fixture_path, negative_controls=negative_controls,
        )
        assert_committed_unchanged(before, paths)
        if sha256_file(fixture_path) != fixture_hash:
            raise HoldoutError("committed regression fixture changed during validation")
        return written
    except Exception as exc:
        if isinstance(exc, (ValidationExecutionError, HoldoutError)):
            raise
        raise ValidationExecutionError(
            f"required validation stage failed before a truthful result could be composed: {type(exc).__name__}"
        ) from exc
    finally:
        # This check is deliberately independent of scientific outcome and CLI
        # exit status; a failed holdout must not hide committed-data mutation.
        assert_committed_unchanged(before, paths)
        if sha256_file(fixture_path) != fixture_hash:
            raise HoldoutError("committed regression fixture changed during validation")


__all__ = ["DEFAULT_REGRESSION_FIXTURE", "ValidationExecutionError", "run_validation"]
