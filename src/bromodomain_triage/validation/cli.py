"""Console entry point for the offline, canonical 5R4Z validation harness."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .coordinator import DEFAULT_REGRESSION_FIXTURE, ValidationExecutionError, run_validation
from .execution import HoldoutError
from .result import ArtifactIntegrityError


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="bromodomain-triage-validate",
        description=(
            "Run the real offline baseline and isolated 5R4Z holdout, then compare "
            "scientific conclusions and artifact-bound regression/control gates."
        ),
    )
    parser.add_argument("--run-root", type=Path, required=True,
                        help="new private directory for databases, snapshots, and derived run state")
    parser.add_argument("--output-root", type=Path, required=True,
                        help="new directory for canonical result.json and summary.md artifacts")
    parser.add_argument("--regression-fixture", type=Path, default=DEFAULT_REGRESSION_FIXTURE,
                        help="schema-versioned external eight-hit rank/tier pin document")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        written = run_validation(
            run_root=args.run_root, output_root=args.output_root,
            regression_fixture_path=args.regression_fixture,
        )
    except (ValidationExecutionError, HoldoutError, ArtifactIntegrityError, ValueError) as exc:
        print(f"validation infrastructure failure: {exc}", file=sys.stderr)
        return 2
    print(f"wrote {written.result_path} and {written.summary_path}")
    print(f"ATAD2 outcome: {written.result.atad2.status}")
    print(f"validation gates: {'PASS' if written.result.passed else 'FAIL'}")
    return 0 if written.result.passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
