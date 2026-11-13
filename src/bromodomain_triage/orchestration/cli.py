"""Additive command for canonical offline orchestration and validated resume."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Sequence

from .models import DomainGroupMap, POLICY_DEFAULT, POLICY_MANUAL_ONLY
from .runner import (
    CanonicalInputPaths,
    DEFAULT_RUN_ROOT,
    make_canonical_spec,
    run_orchestrated,
)


def _nonnegative(value: str) -> int:
    parsed = int(value)
    if parsed < 0:
        raise argparse.ArgumentTypeError("iteration caps must be non-negative")
    return parsed


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="bromodomain-triage-orchestrate",
        description=(
            "Run the committed eight-hit offline orchestration. Resume requires "
            "the identical run ID and immutable configuration."
        ),
    )
    parser.add_argument("--run-id", required=True, help="stable parent run identity")
    parser.add_argument(
        "--store-root", type=Path, default=DEFAULT_RUN_ROOT,
        help=f"local run-state parent (default: {DEFAULT_RUN_ROOT})",
    )
    parser.add_argument("--csv", type=Path, help="final report.csv destination")
    parser.add_argument("--dossier", type=Path, help="final dossier.md destination")
    parser.add_argument(
        "--workers", type=int, choices=range(1, 5), default=2,
        help="native worker limit, 1 through 4 (default: 2)",
    )
    parser.add_argument("--requery-cap", type=_nonnegative, default=2)
    parser.add_argument("--inference-rerun-cap", type=_nonnegative, default=2)
    parser.add_argument(
        "--conflict-policy", choices=(POLICY_DEFAULT, POLICY_MANUAL_ONLY),
        default=POLICY_DEFAULT,
    )
    parser.add_argument(
        "--domain-group-map", type=Path,
        help="versioned curated DomainGroupMap JSON (default: canonical unmapped map)",
    )
    parser.add_argument(
        "--allow-external-egress", action="store_true",
        help=(
            "record explicit authorization required by nonpublic live adapters; "
            "the canonical cached run itself never invokes transport"
        ),
    )
    parser.add_argument(
        "--resume", action="store_true",
        help="validate and resume the existing run without duplicating writes/requests",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    group_map = None
    if args.domain_group_map is not None:
        document = json.loads(args.domain_group_map.read_text(encoding="utf-8"))
        group_map = DomainGroupMap.from_dict(document)
    paths = CanonicalInputPaths()
    spec = make_canonical_spec(
        paths,
        worker_cap=args.workers,
        requery_cap=args.requery_cap,
        inference_rerun_cap=args.inference_rerun_cap,
        conflict_policy=args.conflict_policy,
        domain_group_map=group_map,
        allow_external_egress=args.allow_external_egress,
        run_id=args.run_id,
    )
    run_root = args.store_root / spec.run_id
    result = run_orchestrated(
        spec,
        paths,
        store_root=args.store_root,
        csv_path=args.csv or run_root / "outputs" / "hit_triage_report.csv",
        dossier_path=args.dossier or run_root / "outputs" / "hit_triage_dossier.md",
        resume=args.resume,
    )
    summary = {
        "run_id": result.manifest.run_id,
        "status": result.manifest.status,
        "logical_fingerprint": result.manifest.logical_fingerprint,
        "final_snapshot_id": result.final_snapshot_id,
        "manifest": str(run_root / "manifest.json"),
        "trace": str(run_root / "events.jsonl"),
        "evaluation": str(run_root / "evaluation.json"),
        "csv": str(result.csv_path),
        "dossier": str(result.dossier_path),
    }
    print(json.dumps(summary, sort_keys=True))
    return 0 if result.manifest.status == "completed" else 2


if __name__ == "__main__":  # pragma: no cover - exercised through the installed script
    raise SystemExit(main())


__all__ = ["build_parser", "main"]
