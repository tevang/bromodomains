"""Offline full replay → assessment → citation-gated triage deliverables."""

from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemotypes.matches import (
    DEFAULT_LEDGER_PATH,
    DEFAULT_REGISTRY_PATH,
    replay_stores_into_ledger,
)
from bromodomain_triage.ingest import run_id_for_batch
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.triage.assessments import (
    TriageReport,
    assemble_report,
    build_assessments,
)
from bromodomain_triage.triage.render import write_report
from bromodomain_triage.triage.strength import (
    BATCH_ID,
    ingest_disclosed_hit_extract,
)

REPO_ROOT = Path(__file__).resolve().parents[3]
CSV_PATH = REPO_ROOT / "data" / "triage" / "hit_triage_report.csv"
DOSSIER_PATH = REPO_ROOT / "data" / "triage" / "hit_triage_dossier.md"


def build_triage_report(
    ledger: Ledger, *, allowed_sets=("pdb", "chembl")
) -> TriageReport:
    return assemble_report(
        build_assessments(ledger, allowed_sets=allowed_sets), allowed_sets=allowed_sets
    )


def _prepare_and_write(
    ledger_path: Path,
    registry_path: Path,
    *,
    replay: bool,
    csv_path: Path,
    dossier_path: Path,
) -> TriageReport:
    init_ledger(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        if replay:
            replay_stores_into_ledger(ledger, registry)
        run_id = run_id_for_batch(BATCH_ID)
        if not ledger.query({"run_id": run_id}, include_superseded=True):
            ingest_disclosed_hit_extract(ledger, registry)
        report = build_triage_report(ledger)
        write_report(report, ledger, csv_path, dossier_path)
        return report


def run_triage_report(
    *,
    ledger_path: str | Path | None = None,
    registry_path: str | Path | None = None,
    replay_stores: bool = True,
    csv_path: str | Path = CSV_PATH,
    dossier_path: str | Path = DOSSIER_PATH,
) -> TriageReport:
    """Run deterministic offline triage; default to a fresh full-store replay.

    ``replay_stores=False`` explicitly reuses an already fresh local replay (for
    acceptance reruns); the sanctioned screen extract is still ingested exactly
    once if absent. No branch performs network I/O or mutates a committed store.
    """

    if replay_stores:
        if ledger_path is not None or registry_path is not None:
            raise ValueError("fresh replay uses its own temporary ledger and registry")
        root = REPO_ROOT / "data" / "triage"
        root.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".report-replay-", dir=root) as directory:
            temporary = Path(directory)
            return _prepare_and_write(
                temporary / "ledger.sqlite",
                temporary / "compounds.sqlite",
                replay=True,
                csv_path=Path(csv_path),
                dossier_path=Path(dossier_path),
            )
    return _prepare_and_write(
        Path(ledger_path or DEFAULT_LEDGER_PATH),
        Path(registry_path or DEFAULT_REGISTRY_PATH),
        replay=False,
        csv_path=Path(csv_path),
        dossier_path=Path(dossier_path),
    )


def main() -> int:
    report = run_triage_report()
    print(f"wrote {CSV_PATH} and {DOSSIER_PATH}; hits={len(report.assessments)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
