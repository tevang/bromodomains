"""Canonical baseline execution and isolated, exactly censored 5R4Z replay.

The only SQL mutation in this module targets a caller-owned SQLite backup.  The
production :class:`Ledger` remains append-only and no committed input is opened
for writing.
"""
from __future__ import annotations

import json
import shutil
import sqlite3
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Mapping

from bromodomain_triage.chemotypes.census import compile_census, load_census, write_census
from bromodomain_triage.chemotypes.library import load_library
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.orchestration.authority import ReadOnlyLedger
from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.persistence import sha256_file
from bromodomain_triage.orchestration.runner import (
    CanonicalInputPaths,
    OrchestratedTriageResult,
    make_canonical_spec,
    run_orchestrated,
)
from bromodomain_triage.orchestration.snapshot import hash_input_path
from bromodomain_triage.structures.store import compile_store, read_records, write_cache
from bromodomain_triage.triage.pipeline import CSV_PATH, DOSSIER_PATH

from .models import EvidenceKey, EvidenceSelector, ExecutionLineage

FIVE_R4Z_SELECTOR = EvidenceSelector(
    evidence_type="structural_pose",
    provenance_kind="pdb_id",
    provenance_ref="5R4Z/GWA/A",
    compound_id="ZDALGCTWWSVNDR-UHFFFAOYSA-N",
    target_domain_id="Q6PL18:980-1094",
    adapter_id="pdb-5r4z-gwa-a-v1",
)


class HoldoutError(RuntimeError):
    """A holdout selector, censor closure, or leakage invariant failed."""


@dataclass(frozen=True)
class CanonicalValidationRun:
    stage: str
    result: OrchestratedTriageResult
    lineage: ExecutionLineage
    paths: CanonicalInputPaths
    run_root: Path
    input_root: Path


@dataclass(frozen=True)
class HoldoutPreparation:
    selector: EvidenceSelector
    paths: CanonicalInputPaths
    ledger_path: Path
    registry_path: Path
    private_root: Path
    source_hashes: dict[str, str]


def committed_hashes(paths: CanonicalInputPaths = CanonicalInputPaths()) -> dict[str, str]:
    """Content hashes of canonical inputs and legacy scientific deliverables."""
    output = {name: hash_input_path(path) for name, path in paths.as_dict().items()}
    output["legacy_hit_triage_report_csv"] = sha256_file(CSV_PATH)
    output["legacy_hit_triage_dossier_md"] = sha256_file(DOSSIER_PATH)
    return output


def assert_committed_unchanged(expected: Mapping[str, str], paths: CanonicalInputPaths) -> None:
    observed = committed_hashes(paths)
    for name in sorted(set(expected) | set(observed)):
        if expected.get(name) != observed.get(name):
            raise HoldoutError(f"committed input/deliverable changed: {name}")


def _safe_output_path(path: Path, output_root: Path, forbidden: Path) -> Path:
    resolved = path.resolve()
    if resolved == forbidden.resolve():
        raise HoldoutError("validation output must not target a committed eight-hit deliverable")
    try:
        resolved.relative_to(output_root.resolve())
    except ValueError as exc:
        raise HoldoutError("validation output escapes its designated output root") from exc
    return resolved


def _completed_lineage(
    stage: str,
    result: OrchestratedTriageResult,
    *,
    input_hashes: Mapping[str, str],
) -> ExecutionLineage:
    manifest = result.manifest
    if stage not in {"baseline", "holdout"} or manifest.status != "completed":
        raise HoldoutError(f"{stage} canonical execution did not complete")
    required_tools = {
        "cached-structure-acquisition", "cached-bioactivity-acquisition",
        "cached-observation-acquisition", "cached-auxiliary-acquisition",
        "chemotype-inference", "homology-inference", "promiscuity-inference", "triage-assessor",
    }
    children = {child.tool: child.status for child in manifest.child_runs}
    failed = sorted(name for name in required_tools if children.get(name) not in {"completed", "completed_empty"})
    if failed:
        raise HoldoutError(f"{stage} lacks completed canonical workers: {', '.join(failed)}")
    required_phases = {"acquisition", "curation", "inference", "feedback", "assessment"}
    if not required_phases.issubset(manifest.completed_phases):
        raise HoldoutError(f"{stage} canonical phase lineage is incomplete")
    if not result.csv_path.is_file() or not result.dossier_path.is_file():
        raise HoldoutError(f"{stage} rendered report artifacts are missing")
    if result.final_snapshot_id != manifest.final_snapshot_id:
        raise HoldoutError(f"{stage} final snapshot lineage is contradictory")
    artifacts = dict(manifest.artifacts)
    artifacts["validation_report.csv"] = sha256_file(result.csv_path)
    artifacts["validation_dossier.md"] = sha256_file(result.dossier_path)
    # write_report performs the full post-render citation-resolution gate before
    # this point; record it separately rather than inferring it from file presence.
    phases = tuple(dict.fromkeys((*manifest.completed_phases, "citation_resolution")))
    return ExecutionLineage(
        stage=stage, status="completed", completed_phases=phases,
        input_hashes=dict(input_hashes), artifact_hashes=artifacts,
        snapshot_id=result.final_snapshot_id,
    )


def execute_canonical_stage(
    stage: str,
    paths: CanonicalInputPaths,
    *,
    run_parent: str | Path,
    output_root: str | Path,
    run_id: str,
    ledger_path: str | Path | None = None,
    registry_path: str | Path | None = None,
    runner: Callable[..., OrchestratedTriageResult] = run_orchestrated,
    allow_exact_inhouse_replay: bool = False,
) -> CanonicalValidationRun:
    """Execute the canonical path with fixed offline safety/cap parameters."""
    if stage not in {"baseline", "holdout"}:
        raise ValueError("canonical validation stage must be baseline or holdout")
    run_parent = Path(run_parent)
    output_root = Path(output_root)
    csv_path = _safe_output_path(output_root / f"{stage}.csv", output_root, CSV_PATH)
    dossier_path = _safe_output_path(output_root / f"{stage}.md", output_root, DOSSIER_PATH)
    spec = make_canonical_spec(
        paths, worker_cap=2, requery_cap=0, inference_rerun_cap=0,
        allow_external_egress=False, run_id=run_id,
    )
    run_kwargs = dict(
        store_root=run_parent, csv_path=csv_path, dossier_path=dossier_path,
        ledger_path=ledger_path, registry_path=registry_path,
    )
    if allow_exact_inhouse_replay:
        run_kwargs["allow_exact_inhouse_replay"] = True
    result = runner(spec, paths, **run_kwargs)
    lineage = _completed_lineage(stage, result, input_hashes=spec.inputs)
    return CanonicalValidationRun(
        stage=stage, result=result, lineage=lineage, paths=paths,
        run_root=run_parent.resolve() / spec.run_id, input_root=output_root.resolve(),
    )


def run_baseline(
    paths: CanonicalInputPaths = CanonicalInputPaths(),
    *,
    run_parent: str | Path,
    output_root: str | Path,
    run_id: str = "baseline",
    runner: Callable[..., OrchestratedTriageResult] = run_orchestrated,
    require_legacy_match: bool = True,
) -> CanonicalValidationRun:
    completed = execute_canonical_stage(
        "baseline", paths, run_parent=run_parent, output_root=output_root,
        run_id=run_id, runner=runner,
    )
    if require_legacy_match:
        if completed.result.csv_path.read_bytes() != CSV_PATH.read_bytes():
            raise HoldoutError("real baseline CSV differs from the legacy eight-hit deliverable")
        if completed.result.dossier_path.read_bytes() != DOSSIER_PATH.read_bytes():
            raise HoldoutError("real baseline dossier differs from the legacy eight-hit deliverable")
    return completed


def _sqlite_backup(source: Path, destination: Path) -> None:
    """Produce a transactionally consistent private copy, including WAL state."""
    if not source.is_file() or destination.exists():
        raise HoldoutError("SQLite backup source is absent or private destination already exists")
    destination.parent.mkdir(parents=True, exist_ok=True)
    source_connection = sqlite3.connect(source.resolve().as_uri() + "?mode=ro", uri=True)
    destination_connection = sqlite3.connect(destination)
    try:
        source_connection.backup(destination_connection)
        destination_connection.execute("PRAGMA wal_checkpoint(FULL)")
        destination_connection.commit()
    except sqlite3.Error as exc:
        raise HoldoutError("private SQLite backup failed") from exc
    finally:
        destination_connection.close()
        source_connection.close()


def resolve_selected_row(ledger_path: str | Path, selector: EvidenceSelector) -> dict[str, object]:
    with Ledger(ledger_path) as ledger:
        rows = ledger.query(selector.as_dict())
    if len(rows) != 1:
        raise HoldoutError(
            f"evidence selector must resolve to exactly one current row, found {len(rows)}"
        )
    return rows[0]


def _selected_structure(record: Mapping[str, object], selector: EvidenceSelector) -> bool:
    pdb, ccd, domain_chain = selector.provenance_ref.split("/", 2)
    return (
        record.get("pdb_id") == pdb and record.get("ccd") == ccd
        and record.get("domain_chain") == domain_chain
        and record.get("target_domain_id") == selector.target_domain_id
        and record.get("retained") is True and record.get("contacts_kac_asn") is True
    )


def _selected_justification(row: Mapping[str, object], selector: EvidenceSelector) -> bool:
    pdb, ccd, _domain_chain = selector.provenance_ref.split("/", 2)
    return (
        row.get("pdb_id") == pdb and row.get("ccd") == ccd
        and row.get("target_domain_id") == selector.target_domain_id
    )


def _selected_lookup(entry: Mapping[str, object], selector: EvidenceSelector) -> bool:
    return entry.get("pdb_id") == selector.provenance_ref.split("/", 1)[0]


def assert_source_closure_censored(preparation: HoldoutPreparation) -> None:
    selector = preparation.selector
    retained = [row for row in read_records(preparation.paths.structure_store) if _selected_structure(row, selector)]
    if retained:
        raise HoldoutError("selected 5R4Z retained/contacting source record survived censorship")
    library = json.loads(preparation.paths.library.read_text(encoding="utf-8"))
    if any(
        _selected_justification(row, selector)
        for motif in library["motifs"] for row in motif["justification"]
    ):
        raise HoldoutError("selected motif justification survived censorship")
    lookup = json.loads(preparation.paths.exact_lookup.read_text(encoding="utf-8"))["lookups"]
    selected_rows = lookup.get(selector.compound_id, {}).get("entries", [])
    if any(_selected_lookup(entry, selector) for entry in selected_rows):
        raise HoldoutError("selected exact-lookup entry survived censorship")


def prepare_holdout(
    baseline: CanonicalValidationRun,
    *,
    private_root: str | Path,
    selector: EvidenceSelector = FIVE_R4Z_SELECTOR,
) -> HoldoutPreparation:
    """Copy baseline databases and censor only the explicit 5R4Z closure."""
    if baseline.stage != "baseline" or baseline.lineage.status != "completed":
        raise HoldoutError("holdout preparation requires a completed real baseline")
    if selector.adapter_id != FIVE_R4Z_SELECTOR.adapter_id or selector.as_dict() != FIVE_R4Z_SELECTOR.as_dict():
        raise HoldoutError("no explicit source/censor adapter supports this evidence selector")
    private_root = Path(private_root)
    private_root.mkdir(parents=True, exist_ok=False)
    selected = resolve_selected_row(baseline.result.ledger_path, selector)
    if EvidenceKey.from_row(selected) != EvidenceKey(**selector.as_dict()):
        raise HoldoutError("selected row content identity contradicts its selector")

    input_root = private_root / "inputs"
    structure_copy = input_root / "structure_evidence.jsonl"
    library_copy = input_root / "motif_library.json"
    census_copy = input_root / "motif_prevalence.json"
    lookup_copy = input_root / "exact_lookup_cache.json"
    input_root.mkdir()
    records = read_records(baseline.paths.structure_store)
    matching = [row for row in records if _selected_structure(row, selector)]
    if len(matching) != 1:
        raise HoldoutError(f"selected retained/contacting source record count is {len(matching)}, expected 1")
    compile_store((row for row in records if not _selected_structure(row, selector)), structure_copy)

    library_document = json.loads(baseline.paths.library.read_text(encoding="utf-8"))
    justification_count = 0
    for motif in library_document["motifs"]:
        retained = []
        for row in motif["justification"]:
            if _selected_justification(row, selector):
                justification_count += 1
            else:
                retained.append(row)
        motif["justification"] = retained
    if justification_count != 1:
        raise HoldoutError(f"selected motif justification count is {justification_count}, expected 1")
    library_copy.write_text(json.dumps(library_document, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    library = load_library(library_copy)
    independent = [
        row for motif in library_document["motifs"] for row in motif["justification"]
        if row["pdb_id"] == "4A9J" and row["ccd"] == "TYL"
    ]
    if len(independent) != 1:
        raise HoldoutError("independent 4A9J/TYL motif justification was not retained")

    lookup_document = json.loads(baseline.paths.exact_lookup.read_text(encoding="utf-8"))
    lookups = lookup_document["lookups"]
    selected_lookup = lookups.get(selector.compound_id)
    if selected_lookup is None:
        raise HoldoutError("selected exact-lookup query is missing")
    entries = selected_lookup["entries"]
    retained_entries = [entry for entry in entries if not _selected_lookup(entry, selector)]
    if len(entries) - len(retained_entries) != 1:
        raise HoldoutError("selected 5R4Z exact-lookup entry is missing or ambiguous")
    selected_lookup["entries"] = retained_entries
    if any(entry["label"] != "non-bromodomain" for entry in retained_entries):
        raise HoldoutError("5R4Z adapter must retain only non-bromodomain recurrence-looking context")
    if len(retained_entries) != 4:
        raise HoldoutError("B5 non-bromodomain exact-lookup observations were not preserved")
    write_cache(lookup_document, lookup_copy)

    census = compile_census(
        library=library, structure_store_path=structure_copy,
        chembl_dir=baseline.paths.chembl_dir, seed_path=baseline.paths.seed,
    )
    write_census(census, census_copy)
    load_census(census_copy, library)
    paths = replace(
        baseline.paths, structure_store=structure_copy, library=library_copy,
        census=census_copy, exact_lookup=lookup_copy,
    )
    ledger_path = private_root / "evidence" / "ledger.sqlite"
    registry_path = private_root / "evidence" / "compounds.sqlite"
    _sqlite_backup(baseline.result.ledger_path, ledger_path)
    _sqlite_backup(baseline.result.registry_path, registry_path)
    # Deliberately private-copy-only deletion; no corresponding production API exists.
    connection = sqlite3.connect(ledger_path)
    try:
        cursor = connection.execute("DELETE FROM evidence_row WHERE id = ?", (selected["id"],))
        if cursor.rowcount != 1:
            raise HoldoutError("private holdout deletion did not remove exactly one selected row")
        connection.commit()
    except sqlite3.Error as exc:
        connection.rollback()
        raise HoldoutError("private holdout deletion failed") from exc
    finally:
        connection.close()
    preparation = HoldoutPreparation(
        selector=selector, paths=paths, ledger_path=ledger_path,
        registry_path=registry_path, private_root=private_root,
        source_hashes={name: hash_input_path(path) for name, path in paths.as_dict().items()},
    )
    assert_source_closure_censored(preparation)
    assert_selected_absent(preparation, (ledger_path,))
    return preparation


def run_holdout(
    preparation: HoldoutPreparation,
    *,
    run_parent: str | Path,
    output_root: str | Path,
    run_id: str = "holdout",
    runner: Callable[..., OrchestratedTriageResult] = run_orchestrated,
) -> CanonicalValidationRun:
    """Execute the full canonical path from private copies, then prove no leakage."""
    assert_source_closure_censored(preparation)
    assert_selected_absent(preparation, (preparation.ledger_path,))
    completed = execute_canonical_stage(
        "holdout", preparation.paths, run_parent=run_parent, output_root=output_root,
        run_id=run_id, ledger_path=preparation.ledger_path,
        registry_path=preparation.registry_path, runner=runner,
        allow_exact_inhouse_replay=True,
    )
    assert_holdout_leakage_free(completed, preparation)
    return completed


def failed_execution_lineage(
    stage: str, *, input_hashes: Mapping[str, str], error: BaseException,
) -> ExecutionLineage:
    """Serialize an infrastructure failure without manufacturing scientific outcomes."""
    if stage not in {"baseline", "holdout", "ablation"}:
        raise ValueError("unknown failed validation stage")
    # Keep diagnostics deterministic and structure-free. Full exception text and
    # local paths remain in private orchestration state, not public conclusions.
    reason = f"{stage}_execution_failed:{type(error).__name__}"
    return ExecutionLineage(
        stage=stage, status="failed", completed_phases=(),
        input_hashes=dict(input_hashes), artifact_hashes={}, failure_reason=reason,
    )


def _rows_containing_selector(rows: list[Mapping[str, object]], selector: EvidenceSelector) -> int:
    expected = selector.as_dict()
    return sum(all(row.get(name) == value for name, value in expected.items()) for row in rows)


def _artifact_contains_selector(value: object, expected: Mapping[str, str]) -> bool:
    if isinstance(value, Mapping):
        if all(value.get(name) == item for name, item in expected.items()):
            return True
        return any(_artifact_contains_selector(item, expected) for item in value.values())
    if isinstance(value, (list, tuple)):
        return any(_artifact_contains_selector(item, expected) for item in value)
    return False


def assert_selected_absent(preparation: HoldoutPreparation, databases: tuple[Path, ...]) -> None:
    for path in databases:
        with ReadOnlyLedger(path) as ledger:
            if _rows_containing_selector(ledger.query(include_superseded=True), preparation.selector):
                raise HoldoutError(f"selected evidence row is present in holdout database {path.name}")


def assert_holdout_leakage_free(completed: CanonicalValidationRun, preparation: HoldoutPreparation) -> None:
    if completed.stage != "holdout" or completed.lineage.status != "completed":
        raise HoldoutError("leakage checks require a completed canonical holdout")
    assert_source_closure_censored(preparation)
    snapshots = tuple(sorted((completed.run_root / "snapshots").glob("*.sqlite")))
    if not snapshots:
        raise HoldoutError("completed holdout has no materialized snapshots")
    assert_selected_absent(preparation, (preparation.ledger_path, *snapshots))
    expected = preparation.selector.as_dict()
    if _artifact_contains_selector(completed.result.report.claim_refs, expected):
        raise HoldoutError("selected evidence citation was regenerated or reacquired in the holdout report")
    for path in (completed.run_root / "published").rglob("*.json*"):
        if path.suffix not in {".json", ".jsonl"}:
            continue
        if path.suffix == ".jsonl":
            for line in path.read_text(encoding="utf-8").splitlines():
                if line and _artifact_contains_selector(json.loads(line), expected):
                    raise HoldoutError(f"selected evidence survived in regenerated artifact {path.name}")
        elif _artifact_contains_selector(json.loads(path.read_text(encoding="utf-8")), expected):
            raise HoldoutError(f"selected evidence survived in regenerated artifact {path.name}")


__all__ = [
    "CanonicalValidationRun", "FIVE_R4Z_SELECTOR", "HoldoutError", "HoldoutPreparation",
    "assert_committed_unchanged", "assert_holdout_leakage_free", "assert_selected_absent",
    "assert_source_closure_censored", "committed_hashes", "execute_canonical_stage",
    "failed_execution_lineage", "prepare_holdout", "resolve_selected_row", "run_baseline",
    "run_holdout",
]
