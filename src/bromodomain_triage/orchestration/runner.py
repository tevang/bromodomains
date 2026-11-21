"""Canonical cached-input orchestration with validated, idempotent resume.

The legacy :func:`run_triage_report` remains independent. This runner composes
existing candidate/curation, inference and assessment seams through the native
supervisor, writes only beneath its run root until final publication, and never
uses a transport or external tracing service.
"""
from __future__ import annotations

import hashlib
import json
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

from bromodomain_triage.chemotypes import census as census_module
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, load_library
from bromodomain_triage.chemotypes.matches import (
    FIXTURE_HITS_CSV,
    FIXTURE_UNIVERSE_ID,
)
from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.homology.ledger import build_inferred_ledger_row
from bromodomain_triage.ingest import prepare_screen_batch
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.promiscuity.availability import (
    DEFAULT_AVAILABILITY_PATH,
    read_availability_store,
)
from bromodomain_triage.promiscuity.observations import (
    DEFAULT_EXACT_LOOKUP_PATH,
    DEFAULT_OBSERVATION_PATH,
)
from bromodomain_triage.targets import load_seed
from bromodomain_triage.triage.assessments import (
    DRIFT_PATH,
    TriageReport,
    assemble_report,
    build_assessments,
    load_chembl_drift,
)
from bromodomain_triage.triage.chembl_census import (
    CHEMBL_LOOKUP_PATH,
    load_chembl_lookup,
)
from bromodomain_triage.triage.evidence import (
    load_exact_structure_evidence,
    load_match_rows,
)
from bromodomain_triage.triage.render import write_report
from bromodomain_triage.triage.strength import (
    SCREEN_EXTRACT_PATH,
    load_disclosed_hit_batch,
    load_disclosed_hit_strengths,
)

from .acquisition import (
    cached_auxiliary_candidates,
    cached_bioactivity_candidates,
    cached_observation_candidates,
    cached_structure_candidates,
    target_scope_from_seed,
)
from .authority import ReadOnlyLedger
from .conflicts import detect_conflicts
from .errors import CapReachedError, ResumeError
from .feedback import (
    FeedbackController, authorize_requery_egress, plan_targeted_requeries,
)
from .inference import (
    chemotype_inference, homology_inference, promiscuity_inference,
    read_homology_requests,
)
from .models import (
    CandidateBatch,
    Checkpoint,
    ChemotypeSupport,
    CoverageRecord,
    DomainGroupMap,
    EvidenceSnapshot,
    InferenceResult,
    POLICY_DEFAULT,
    QueryScope,
    RequeryRequest,
    RunManifest,
    RunSpec,
    TargetScope,
    WriteRecord,
    canonical_json,
    content_key,
    fingerprint,
    normalized_scientific_rows,
)
from .persistence import (
    RunStore,
    atomic_write_bytes,
    atomic_write_json,
    derive_prepared_ledger_commit,
    evaluate_offline_run,
    ledger_state_fingerprint,
    sha256_file,
    validate_manifest_writes,
)
from .publication import (
    CurationWriteCoordinator, PhaseJournal, atomic_artifact_writer,
    bind_artifact_journal,
)
from .registry import ToolRegistry
from .snapshot import (
    current_rows_digest,
    hash_input_path,
    materialize_snapshot,
    verify_snapshot,
)
from .supervisor import Invocation, PhaseOutcome, Supervisor, WorkerContext, _result_fingerprint

REPO_ROOT = Path(__file__).resolve().parents[3]
HOMOLOGY_DIR = REPO_ROOT / "data" / "homology"
DEFAULT_RUN_ROOT = REPO_ROOT / ".work" / "orchestration"


@dataclass(frozen=True)
class CanonicalInputPaths:
    """Every committed immutable input used by canonical replay and assessment."""

    seed: Path = census_module.DEFAULT_SEED_PATH
    query_structures: Path = FIXTURE_HITS_CSV
    screen_extract: Path = SCREEN_EXTRACT_PATH
    structure_store: Path = census_module.DEFAULT_STRUCTURE_STORE
    chembl_dir: Path = census_module.DEFAULT_CHEMBL_DIR
    library: Path = LIBRARY_PATH
    census: Path = census_module.CENSUS_PATH
    observations: Path = DEFAULT_OBSERVATION_PATH
    exact_lookup: Path = DEFAULT_EXACT_LOOKUP_PATH
    availability: Path = DEFAULT_AVAILABILITY_PATH
    homology_dir: Path = HOMOLOGY_DIR
    chembl_lookup: Path = CHEMBL_LOOKUP_PATH
    chembl_drift: Path = DRIFT_PATH

    def as_dict(self) -> dict[str, Path]:
        return {
            name: Path(value)
            for name, value in (
                ("seed", self.seed), ("query_structures", self.query_structures),
                ("screen_extract", self.screen_extract),
                ("structure_store", self.structure_store), ("chembl_dir", self.chembl_dir),
                ("library", self.library), ("census", self.census),
                ("observations", self.observations), ("exact_lookup", self.exact_lookup),
                ("availability", self.availability), ("homology_dir", self.homology_dir),
                ("chembl_lookup", self.chembl_lookup), ("chembl_drift", self.chembl_drift),
            )
        }

    def versions(self) -> dict[str, str]:
        versions = {name: f"{name}.content-v1" for name in self.as_dict()}
        versions["library"] = "motif-library-v" + load_library(self.library).version
        return versions


@dataclass(frozen=True)
class OrchestratedTriageResult:
    report: TriageReport
    csv_path: Path
    dossier_path: Path
    manifest: RunManifest
    ledger_path: Path
    registry_path: Path
    final_snapshot_id: str


def make_canonical_spec(
    paths: CanonicalInputPaths,
    *,
    worker_cap: int = 2,
    requery_cap: int = 2,
    inference_rerun_cap: int = 2,
    conflict_policy: str = POLICY_DEFAULT,
    domain_group_map: DomainGroupMap | None = None,
    allow_external_egress: bool = False,
    run_id: str = "",
) -> RunSpec:
    """Build the content-pinned default specification (caps default to two)."""
    seed = load_seed(paths.seed)
    groups = domain_group_map or DomainGroupMap(
        version="canonical-ungrouped-v1", groups={}, curation_ref="curated:no-domain-groups-v1",
    )
    load_library(paths.library)  # validate before any run/private state is created
    input_hashes = {
        name: hash_input_path(path) for name, path in sorted(paths.as_dict().items())
    }
    input_hashes["domain_group_map"] = hashlib.sha256(
        _json_bytes(groups.to_dict())
    ).hexdigest()
    return RunSpec(
        name="canonical-eight-hit-offline-replay", version="1.0.0",
        target_scope=target_scope_from_seed(seed),
        query_scope=QueryScope(
            scope_id="disclosed-eight-hits-v1", universe_id=FIXTURE_UNIVERSE_ID,
            public=True,
        ),
        registry_version="orchestration-tools.v1",
        motif_library_version=load_library(paths.library).version,
        domain_group_map=groups, requery_cap=requery_cap,
        inference_rerun_cap=inference_rerun_cap, inputs=input_hashes,
        conflict_policy=conflict_policy, worker_cap=worker_cap,
        allow_external_egress=allow_external_egress, run_id=run_id,
    )


def _json_bytes(document: object) -> bytes:
    return (json.dumps(document, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")


def _input_hashes(paths: Mapping[str, Path]) -> dict[str, str]:
    return {name: hash_input_path(path) for name, path in sorted(paths.items())}


def _snapshot_from_sidecar(database: Path) -> EvidenceSnapshot:
    sidecar = database.with_suffix(database.suffix + ".snapshot.json")
    try:
        snapshot = EvidenceSnapshot.from_dict(json.loads(sidecar.read_text(encoding="utf-8")))
    except (OSError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise ResumeError("snapshot sidecar is missing or malformed") from exc
    if Path(snapshot.database_path) != database.resolve():
        raise ResumeError("snapshot sidecar belongs to another database")
    return snapshot


def _journal_documents(root: Path) -> list[tuple[Path, dict[str, object]]]:
    documents: list[tuple[Path, dict[str, object]]] = []
    for path in sorted(root.rglob("*.json")) if root.exists() else ():
        try:
            document = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise ResumeError(f"publication journal {path.name!r} is malformed") from exc
        if not isinstance(document, dict):
            raise ResumeError(f"publication journal {path.name!r} is not a JSON object")
        documents.append((path, document))
    return documents


def _verify_snapshot_ledger_suffix(
    snapshot: EvidenceSnapshot,
    ledger_path: Path,
    journal_root: Path | None,
) -> None:
    """Accept only journal-authenticated homology appended after this snapshot."""
    with ReadOnlyLedger(ledger_path) as current_ledger:
        current_history = [dict(row) for row in current_ledger.query(include_superseded=True)]
        if current_rows_digest(current_ledger) == snapshot.row_digest:
            return
    if journal_root is None:
        raise ResumeError("existing snapshot does not match current ledger rows")
    with ReadOnlyLedger(snapshot.database_path) as snapshot_ledger:
        snapshot_history = [dict(row) for row in snapshot_ledger.query(include_superseded=True)]
    snapshot_full_digest = fingerprint(normalized_scientific_rows(snapshot_history))
    current_full_digest = fingerprint(normalized_scientific_rows(current_history))
    snapshot_sources = {
        str(row["id"]) for row in snapshot_history
        if row.get("evidence_type") == "direct_measurement"
    }
    authorized_ids: set[str] = set()
    with Ledger(ledger_path) as current_ledger:
        for _path, original in _journal_documents(journal_root):
            if (
                original.get("snapshot_id") != snapshot.snapshot_id
                or original.get("publication_kind") != "homology"
            ):
                continue
            document = original
            if document.get("state") == "prepared":
                recovered = derive_prepared_ledger_commit(document, current_ledger)
                if recovered is None:
                    continue
                document = recovered
            if document.get("state") not in {
                "ledger_committed", "artifacts_pending", "verified", "phase_committed",
            }:
                raise ResumeError("homology snapshot journal has an unknown state")
            if document.get("ledger_after") != current_full_digest:
                # A zero-row replay does not own a ledger transition and cannot
                # authenticate any suffix by itself.
                if document.get("writes") or document.get("ledger_before") != document.get("ledger_after"):
                    raise ResumeError("homology snapshot journal has a stale ledger suffix digest")
                continue
            if document.get("ledger_before") != snapshot_full_digest:
                raise ResumeError("homology snapshot journal does not start at this snapshot")
            raw_writes = document.get("writes", [])
            if not isinstance(raw_writes, list):
                raise ResumeError("homology snapshot journal writes are not a list")
            for raw in raw_writes:
                try:
                    write = WriteRecord.from_dict(raw)
                except (TypeError, ValueError) as exc:
                    raise ResumeError("homology snapshot journal has an invalid write record") from exc
                if write.operation != "inferred" or write.row_id in authorized_ids:
                    raise ResumeError("homology snapshot journal has a duplicate/wrong-operation write")
                row = next((item for item in current_history if item["id"] == write.row_id), None)
                if (
                    row is None or row.get("evidence_type") != "inferred_by_homology"
                    or content_key(row) != write.stable_content_key
                    or row.get("superseded_by") is not None
                    or current_ledger.get_run(str(row["run_id"]))["agent"] != write.agent
                ):
                    raise ResumeError("homology snapshot journal write is absent or contradictory")
                source_tokens = dict(
                    token.split("=", 1) for token in str(row.get("infra_note") or "").split()
                    if "=" in token
                )
                if source_tokens.get("source_row_id") not in snapshot_sources:
                    raise ResumeError("homology journal source row is absent from its bound snapshot")
                authorized_ids.add(write.row_id)
    restored = [row for row in current_history if str(row["id"]) not in authorized_ids]
    restored_digest = fingerprint({
        "current_rows": normalized_scientific_rows(restored, current_only=True),
    })
    if not authorized_ids or restored_digest != snapshot.row_digest:
        raise ResumeError("existing snapshot has no exact journal-authenticated homology suffix")


def _materialize_or_verify(
    ledger_path: Path,
    database: Path,
    input_paths: Mapping[str, Path],
    input_versions: Mapping[str, str],
    spec: RunSpec,
    *,
    expected_hashes: Mapping[str, str] | None = None,
    journal_root: Path | None = None,
) -> EvidenceSnapshot:
    if database.exists():
        snapshot = _snapshot_from_sidecar(database)
        verify_snapshot(snapshot, input_paths=input_paths)
        _verify_snapshot_ledger_suffix(snapshot, ledger_path, journal_root)
        return snapshot
    return materialize_snapshot(
        ledger_path, database, input_paths=input_paths,
        input_versions=input_versions, motif_library_version=spec.motif_library_version,
        coverage=(), expected_input_hashes=expected_hashes,
    )


def _publication_result(
    coordinator: CurationWriteCoordinator,
    payload: Mapping[str, object],
    context: WorkerContext,
):
    return coordinator.adapter(payload, context)


def _artifact_catalog(run_root: Path) -> dict[str, Path]:
    published = run_root / "published"
    if not published.exists():
        return {}
    output: dict[str, Path] = {}
    for path in sorted(item for item in published.rglob("*") if item.is_file()):
        relative = path.relative_to(published)
        # Preserve the initial canonical artifact-key layout. Additional passes
        # use relative versioned keys so equally named derived outputs coexist.
        key = (
            path.name if relative.parts[0] in {"chemotype", "homology", "promiscuity", "final-report"}
            else relative.as_posix()
        )
        if key in output:
            raise ResumeError("published artifact identities are not unique")
        output[key] = path
    return output


def _write_artifact_catalog(store: RunStore, catalog: Mapping[str, Path]) -> None:
    atomic_write_json(
        store.root / "artifact_paths.json",
        {name: str(path.resolve()) for name, path in sorted(catalog.items())},
        safe=False,
    )


def _read_artifact_catalog(store: RunStore) -> dict[str, Path]:
    try:
        raw = json.loads((store.root / "artifact_paths.json").read_text(encoding="utf-8"))
    except (OSError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise ResumeError("published artifact path catalog is missing or malformed") from exc
    if not isinstance(raw, dict) or any(not isinstance(name, str) or not isinstance(path, str) for name, path in raw.items()):
        raise ResumeError("published artifact path catalog is not a string map")
    return {name: Path(path) for name, path in raw.items()}


def _reconcile_artifact_catalog(store: RunStore) -> dict[str, Path]:
    """Reconcile exact journal-bound artifact sets without early promotion.

    Committed sets may be adopted into the manifest. Renamed sets in
    ``artifacts_pending``/``verified`` are authentic but remain unpublished in
    the manifest until their original coordinator verifies and commits them.
    """
    catalog = _artifact_catalog(store.root)
    if any(path.is_symlink() for path in catalog.values()):
        raise ResumeError("published artifact symlinks are forbidden")
    actual = {name: sha256_file(path) for name, path in catalog.items()}
    for name, digest in store.manifest.artifacts.items():
        if name not in actual or actual[name] != digest:
            raise ResumeError(f"manifest artifact {name!r} is missing or tampered")

    published_root = (store.root / "published").resolve()
    tolerated: set[str] = set()
    promotable: set[str] = set(store.manifest.artifacts)
    for journal_path, document in _journal_documents(store.root / "journals"):
        destination_raw = document.get("artifact_destination")
        files_raw = document.get("artifact_files")
        if destination_raw is None and files_raw is None:
            continue
        if (
            not isinstance(destination_raw, str) or not destination_raw
            or not isinstance(files_raw, list) or not files_raw
            or any(not isinstance(name, str) or not name or Path(name).name != name for name in files_raw)
            or len(set(files_raw)) != len(files_raw)
        ):
            raise ResumeError(f"publication journal {journal_path.name!r} has invalid artifact identity")
        destination = Path(destination_raw).resolve()
        try:
            relative_destination = destination.relative_to(published_root)
        except ValueError as exc:
            raise ResumeError("publication artifact destination escapes the run publication root") from exc
        expected_keys = {
            name: (
                name if len(relative_destination.parts) == 1
                and relative_destination.parts[0] in {"chemotype", "homology", "promiscuity", "final-report"}
                else (relative_destination / name).as_posix()
            )
            for name in files_raw
        }
        state = document.get("state")
        if state not in {"artifacts_pending", "verified", "phase_committed"}:
            if any(name in actual for name in expected_keys.values()):
                raise ResumeError("artifact destination exists before its journal staging state")
            continue
        if not destination.exists() and state == "artifacts_pending":
            continue
        if destination.is_symlink() or not destination.is_dir():
            raise ResumeError(f"journal artifact destination for {journal_path.name!r} is missing")
        entries = list(destination.iterdir())
        if (
            {path.name for path in entries} != set(files_raw)
            or any(path.is_symlink() or not path.is_file() for path in entries)
        ):
            raise ResumeError("renamed artifact set differs from its journal-bound filenames")
        hashes = {
            name: sha256_file(destination / name)
            for name in files_raw
        }
        for name, key in expected_keys.items():
            if key not in actual or actual[key] != hashes[name]:
                raise ResumeError("artifact catalog and journal destination disagree")
        tolerated.update(expected_keys.values())
        if state in {"verified", "phase_committed"}:
            artifacts = document.get("artifacts")
            if not isinstance(artifacts, dict) or artifacts != hashes:
                raise ResumeError("verified artifact hashes differ from the journal-bound set")
        if state == "phase_committed":
            if document.get("committed") is not True:
                raise ResumeError("phase_committed journal lacks its committed marker")
            promotable.update(expected_keys.values())

    unexplained = set(actual) - tolerated - set(store.manifest.artifacts)
    if unexplained:
        raise ResumeError(
            "on-disk artifact has no exact journal destination proof: " + sorted(unexplained)[0]
        )
    promoted_hashes = {name: actual[name] for name in sorted(promotable)}
    if promoted_hashes != store.manifest.artifacts:
        store.update_manifest(artifacts=promoted_hashes)
    _write_artifact_catalog(store, catalog)
    return catalog


def _checkpoint(
    store: RunStore,
    supervisor: Supervisor,
    feedback: FeedbackController,
    *,
    phase: str,
    ledger_path: Path,
    input_hashes: Mapping[str, str],
) -> None:
    catalog = _artifact_catalog(store.root)
    artifacts = {name: sha256_file(path) for name, path in sorted(catalog.items())}
    if artifacts != store.manifest.artifacts:
        raise ResumeError("manifest and on-disk artifact sets differ before checkpoint")
    with Ledger(ledger_path) as ledger:
        ledger_digest = ledger_state_fingerprint(ledger)
    _write_artifact_catalog(store, catalog)
    checkpoint = Checkpoint(
        checkpoint_id=f"checkpoint-{phase}-{len(store.manifest.checkpoints) + 1}",
        run_id=store.spec.run_id, parent_run_id=store.spec.parent_run_id,
        completed_phase=phase, run_fingerprint=store.spec.fingerprint,
        registry_fingerprint=store.registry_fingerprint,
        input_fingerprints=dict(input_hashes), worker_outcomes=store.manifest.child_runs,
        requery_used=store.manifest.requery_used,
        inference_reruns_used=store.manifest.inference_reruns_used,
        issued_request_keys=feedback.issued_request_keys, writes=store.manifest.writes,
        artifact_hashes=artifacts, conflict_decisions=store.manifest.conflict_decisions,
        trace_position=len(store.traces()), ledger_fingerprint=ledger_digest,
        state="completed" if store.manifest.status == "completed" else "phase_committed",
    )
    store.write_checkpoint(checkpoint)


def _record_ledger_conflicts(store: RunStore, ledger_path: Path) -> None:
    """Evaluate actual current acquisition rows under the declared policy."""
    with Ledger(ledger_path) as ledger:
        discovered = detect_conflicts(
            ledger.query(), policy_version=store.spec.conflict_policy,
        )
    known = {record.conflict_id: record for record in store.manifest.conflict_records}
    for record in discovered:
        previous = known.get(record.conflict_id)
        if previous is not None and previous != record:
            raise ResumeError("conflict identity changed for the same exact-key participants")
        known[record.conflict_id] = record
    records = tuple(known[key] for key in sorted(known))
    if records != store.manifest.conflict_records:
        store.update_manifest(conflict_records=records)


def _resume_candidate_batch(
    supervisor: Supervisor, invocation: Invocation,
) -> tuple[CandidateBatch, object] | None:
    """Recover one exact successful cached-acquisition result, if staged."""
    digest = fingerprint(invocation.payload)
    matching = [
        event for event in supervisor.store.traces()
        if event.phase == "acquisition" and event.tool == invocation.tool
        and event.status in {"completed", "completed_empty"}
        and event.input_fingerprint == digest
    ]
    if not matching:
        return None
    event = max(matching, key=lambda item: item.sequence)
    child = next(
        (child for child in supervisor.manifest.child_runs if child.child_run_id == event.child_run_id),
        None,
    )
    if child is None:
        raise ResumeError("successful acquisition trace was not reconciled into the manifest")
    staged = (
        supervisor.store.root / "workers" / "acquisition" / event.child_run_id
        / "candidate_batch.json"
    )
    try:
        batch = CandidateBatch.from_dict(json.loads(staged.read_text(encoding="utf-8")))
    except (OSError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise ResumeError("successful acquisition staged batch is missing or malformed") from exc
    if event.output_fingerprint != _result_fingerprint(batch):
        raise ResumeError("staged acquisition result differs from its terminal trace")
    return batch, child


def _named_results(outcome: PhaseOutcome) -> dict[str, InferenceResult]:
    return {
        result.tool: result for result in outcome.results
        if isinstance(result, InferenceResult)
    }


def _inference_children(
    supervisor: Supervisor, tool: str, snapshot: EvidenceSnapshot,
    input_paths: Mapping[str, Path], *, successful_only: bool = True,
) -> list:
    """Bind durable children to one exact snapshot/input payload, not recency alone."""
    payload = {
        "snapshot": snapshot, "snapshot_id": snapshot.snapshot_id,
        "input_paths": dict(input_paths), "universe_id": FIXTURE_UNIVERSE_ID,
    }
    digest = fingerprint(payload)
    matching = {
        event.child_run_id for event in supervisor.store.traces()
        if event.phase == "inference" and event.tool == tool
        and event.status != "started" and event.input_fingerprint == digest
    }
    return [
        child for child in supervisor.manifest.child_runs
        if child.child_run_id in matching
        and (not successful_only or child.status in {"completed", "completed_empty"})
    ]


def _resume_inference_results(
    supervisor: Supervisor, snapshot: EvidenceSnapshot,
    input_paths: Mapping[str, Path],
) -> dict[str, InferenceResult]:
    names = {
        "chemotype-inference": (("matches.jsonl",), ()),
        "homology-inference": ((
            "family_alignment.fasta", "family_alignment.json", "reference_manifest.json",
            "pocket_projections.json", "whole_domain_identity_report.json",
            "calibration_status.json", "transfer_records.jsonl",
        ), ("homology_requests.jsonl",)),
        "promiscuity-inference": (("recurrence.json",), ()),
    }
    output: dict[str, InferenceResult] = {}
    for tool, (public_names, private_names) in names.items():
        children = _inference_children(supervisor, tool, snapshot, input_paths)
        if not children:
            continue
        child = max(children, key=lambda item: item.attempt)
        staging = supervisor.store.root / "workers" / "inference" / child.child_run_id
        result = InferenceResult(
            snapshot_id=snapshot.snapshot_id, tool=tool, rows=(),
            artifacts={
                "public": [str(staging / name) for name in public_names],
                "private": [str(staging / name) for name in private_names],
            }, status=child.status,
        )
        if tool == "homology-inference":
            # The production result includes de-duplicated typed citation rows,
            # not just file paths. Rebuild and validate them from its private
            # request ledger before comparing the terminal output fingerprint.
            citations: dict[str, dict[str, str]] = {}
            for request in read_homology_requests(result):
                candidate = build_inferred_ledger_row(
                    request["source_row"], request["transfer_record"],
                    run_id=child.child_run_id,
                )
                citation = dict(content_key(candidate))
                citations[canonical_json(citation)] = citation
            result = replace(result, rows=tuple(
                citations[key] for key in sorted(citations)
            ))
        for name in (*public_names, *private_names):
            if not (staging / name).is_file():
                raise ResumeError(f"completed {tool} staged output {name!r} is missing")
        if child.status == "completed_empty":
            empty_proven = True
            if tool == "chemotype-inference":
                empty_proven = not (staging / "matches.jsonl").read_text(encoding="utf-8").strip()
            elif tool == "homology-inference":
                empty_proven = all(
                    not (staging / name).read_text(encoding="utf-8").strip()
                    for name in ("transfer_records.jsonl", "homology_requests.jsonl")
                )
            else:
                try:
                    empty_proven = json.loads((staging / "recurrence.json").read_text(encoding="utf-8")).get("rows") == []
                except (OSError, AttributeError, json.JSONDecodeError) as exc:
                    raise ResumeError("completed_empty recurrence proof is malformed") from exc
            if not empty_proven:
                raise ResumeError(f"completed_empty {tool} lacks a durable zero-row proof")
        event = max(
            (event for event in supervisor.store.traces()
             if event.child_run_id == child.child_run_id and event.status != "started"),
            key=lambda item: item.sequence,
        )
        if event.output_fingerprint != _result_fingerprint(result):
            raise ResumeError(f"staged {tool} output differs from its terminal trace")
        output[tool] = result
    return output


def _publish_inference(
    supervisor: Supervisor,
    coordinator: CurationWriteCoordinator,
    results: Mapping[str, InferenceResult],
    snapshot: EvidenceSnapshot,
    input_paths: Mapping[str, Path],
    *,
    iteration: int = 0,
) -> None:
    prefix = "published" if iteration == 0 else f"published/inference-rerun-{iteration}"
    destinations = {
        "chemotype-inference": supervisor.store.root / prefix / "chemotype",
        "homology-inference": supervisor.store.root / prefix / "homology",
        "promiscuity-inference": supervisor.store.root / prefix / "promiscuity",
    }
    invocations = []
    for index, tool in enumerate(("chemotype-inference", "promiscuity-inference", "homology-inference"), 1):
        kind = "homology" if tool == "homology-inference" else "derived"
        children = _inference_children(supervisor, tool, snapshot, input_paths)
        if not children:
            raise ResumeError(f"inference publication lacks a successful {tool} outcome")
        if tool not in results:
            raise ResumeError(f"inference publication lacks the typed {tool} result")
        child = max(children, key=lambda item: item.attempt)
        invocations.append(Invocation("curation-write-coordinator", {
            "kind": kind, "result": results[tool],
            "journal_path": str(supervisor.store.root / "journals" / "inference" / f"{child.child_run_id}.json"),
            "artifact_destination": str(destinations[tool]),
            **({
                "artifact_prefix": f"inference-rerun-{iteration}/{destinations[tool].name}"
            } if iteration else {}),
        }, attempt=100 + index))
    outcome = supervisor.run_phase("curation", invocations)
    outcome.require_success()
    supervisor.mark_inference_published(outcome.results)


def _assessment_artifact_paths(store: RunStore, *, iteration: int = 0) -> dict[str, Path]:
    prefix = "published" if iteration == 0 else f"published/inference-rerun-{iteration}"
    return {
        "match_artifact": store.root / prefix / "chemotype" / "matches.jsonl",
        "homology_artifact": store.root / prefix / "homology",
        "recurrence_artifact": store.root / prefix / "promiscuity" / "recurrence.json",
    }


def _load_match_rows_for_orchestration(path: str | Path) -> dict[str, dict]:
    """A validated empty inference artifact is a valid empty match universe.

    Legacy ``load_match_rows`` deliberately requires its committed fixture to be
    nonempty; orchestration alone handles its explicit completed-empty result.
    """
    path = Path(path)
    if path.is_file() and not path.read_text(encoding="utf-8").strip():
        return {}
    return load_match_rows(path)


def _build_report(
    snapshot: EvidenceSnapshot,
    input_paths: Mapping[str, Path],
    paths: CanonicalInputPaths,
) -> TriageReport:
    verify_snapshot(snapshot, input_paths=input_paths)
    match_rows = _load_match_rows_for_orchestration(input_paths["match_artifact"])
    library = load_library(paths.library)
    seed = load_seed(paths.seed)
    chembl_lookup = load_chembl_lookup(paths.chembl_lookup)
    from bromodomain_triage.promiscuity.observations import read_observations
    observations = read_observations(paths.observations, exact_lookup_path=paths.exact_lookup)
    availability = read_availability_store(paths.availability)
    with ReadOnlyLedger(snapshot.database_path) as ledger:
        assessments = build_assessments(
            ledger, library=library, seed=seed,
            strengths=load_disclosed_hit_strengths(paths.screen_extract, fixture_csv=paths.query_structures),
            match_rows=match_rows,
            structures=load_exact_structure_evidence(paths.exact_lookup, fixture_csv=paths.query_structures),
            chembl_lookup=chembl_lookup, chembl_drift=load_chembl_drift(paths.chembl_drift),
            observations=observations, availability_records=availability,
            fixture_csv=paths.query_structures, structure_store_path=paths.structure_store,
        )
    return assemble_report(assessments)


def _report_scope(paths: CanonicalInputPaths):
    return target_scope_from_seed(load_seed(paths.seed))


def _assessor_adapter(
    snapshot: EvidenceSnapshot,
    input_paths: Mapping[str, Path],
    paths: CanonicalInputPaths,
    report_holder: dict[str, TriageReport],
):
    def assess(payload: Mapping[str, object], context: WorkerContext) -> InferenceResult:
        if payload.get("snapshot_id") != snapshot.snapshot_id or payload.get("snapshot") is not snapshot:
            raise ResumeError("assessor snapshot envelope is not the explicit final snapshot")
        verify_snapshot(snapshot, input_paths=input_paths)
        report = _build_report(snapshot, input_paths, paths)
        match_rows = _load_match_rows_for_orchestration(input_paths["match_artifact"])
        library = load_library(paths.library)
        chembl_lookup = load_chembl_lookup(paths.chembl_lookup)
        from bromodomain_triage.promiscuity.observations import read_observations
        observations = read_observations(paths.observations, exact_lookup_path=paths.exact_lookup)
        with ReadOnlyLedger(snapshot.database_path) as ledger:
            write_report(
                report, ledger, context.staging_dir / "hit_triage_report.csv",
                context.staging_dir / "hit_triage_dossier.md",
                match_rows=match_rows, library=library, chembl_lookup=chembl_lookup,
                observations=observations,
            )
        report_holder["report"] = report
        return InferenceResult(
            snapshot_id=snapshot.snapshot_id, tool="triage-assessor", rows=(),
            artifacts={"public": [
                str(context.staging_dir / "hit_triage_report.csv"),
                str(context.staging_dir / "hit_triage_dossier.md"),
            ], "private": []}, status="completed",
        )
    return assess


def _resume_assessment_result(
    supervisor: Supervisor,
    snapshot: EvidenceSnapshot,
    input_paths: Mapping[str, Path],
) -> InferenceResult | None:
    """Recover only the assessor result bound to this exact final snapshot."""
    payload = {
        "snapshot": snapshot, "snapshot_id": snapshot.snapshot_id,
        "input_paths": dict(input_paths),
    }
    digest = fingerprint(payload)
    terminal = {
        event.child_run_id: event for event in supervisor.store.traces()
        if event.phase == "assessment" and event.tool == "triage-assessor"
        and event.status == "completed" and event.input_fingerprint == digest
    }
    children = [
        child for child in supervisor.manifest.child_runs
        if child.child_run_id in terminal and child.status == "completed"
    ]
    previous = [
        child for child in supervisor.manifest.child_runs
        if child.phase == "assessment" and child.status == "completed"
    ]
    if previous and not children:
        raise ResumeError("completed assessment belongs to a different final snapshot")
    if not children:
        return None
    child = max(children, key=lambda item: (item.attempt, item.child_run_id))
    staging = supervisor.store.root / "workers" / "assessment" / child.child_run_id
    result = InferenceResult(
        snapshot_id=snapshot.snapshot_id, tool="triage-assessor", rows=(),
        artifacts={"public": [
            str(staging / "hit_triage_report.csv"),
            str(staging / "hit_triage_dossier.md"),
        ], "private": []}, status="completed",
    )
    if any(not Path(path).is_file() for path in result.artifacts["public"]):
        raise ResumeError("completed assessment staged output is missing")
    if terminal[child.child_run_id].output_fingerprint != _result_fingerprint(result):
        raise ResumeError("staged assessment output differs from its terminal trace")
    return result


def _publish_assessment(
    supervisor: Supervisor,
    result: InferenceResult,
    csv_path: Path,
    dossier_path: Path,
    ledger_path: Path,
) -> None:
    destination = supervisor.store.root / "published" / "final-report"
    journal = PhaseJournal(
        supervisor.store.root / "journals" / "assessment" / "final-report.json",
        phase_id=f"{supervisor.spec.run_id}:assessment:final-report",
    )
    writer = atomic_artifact_writer(result, destination)
    try:
        bind_artifact_journal(journal, writer)
        if journal.state == "prepared":
            with Ledger(ledger_path) as assessment_ledger:
                ledger_digest = ledger_state_fingerprint(assessment_ledger)
            journal.advance(
                "ledger_committed", writes=[], appended=0, skipped=0, superseded=0,
                ledger_before=ledger_digest, ledger_after=ledger_digest,
            )
        if journal.state == "ledger_committed":
            journal.advance("artifacts_pending")
        if journal.state == "artifacts_pending":
            paths = dict(writer())
            hashes = {}
            for name, path in sorted(paths.items()):
                if Path(path).is_symlink() or not Path(path).is_file():
                    raise ResumeError(f"assessment artifact {name!r} was not safely published")
                hashes[name] = sha256_file(path)
            journal.advance("verified", artifacts=hashes)
        published = {
            name: destination / name
            for name in ("hit_triage_report.csv", "hit_triage_dossier.md")
        }
        expected = dict(journal.document.get("artifacts", {}))
        for name, path in published.items():
            if path.is_symlink() or not path.is_file() or sha256_file(path) != expected.get(name):
                raise ResumeError(f"verified assessment artifact {name!r} changed before commit")
        if journal.state == "verified":
            journal.advance("phase_committed")
        journal.require_committed()
        # The run-owned pair is committed atomically as one directory.
        # Caller-facing compatibility copies are replayable and precede the
        # manifest gate, so an interrupted copy never causes a second assessment.
        atomic_write_bytes(csv_path, published["hit_triage_report.csv"].read_bytes(), mode=0o644)
        atomic_write_bytes(dossier_path, published["hit_triage_dossier.md"].read_bytes(), mode=0o644)
        supervisor.mark_assessment_published(expected, final_snapshot_id=result.snapshot_id)
        _write_artifact_catalog(supervisor.store, _artifact_catalog(supervisor.store.root))
    except BaseException as exc:
        journal.fail(exc)
        raise


def _group_scopes(spec: RunSpec) -> dict[str, TargetScope]:
    targets = {target.target_domain_id: target for target in spec.target_scope.targets}
    output: dict[str, TargetScope] = {}
    for group, identifiers in spec.domain_group_map.groups.items():
        if all(identifier in targets for identifier in identifiers):
            output[group] = TargetScope(
                scope_id=f"curated-group:{spec.domain_group_map.version}:{group}",
                targets=tuple(targets[identifier] for identifier in sorted(identifiers)),
            )
    return output


def _grouped_batch(batch: CandidateBatch, group: str, *, request_key: str | None = None) -> CandidateBatch:
    """Give an exactly scoped cached result a unique auditable group identity."""
    suffix = request_key or group
    coverage = []
    for record in batch.coverage:
        status = record.status
        if record.coverage_proof is not None and batch.status in {"completed", "completed_empty"}:
            status = "completed_empty" if not batch.candidates else "completed"
        coverage.append(replace(
            record, coverage_id=f"{record.coverage_id}:{suffix}",
            domain_group=group if record.coverage_proof is not None else record.domain_group,
            status=status,
        ))
    return replace(
        batch,
        batch_id=f"{batch.batch_id}:{suffix}", tool="targeted-requery-acquisition",
        coverage=tuple(coverage), content_fingerprint="",
        retrieval_provenance={
            **batch.retrieval_provenance, "curated_domain_group": group,
            **({"requery_deduplication_key": request_key} if request_key else {}),
        },
    )


def _cached_requery_driver(
    request: RequeryRequest,
    paths: CanonicalInputPaths,
    context: WorkerContext,
) -> CandidateBatch:
    """Offline driver over the exact validated cache for one curated scope."""
    if request.source == "pdb":
        batch = cached_structure_candidates(
            paths.structure_store, target_scope=request.target_scope,
            coverage_proof=True, ledgered_only=True,
            domain_group=request.domain_group,
        )
    else:
        batch = cached_bioactivity_candidates(
            request.source, paths.chembl_dir, target_scope=request.target_scope,
            coverage_proof=True, ledgered_active_only=True,
            domain_group=request.domain_group,
        )
    if batch.status not in {"completed", "completed_empty"}:
        return batch
    return _grouped_batch(batch, request.domain_group, request_key=request.deduplication_key)


def _support_claims_from_matches(
    path: Path, *, motif_library_version: str,
) -> tuple[ChemotypeSupport, ...]:
    """Derive cited support, rejecting malformed nested match content."""
    try:
        return _support_claims_from_match_rows(
            path, motif_library_version=motif_library_version,
        )
    except (AttributeError, KeyError, TypeError) as exc:
        raise ValueError("match artefact is malformed for chemotype support") from exc


def _support_claims_from_match_rows(
    path: Path, *, motif_library_version: str,
) -> tuple[ChemotypeSupport, ...]:
    """Read only associations and evidence citations from the actual artifact."""
    grouped: dict[tuple[str, str, str], dict[str, dict[str, str]]] = {}
    for match in _load_match_rows_for_orchestration(path).values():
        library_version = str(match["library_version"])
        for motif in match.get("motifs", []):
            chemotype_id = str(motif["motif_id"])
            for set_record in match.get("sets", {}).values():
                for match_kind in ("containment", "mmp"):
                    for hit in set_record.get(match_kind, {}).get("hits", []):
                        for association in hit.get("associations", []):
                            target_id = str(association["target_domain_id"])
                            citations = [
                                dict(content_key(ref)) for ref in association.get("evidence_refs", [])
                                if ref.get("target_domain_id") == target_id
                            ]
                            if not citations:
                                continue
                            key = chemotype_id, library_version, target_id
                            support = grouped.setdefault(key, {})
                            for citation in citations:
                                support[fingerprint(citation)] = citation
    return tuple(
        ChemotypeSupport(
            chemotype_id=chemotype_id,
            chemotype_version=f"motif-library-v{library_version}",
            motif_library_version=motif_library_version,
            target_domain_id=target_id, support_rows=tuple(
                support[key] for key in sorted(support)
            ),
        )
        for (chemotype_id, library_version, target_id), support in sorted(grouped.items())
    )


def run_orchestrated(
    spec: RunSpec,
    paths: CanonicalInputPaths,
    *,
    store_root: str | Path = DEFAULT_RUN_ROOT,
    csv_path: str | Path,
    dossier_path: str | Path,
    ledger_path: str | Path | None = None,
    registry_path: str | Path | None = None,
    resume: bool = False,
    requery_driver: Callable[[RequeryRequest, WorkerContext], CandidateBatch] | None = None,
    allow_exact_inhouse_replay: bool = False,
) -> OrchestratedTriageResult:
    """Run/resume canonical orchestration, including bounded local feedback drivers.

    ``requery_driver`` is an optional deterministic local acquisition seam. The
    default reads only the exact validated committed cache for the requested
    curated scope; neither path receives a raw transport or ledger capability.
    ``allow_exact_inhouse_replay`` is reserved for an already populated private
    validation copy: an exactly equal current in-house batch is acknowledged
    without writes, while the normal duplicate/conflict refusals remain intact.
    """
    registry = ToolRegistry.load(worker_cap=spec.worker_cap)
    if resume:
        store = RunStore.reopen(
            root=store_root, run_id=spec.run_id, registry_fingerprint=registry.fingerprint,
        )
        if store.spec.fingerprint != spec.fingerprint:
            raise ResumeError("resume RunSpec differs from persisted private state")
    else:
        store = RunStore.create(spec, root=store_root, registry_fingerprint=registry.fingerprint)
    ledger = Path(ledger_path) if ledger_path is not None else store.root / "evidence" / "ledger.sqlite"
    registry_db = Path(registry_path) if registry_path is not None else store.root / "evidence" / "compounds.sqlite"
    base_paths = paths.as_dict()
    group_path = store.root / "inputs" / "domain_group_map.json"
    if not resume or not group_path.exists():
        # The document is deterministic from the fingerprint-checked RunSpec;
        # recreating it also closes a crash window before the first checkpoint.
        atomic_write_bytes(group_path, _json_bytes(spec.domain_group_map.to_dict()))
    input_paths = {**base_paths, "domain_group_map": group_path}
    input_versions = {**paths.versions(), "domain_group_map": spec.domain_group_map.version}
    initial_hashes = _input_hashes(input_paths)
    if dict(initial_hashes) != dict(spec.inputs):
        raise ResumeError("canonical immutable input hashes differ from the RunSpec")

    feedback = FeedbackController(store)
    missing_initial_checkpoint = False
    if resume:
        catalog = _reconcile_artifact_catalog(store)
        if store.checkpoint_path.exists():
            checkpoint = store.read_checkpoint()
            if not ledger.is_file():
                raise ResumeError("checkpoint ledger fingerprint cannot be verified without its database")
            store.validate_resume(
                checkpoint, ledger_path=ledger, artifact_paths=catalog,
                current_input_hashes=initial_hashes,
            )
            if checkpoint.checkpoint_id not in store.manifest.checkpoints:
                # Register only the validated pending ID. Reapplying the whole
                # checkpoint could roll back an authenticated journal suffix.
                store.update_manifest(checkpoints=(
                    *store.manifest.checkpoints, checkpoint.checkpoint_id,
                ))
        else:
            # A crash before the first checkpoint is recoverable only while the
            # durable state proves that no worker/request/publication was entered.
            progress = (
                store.manifest.checkpoints or store.manifest.child_runs
                or store.manifest.writes or store.manifest.artifacts
                or store.manifest.coverage or store.manifest.requests
                or store.manifest.requery_used or store.manifest.inference_reruns_used
                or store.trace_path.exists()
            )
            work_dirs = ("workers", "journals", "published", "snapshots", "requests")
            progress = progress or any((store.root / name).exists() for name in work_dirs)
            if progress:
                raise ResumeError("checkpoint is missing after durable run progress")
            if ledger.exists():
                with Ledger(ledger) as existing_ledger:
                    if existing_ledger.query(include_superseded=True):
                        raise ResumeError("missing initial checkpoint has unaccounted ledger evidence")
            missing_initial_checkpoint = True

    seed = load_seed(paths.seed)
    coordinator = CurationWriteCoordinator(
        ledger, registry_db, seed=seed, conflict_policy=spec.conflict_policy,
    )
    report_holder: dict[str, TriageReport] = {}
    final_snapshot: EvidenceSnapshot | None = None
    final_inputs: dict[str, Path] = {}
    group_scopes = _group_scopes(spec)

    def scoped_batch(batch: CandidateBatch, payload: Mapping[str, object], *, tool: str) -> CandidateBatch:
        group = payload.get("domain_group")
        if group is None:
            return batch
        return replace(_grouped_batch(batch, str(group)), tool=tool, content_fingerprint="")

    def cached_bioactivity(payload, context):
        scope = payload.get("target_scope") or spec.target_scope
        group = payload.get("domain_group")
        batch = cached_bioactivity_candidates(
            str(payload["source"]), payload["path"], target_scope=scope,
            ledgered_active_only=True,
            coverage_proof=group is not None,
            domain_group=str(group) if group is not None else None,
        )
        return scoped_batch(batch, payload, tool="cached-bioactivity-acquisition")

    def targeted_acquisition(payload, context):
        request = payload.get("request")
        if not isinstance(request, RequeryRequest):
            raise ResumeError("targeted acquisition requires its typed issued request")
        driver = requery_driver or (lambda issued, worker: _cached_requery_driver(issued, paths, worker))
        batch = driver(request, context)
        if not isinstance(batch, CandidateBatch):
            raise ResumeError("targeted driver did not return a typed CandidateBatch")
        if batch.source != request.source or batch.target_scope != request.target_scope:
            raise ResumeError("targeted driver changed the authorized source or target scope")
        coverage = tuple(replace(
            record,
            coverage_id=f"{record.coverage_id}:{request.deduplication_key}",
            domain_group=request.domain_group,
        ) for record in batch.coverage)
        batch = replace(
            batch, batch_id=f"{batch.batch_id}:{request.deduplication_key}",
            tool="targeted-requery-acquisition", coverage=coverage, content_fingerprint="",
            retrieval_provenance={
                **batch.retrieval_provenance,
                "requery_deduplication_key": request.deduplication_key,
                "curated_domain_group": request.domain_group,
            },
        )
        # Staging is private and durable before the supervisor can record a
        # successful terminal child. It is the replay source if caching the
        # controller response itself is interrupted.
        atomic_write_json(context.staging_dir / "candidate_batch.json", batch.to_dict(), safe=False)
        return batch

    def feedback_planner(payload, context):
        return plan_targeted_requeries(
            payload["claims"], payload["coverage"], group_map=spec.domain_group_map,
            group_scopes=group_scopes, query_scope=spec.query_scope,
            iteration=int(payload["iteration"]),
            allow_external_egress=spec.allow_external_egress,
        )

    adapters = {
        "cached_structure": lambda payload, context: scoped_batch(
            cached_structure_candidates(
                payload["path"], target_scope=payload.get("target_scope") or spec.target_scope,
                ledgered_only=True,
                coverage_proof=payload.get("domain_group") is not None,
                domain_group=(
                    str(payload["domain_group"])
                    if payload.get("domain_group") is not None else None
                ),
            ), payload, tool="cached-structure-acquisition",
        ),
        "cached_bioactivity": cached_bioactivity,
        "cached_observations": lambda payload, context: cached_observation_candidates(
            paths.observations, exact_lookup_path=paths.exact_lookup, target_scope=spec.target_scope,
        ),
        "cached_auxiliary": lambda payload, context: cached_auxiliary_candidates(
            paths.availability, target_scope=spec.target_scope,
        ),
        "targeted_requery": targeted_acquisition,
        "curation_write": coordinator.adapter,
        "feedback_planner": feedback_planner,
        "chemotype_inference": chemotype_inference,
        "homology_inference": homology_inference,
        "promiscuity_inference": promiscuity_inference,
        "triage_assessor": lambda payload, context: _assessor_adapter(
            final_snapshot, final_inputs, paths, report_holder,
        )(payload, context),
    }
    if resume and not missing_initial_checkpoint:
        store.reconcile_trace_suffix()
    supervisor = Supervisor(spec, registry, adapters, store=store)
    if not resume or missing_initial_checkpoint:
        _checkpoint(
            store, supervisor, feedback, phase="initialized",
            ledger_path=ledger, input_hashes=initial_hashes,
        )
    if resume and store.manifest.status not in {"completed", "cap_reached"}:
        # A fully validated incomplete/failed attempt may be retried. This state
        # transition happens only after all prefix and digest checks above.
        store.update_manifest(status="running", ended_at=None)

    def request_directory(request: RequeryRequest) -> Path:
        return store.root / "requests" / request.deduplication_key

    def cache_response(request: RequeryRequest, batch: CandidateBatch) -> CandidateBatch:
        atomic_write_json(request_directory(request) / "response.json", {
            "state": "completed", "request_id": request.request_id,
            "batch": batch.to_dict(),
        }, safe=False)
        return batch

    def merge_batch_metadata(batch: CandidateBatch) -> None:
        known = {record.coverage_id: record for record in store.manifest.coverage}
        additions = []
        for record in batch.coverage:
            if record.coverage_id in known:
                if known[record.coverage_id] != record:
                    raise ResumeError(f"coverage {record.coverage_id!r} changed on replay")
                continue
            additions.append(record)
            known[record.coverage_id] = record
        store.update_manifest(
            coverage=tuple((*store.manifest.coverage, *additions)),
            retrieval_provenance={
                **store.manifest.retrieval_provenance,
                batch.batch_id: batch.retrieval_provenance,
            },
            licences={**store.manifest.licences, **batch.licences},
        )

    def recover_staged_batch(request: RequeryRequest) -> CandidateBatch | None:
        payload = {"request": request}
        digest = fingerprint(payload)
        terminal = {
            event.child_run_id for event in store.traces()
            if event.phase == "acquisition" and event.tool == "targeted-requery-acquisition"
            and event.status != "started" and event.input_fingerprint == digest
        }
        children = sorted(
            (child for child in store.manifest.child_runs if child.child_run_id in terminal),
            key=lambda child: child.attempt, reverse=True,
        )
        for child in children:
            staged = store.root / "workers" / "acquisition" / child.child_run_id / "candidate_batch.json"
            if child.status in {"completed", "completed_empty"} and staged.is_file():
                try:
                    batch = CandidateBatch.from_dict(json.loads(staged.read_text(encoding="utf-8")))
                except (OSError, ValueError, TypeError, json.JSONDecodeError) as exc:
                    raise ResumeError("staged re-query response is malformed") from exc
                if batch.source != request.source or batch.target_scope != request.target_scope:
                    raise ResumeError("staged re-query response differs from its issued scope")
                return cache_response(request, batch)
        if any(child.status in {"failed", "refused"} for child in children):
            raise ResumeError("issued re-query has a terminal failed acquisition child")
        return None

    def transport(request: RequeryRequest) -> CandidateBatch:
        directory = request_directory(request)
        response_path = directory / "response.json"
        started_path = directory / "driver_started.json"
        if response_path.exists():
            try:
                document = json.loads(response_path.read_text(encoding="utf-8"))
                if document.get("state") != "completed":
                    raise ResumeError("issued re-query has a durable failed outcome")
                batch = CandidateBatch.from_dict(document["batch"])
            except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
                raise ResumeError("durable re-query response is malformed") from exc
            merge_batch_metadata(batch)
            return batch
        if started_path.exists():
            batch = recover_staged_batch(request)
            if batch is None:
                raise ResumeError("re-query driver outcome is uncertain; duplicate transport is refused")
            merge_batch_metadata(batch)
            return batch
        atomic_write_json(started_path, {
            "state": "driver_entered", "request": request.to_dict(),
        }, safe=False)
        outcome = supervisor.run_phase("acquisition", [
            Invocation("targeted-requery-acquisition", {"request": request}, attempt=request.iteration),
        ])
        outcome.require_success()
        if len(outcome.results) != 1 or not isinstance(outcome.results[0], CandidateBatch):
            raise ResumeError("targeted acquisition returned no typed candidate response")
        batch = cache_response(request, outcome.results[0])
        merge_batch_metadata(batch)
        return batch

    def request_checkpoint(issued: RequeryRequest) -> None:
        atomic_write_json(request_directory(issued) / "request.json", {
            "state": "issued", "request": issued.to_dict(),
        }, safe=False)
        _checkpoint(
            store, supervisor, feedback, phase=f"requery_{issued.iteration}_issued",
            ledger_path=ledger, input_hashes=initial_hashes,
        )

    def egress_guard(request: RequeryRequest) -> None:
        with CompoundRegistry(registry_db) as compounds:
            authorization = authorize_requery_egress(
                request, spec.query_scope, compounds,
                allow_external_egress=spec.allow_external_egress,
            )
        # The helper's public return contract calls this audit classification
        # ``authorization``. Do not put a credential-shaped key in the public
        # manifest; its recursive guard rejects that key by design.
        audit = dict(authorization)
        audit["egress_mode"] = audit.pop("authorization")
        store.update_manifest(retrieval_provenance={
            **store.manifest.retrieval_provenance,
            f"requery-authorization:{request.deduplication_key}": audit,
        })

    def checkpoint(phase: str) -> None:
        _checkpoint(
            store, supervisor, feedback, phase=phase,
            ledger_path=ledger, input_hashes=initial_hashes,
        )

    def execute_inference(iteration: int, *, request_key: str | None = None) -> EvidenceSnapshot:
        database = store.root / "snapshots" / (
            "inference.sqlite" if iteration == 0 else f"inference-rerun-{iteration}.sqlite"
        )
        snapshot = _materialize_or_verify(
            ledger, database, input_paths, input_versions, spec,
            expected_hashes=initial_hashes, journal_root=store.root / "journals",
        )
        if iteration:
            if store.manifest.inference_reruns_used < iteration:
                reserved = feedback.begin_inference_rerun(
                    evidence_changed=True, request_key=request_key,
                )
                if reserved != iteration:
                    raise ResumeError("inference-rerun reservation is not the requested next iteration")
            if (
                store.manifest.pending_requery_key != request_key
                or store.manifest.pending_requery_iteration != iteration
            ):
                raise ResumeError("inference rerun lacks its exact pending evidence lineage")
        else:
            feedback.begin_inference_rerun(initial=True)

        invocations = [
            Invocation(tool, {
                "snapshot": snapshot, "snapshot_id": snapshot.snapshot_id,
                "input_paths": input_paths, "universe_id": FIXTURE_UNIVERSE_ID,
            }, attempt=index)
            for index, tool in enumerate((
                "chemotype-inference", "homology-inference", "promiscuity-inference",
            ), 1)
        ]
        reconstructed = _resume_inference_results(supervisor, snapshot, input_paths)
        fresh_children = ()
        if len(reconstructed) != 3:
            pending = [item for item in invocations if item.tool not in reconstructed]
            fresh = supervisor.run_phase("inference", pending)
            fresh.require_success()
            reconstructed.update(_named_results(fresh))
            fresh_children = fresh.children
        children = []
        for invocation in invocations:
            recovered = _inference_children(
                supervisor, invocation.tool, snapshot, input_paths,
            )
            matching = [
                child for child in (*recovered, *fresh_children)
                if child.tool == invocation.tool
            ]
            if not matching:
                raise ResumeError(f"inference barrier lacks a terminal {invocation.tool} child")
            children.append(max(matching, key=lambda child: (child.attempt, child.child_run_id)))
        inference = PhaseOutcome(
            "inference",
            tuple(reconstructed[invocation.tool] for invocation in invocations),
            tuple(children),
        )
        supervisor.close_inference(inference, snapshot_id=snapshot.snapshot_id)
        on_disk_artifacts = {
            name: sha256_file(path)
            for name, path in _artifact_catalog(store.root).items()
        }
        if on_disk_artifacts == store.manifest.artifacts:
            checkpoint(f"inference_{iteration}")
        if not supervisor.manifest.inference_publications_committed:
            # Journal-only artifacts are resumed and merged before the next
            # checkpoint; otherwise the catalog/manifest comparison above
            # would fail closed on a legitimate post-publication crash.
            results = reconstructed
            _publish_inference(
                supervisor, coordinator, results, snapshot, input_paths, iteration=iteration,
            )
            checkpoint(f"inference_{iteration}_publication")
        return snapshot

    def mark_requery_processed(key: str) -> None:
        store.update_manifest(
            pending_requery_key=None, pending_requery_iteration=None,
            processed_requery_keys=tuple(sorted((*store.manifest.processed_requery_keys, key))),
            inference_publications_committed=store.manifest.inference_publications_committed,
        )
        checkpoint("requery_processed")

    def publish_requery(request: RequeryRequest, batch: CandidateBatch) -> bool:
        if store.manifest.pending_requery_key not in {None, request.deduplication_key}:
            raise ResumeError("another re-query already owns the feedback transition")
        store.update_manifest(
            pending_requery_key=request.deduplication_key,
            pending_requery_iteration=None,
        )
        outcome = supervisor.run_phase("curation", [Invocation("curation-write-coordinator", {
            "kind": "candidate", "batch": batch,
            "journal_path": str(store.root / "journals" / "requery" / f"{request.deduplication_key}.json"),
        }, attempt=request.iteration)])
        outcome.require_success()
        if len(outcome.results) != 1 or not hasattr(outcome.results[0], "phase_committed"):
            raise ResumeError("re-query curation returned no typed publication outcome")
        publication = outcome.results[0]
        if not publication.phase_committed:
            raise ResumeError("re-query publication is not committed")
        _record_ledger_conflicts(store, ledger)
        checkpoint(f"requery_{request.iteration}_publication")
        return bool(publication.appended or publication.superseded)

    try:
        if store.manifest.status == "cap_reached":
            raise CapReachedError("run has already reached a feedback cap")
        if store.manifest.status == "completed":
            inference_database = store.root / "snapshots" / (
                "inference.sqlite" if store.manifest.inference_reruns_used == 0
                else f"inference-rerun-{store.manifest.inference_reruns_used}.sqlite"
            )
            inference_snapshot = _snapshot_from_sidecar(inference_database)
            if store.manifest.inference_snapshot_id != inference_snapshot.snapshot_id:
                raise ResumeError("completed resume inference snapshot differs from its sidecar")
            verify_snapshot(inference_snapshot, input_paths=input_paths)
            final_snapshot = _snapshot_from_sidecar(store.root / "snapshots" / "final.sqlite")
            if store.manifest.final_snapshot_id != final_snapshot.snapshot_id:
                raise ResumeError("completed resume final snapshot differs from the manifest")
            final_inputs = {
                **input_paths,
                **_assessment_artifact_paths(store, iteration=store.manifest.inference_reruns_used),
            }
            verify_snapshot(final_snapshot, input_paths=final_inputs)
            _verify_snapshot_ledger_suffix(final_snapshot, ledger, None)
            if _resume_assessment_result(supervisor, final_snapshot, final_inputs) is None:
                raise ResumeError("completed resume lacks its exact assessment result")
            with Ledger(ledger) as final_ledger:
                validate_manifest_writes(store.manifest, final_ledger)
            try:
                persisted_evaluation = json.loads(store.evaluation_path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as exc:
                raise ResumeError("completed resume evaluation is missing or malformed") from exc
            if not isinstance(persisted_evaluation, dict):
                raise ResumeError("completed resume evaluation is not a JSON object")
            recomputed = evaluate_offline_run(
                store.manifest, store.traces(),
                snapshot_ids=[store.manifest.inference_snapshot_id]
                if store.manifest.inference_snapshot_id else None,
                final_snapshot_id=final_snapshot.snapshot_id,
            )
            if not recomputed["passed"] or persisted_evaluation != recomputed:
                raise ResumeError("completed resume evaluation differs from recomputed offline evidence")
            report = _build_report(final_snapshot, final_inputs, paths)
            published = store.root / "published" / "final-report"
            atomic_write_bytes(Path(csv_path), (published / "hit_triage_report.csv").read_bytes(), mode=0o644)
            atomic_write_bytes(Path(dossier_path), (published / "hit_triage_dossier.md").read_bytes(), mode=0o644)
            return OrchestratedTriageResult(
                report, Path(csv_path), Path(dossier_path), store.manifest,
                ledger, registry_db, final_snapshot.snapshot_id,
            )

        if not {"acquisition", "curation"}.issubset(store.manifest.completed_phases):
            invocations = [
                Invocation("cached-structure-acquisition", {"path": paths.structure_store}, attempt=1),
                Invocation("cached-bioactivity-acquisition", {"source": "chembl", "path": paths.chembl_dir}, attempt=2),
                Invocation("cached-observation-acquisition", {}, attempt=3),
                Invocation("cached-auxiliary-acquisition", {}, attempt=4),
            ]
            attempt = 5
            for group, scope in sorted(group_scopes.items()):
                for tool, payload in (
                    ("cached-structure-acquisition", {"path": paths.structure_store}),
                    ("cached-bioactivity-acquisition", {"source": "chembl", "path": paths.chembl_dir}),
                ):
                    invocations.append(Invocation(tool, {
                        **payload, "target_scope": scope, "domain_group": group,
                    }, attempt=attempt))
                    attempt += 1
            replayed = [_resume_candidate_batch(supervisor, item) for item in invocations]
            pending = [item for item, saved in zip(invocations, replayed) if saved is None]
            executed = supervisor.run_phase("acquisition", pending) if pending else None
            fresh = iter(zip(executed.results, executed.children)) if executed is not None else iter(())
            recovered_results = []
            recovered_children = []
            for saved in replayed:
                batch, child = saved if saved is not None else next(fresh)
                recovered_results.append(batch)
                recovered_children.append(child)
            acquisitions = PhaseOutcome(
                "acquisition", tuple(recovered_results), tuple(recovered_children),
            )
            acquisitions.require_success()
            prepared = prepare_screen_batch(load_disclosed_hit_batch(paths.screen_extract), seed)
            write_invocations = [
                Invocation("curation-write-coordinator", {
                    "kind": "candidate", "batch": batch,
                    "journal_path": str(store.root / "journals" / "acquisition" / f"{batch.batch_id.replace(':', '_')}.json"),
                }, attempt=index)
                for index, batch in enumerate(acquisitions.results, 1)
            ]
            inhouse_payload = {
                "kind": "prepared_inhouse", "prepared": prepared,
                "journal_path": str(store.root / "journals" / "acquisition" / "prepared_inhouse.json"),
            }
            if allow_exact_inhouse_replay:
                inhouse_payload["allow_exact_replay"] = True
            write_invocations.append(Invocation("curation-write-coordinator", inhouse_payload,
                                                attempt=len(write_invocations) + 1))
            writes = supervisor.run_phase("curation", write_invocations)
            writes.require_success()
            supervisor.close_acquisition(writes)
            _record_ledger_conflicts(store, ledger)
            checkpoint("acquisition_curation")

        if store.manifest.inference_snapshot_id is None:
            execute_inference(0)
        elif not store.manifest.inference_publications_committed and store.manifest.pending_requery_key is None:
            initial_snapshot = _snapshot_from_sidecar(store.root / "snapshots" / "inference.sqlite")
            if initial_snapshot.snapshot_id != store.manifest.inference_snapshot_id:
                raise ResumeError("initial snapshot ID differs from durable manifest")
            execute_inference(0)

        while not supervisor.manifest.feedback_terminal:
            pending_key = store.manifest.pending_requery_key
            pending_iteration = store.manifest.pending_requery_iteration
            if pending_iteration is not None:
                if not store.manifest.inference_publications_committed:
                    execute_inference(pending_iteration, request_key=pending_key)
                mark_requery_processed(str(pending_key))
                continue

            # A completed request without an evidence-triggered rerun is finalized
            # before deriving the next deterministic plan from the latest pass.
            if pending_key is not None:
                request = next(
                    (item for item in store.manifest.requests if item.deduplication_key == pending_key),
                    None,
                )
                if request is None:
                    raise ResumeError("pending re-query has no issued request")
                batch = transport(request)
                evidence_changed = publish_requery(request, batch)
                if evidence_changed:
                    execute_inference(
                        store.manifest.inference_reruns_used + 1,
                        request_key=request.deduplication_key,
                    )
                else:
                    mark_requery_processed(request.deduplication_key)
                continue

            iteration = store.manifest.inference_reruns_used
            claims = _support_claims_from_matches(
                _assessment_artifact_paths(store, iteration=iteration)["match_artifact"],
                motif_library_version=spec.motif_library_version,
            )
            plan_outcome = supervisor.run_phase("feedback", [Invocation("curated-feedback-planner", {
                "claims": claims, "coverage": store.manifest.coverage,
                "iteration": store.manifest.requery_used + 1,
            }, attempt=store.manifest.requery_used + 1)])
            plan_outcome.require_success()
            plan = plan_outcome.results[0]
            store.update_manifest(feedback_notes=tuple(plan.notes))

            # A crash after issuing but before pending-state reconciliation leaves
            # an unprocessed request. Recover its typed local outcome instead of
            # issuing a replacement (and never reset its consumed iteration).
            unprocessed = [
                request for request in store.manifest.requests
                if request.deduplication_key not in store.manifest.processed_requery_keys
            ]
            if unprocessed:
                request = min(unprocessed, key=lambda item: (item.iteration, item.deduplication_key))
                request_checkpoint(request)
                batch = transport(request)
                store.update_manifest(pending_requery_key=request.deduplication_key)
                evidence_changed = publish_requery(request, batch)
                if evidence_changed:
                    execute_inference(
                        store.manifest.inference_reruns_used + 1,
                        request_key=request.deduplication_key,
                    )
                else:
                    mark_requery_processed(request.deduplication_key)
                continue

            candidates = [
                request for request in plan.requests
                if request.deduplication_key not in feedback.issued_request_keys
            ]
            if not candidates:
                supervisor.close_feedback()
                checkpoint("feedback")
                break
            issued = feedback.issue_requery(
                candidates[0], transport, egress_guard=egress_guard,
                request_checkpoint=request_checkpoint,
            )
            if issued.status in {"failed", "refused"} or not isinstance(issued.result, CandidateBatch):
                from .errors import AuthorizationError
                raise AuthorizationError(issued.error or "targeted acquisition did not complete")
            store.update_manifest(pending_requery_key=issued.request.deduplication_key)
            evidence_changed = publish_requery(issued.request, issued.result)
            if evidence_changed:
                execute_inference(
                    store.manifest.inference_reruns_used + 1,
                    request_key=issued.request.deduplication_key,
                )
            else:
                mark_requery_processed(issued.request.deduplication_key)

        final_iteration = store.manifest.inference_reruns_used
        final_database = store.root / "snapshots" / "final.sqlite"
        derived_paths = _assessment_artifact_paths(store, iteration=final_iteration)
        final_inputs = {**input_paths, **derived_paths}
        final_versions = {
            **input_versions, "match_artifact": "chemotype-derived-v1",
            "homology_artifact": "homology-derived-v1", "recurrence_artifact": "recurrence-derived-v1",
        }
        final_snapshot = _materialize_or_verify(
            ledger, final_database, final_inputs, final_versions, spec,
            expected_hashes=initial_hashes,
        )
        assessment_result = _resume_assessment_result(
            supervisor, final_snapshot, final_inputs,
        )
        if assessment_result is not None:
            report_holder["report"] = _build_report(final_snapshot, final_inputs, paths)
        else:
            assessment = supervisor.assess(Invocation("triage-assessor", {
                "snapshot": final_snapshot, "snapshot_id": final_snapshot.snapshot_id,
                "input_paths": final_inputs,
            }))
            assessment.require_success()
            assessment_result = assessment.results[0]
            if not isinstance(assessment_result, InferenceResult):
                raise ResumeError("assessor returned no typed artifact envelope")
        _publish_assessment(
            supervisor, assessment_result, Path(csv_path), Path(dossier_path), ledger,
        )
        with Ledger(ledger) as final_ledger:
            validate_manifest_writes(supervisor.manifest, final_ledger)
        evaluation = supervisor.finish(
            inference_snapshot_id=supervisor.manifest.inference_snapshot_id,
            final_snapshot_id=final_snapshot.snapshot_id,
        )
        if not evaluation["passed"]:
            raise ResumeError("offline execution evaluation failed: " + "; ".join(evaluation["errors"]))
        checkpoint("completed")
        return OrchestratedTriageResult(
            report_holder["report"], Path(csv_path), Path(dossier_path), store.manifest,
            ledger, registry_db, final_snapshot.snapshot_id,
        )
    except CapReachedError:
        raise
    except BaseException:
        # An append/derived artifact without its verified publication gate is an
        # incomplete, resumable run; no failed barrier can reach the assessor.
        if store.manifest.status not in {"failed", "cap_reached", "completed"}:
            store.update_manifest(status="incomplete")
        elif store.manifest.status == "failed" and store.manifest.writes:
            store.update_manifest(status="incomplete")
        raise

__all__ = [
    "CanonicalInputPaths", "DEFAULT_RUN_ROOT", "OrchestratedTriageResult",
    "make_canonical_spec", "run_orchestrated",
]
