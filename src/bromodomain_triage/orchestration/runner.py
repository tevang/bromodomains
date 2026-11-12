"""Canonical cached-input orchestration with validated, idempotent resume.

The legacy :func:`run_triage_report` remains independent. This runner composes
existing candidate/curation, inference and assessment seams through the native
supervisor, writes only beneath its run root until final publication, and never
uses a transport or external tracing service.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

from bromodomain_triage.chemotypes import census as census_module
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, load_library
from bromodomain_triage.chemotypes.matches import (
    FIXTURE_HITS_CSV,
    FIXTURE_UNIVERSE_ID,
)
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
from .errors import CapReachedError, ResumeError
from .feedback import FeedbackController
from .inference import chemotype_inference, homology_inference, promiscuity_inference
from .models import (
    Checkpoint,
    DomainGroupMap,
    EvidenceSnapshot,
    InferenceResult,
    POLICY_DEFAULT,
    QueryScope,
    RunManifest,
    RunSpec,
)
from .persistence import (
    RunStore,
    atomic_write_bytes,
    atomic_write_json,
    ledger_state_fingerprint,
    sha256_file,
    validate_manifest_writes,
)
from .publication import CurationWriteCoordinator, atomic_artifact_writer
from .registry import ToolRegistry
from .snapshot import hash_input_path, materialize_snapshot, verify_snapshot
from .supervisor import Invocation, PhaseOutcome, Supervisor, WorkerContext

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


def _materialize_or_verify(
    ledger_path: Path,
    database: Path,
    input_paths: Mapping[str, Path],
    input_versions: Mapping[str, str],
    spec: RunSpec,
    *,
    expected_hashes: Mapping[str, str] | None = None,
) -> EvidenceSnapshot:
    if database.exists():
        snapshot = _snapshot_from_sidecar(database)
        verify_snapshot(snapshot, input_paths=input_paths)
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
        if path.name in output:
            raise ResumeError("published artifact filenames are not unique")
        output[path.name] = path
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


def _named_results(outcome: PhaseOutcome) -> dict[str, InferenceResult]:
    return {
        result.tool: result for result in outcome.results
        if isinstance(result, InferenceResult)
    }


def _resume_inference_results(
    supervisor: Supervisor, snapshot: EvidenceSnapshot,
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
        children = [
            child for child in supervisor.manifest.child_runs
            if child.phase == "inference" and child.tool == tool and child.status == "completed"
        ]
        if len(children) != 1:
            raise ResumeError(f"cannot reconstruct completed {tool} output for resume")
        staging = supervisor.store.root / "workers" / "inference" / children[0].child_run_id
        result = InferenceResult(
            snapshot_id=snapshot.snapshot_id, tool=tool, rows=(),
            artifacts={
                "public": [str(staging / name) for name in public_names],
                "private": [str(staging / name) for name in private_names],
            }, status="completed",
        )
        for name in (*public_names, *private_names):
            if not (staging / name).is_file():
                raise ResumeError(f"completed {tool} staged output {name!r} is missing")
        output[tool] = result
    return output


def _publish_inference(
    supervisor: Supervisor,
    coordinator: CurationWriteCoordinator,
    results: Mapping[str, InferenceResult],
) -> None:
    destinations = {
        "chemotype-inference": supervisor.store.root / "published" / "chemotype",
        "homology-inference": supervisor.store.root / "published" / "homology",
        "promiscuity-inference": supervisor.store.root / "published" / "promiscuity",
    }
    invocations = []
    for index, tool in enumerate(( "chemotype-inference", "promiscuity-inference", "homology-inference"), 1):
        kind = "homology" if tool == "homology-inference" else "derived"
        child = next(
            child for child in supervisor.manifest.child_runs
            if child.phase == "inference" and child.tool == tool and child.status == "completed"
        )
        invocations.append(Invocation("curation-write-coordinator", {
            "kind": kind, "result": results[tool],
            "journal_path": str(supervisor.store.root / "journals" / "inference" / f"{child.child_run_id}.json"),
            "artifact_destination": str(destinations[tool]),
        }, attempt=100 + index))
    outcome = supervisor.run_phase("curation", invocations)
    outcome.require_success()
    supervisor.mark_inference_published(outcome.results)


def _assessment_artifact_paths(store: RunStore) -> dict[str, Path]:
    return {
        "match_artifact": store.root / "published" / "chemotype" / "matches.jsonl",
        "homology_artifact": store.root / "published" / "homology",
        "recurrence_artifact": store.root / "published" / "promiscuity" / "recurrence.json",
    }


def _build_report(
    snapshot: EvidenceSnapshot,
    input_paths: Mapping[str, Path],
    paths: CanonicalInputPaths,
) -> TriageReport:
    verify_snapshot(snapshot, input_paths=input_paths)
    match_rows = load_match_rows(input_paths["match_artifact"])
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
        match_rows = load_match_rows(input_paths["match_artifact"])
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


def _publish_assessment(
    supervisor: Supervisor,
    result: InferenceResult,
    csv_path: Path,
    dossier_path: Path,
) -> None:
    writer = atomic_artifact_writer(result, supervisor.store.root / "published" / "final-report")
    published = writer()
    # The run-owned pair is committed atomically as one directory. Caller-facing
    # compatibility copies follow atomically per file before the completion gate.
    atomic_write_bytes(csv_path, published["hit_triage_report.csv"].read_bytes(), mode=0o644)
    atomic_write_bytes(dossier_path, published["hit_triage_dossier.md"].read_bytes(), mode=0o644)
    hashes = {name: sha256_file(path) for name, path in published.items()}
    supervisor.mark_assessment_published(hashes)
    _write_artifact_catalog(supervisor.store, _artifact_catalog(supervisor.store.root))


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
) -> OrchestratedTriageResult:
    """Run or resume the additive cached-input canonical orchestration."""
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
    if not resume:
        atomic_write_bytes(group_path, _json_bytes(spec.domain_group_map.to_dict()))
    input_paths = {**base_paths, "domain_group_map": group_path}
    input_versions = {**paths.versions(), "domain_group_map": spec.domain_group_map.version}
    initial_hashes = _input_hashes(input_paths)
    if dict(initial_hashes) != dict(spec.inputs):
        raise ResumeError("canonical immutable input hashes differ from the RunSpec")
    catalog = _read_artifact_catalog(store) if resume else {}
    feedback = FeedbackController(store)
    if resume:
        checkpoint = store.read_checkpoint()
        store.validate_resume(
            checkpoint, ledger_path=ledger, artifact_paths=catalog,
            current_input_hashes=initial_hashes,
        )
    seed = load_seed(paths.seed)
    coordinator = CurationWriteCoordinator(ledger, registry_db, seed=seed)
    report_holder: dict[str, TriageReport] = {}
    final_snapshot: EvidenceSnapshot | None = None
    final_inputs: dict[str, Path] = {}

    def cached_bioactivity(payload, context):
        return cached_bioactivity_candidates(
            str(payload["source"]), payload["path"], target_scope=spec.target_scope,
            ledgered_active_only=True,
        )

    adapters = {
        "cached_structure": lambda payload, context: cached_structure_candidates(
            payload["path"], target_scope=spec.target_scope, ledgered_only=True,
        ),
        "cached_bioactivity": cached_bioactivity,
        "cached_observations": lambda payload, context: cached_observation_candidates(
            paths.observations, exact_lookup_path=paths.exact_lookup, target_scope=spec.target_scope,
        ),
        "cached_auxiliary": lambda payload, context: cached_auxiliary_candidates(
            paths.availability, target_scope=spec.target_scope,
        ),
        "curation_write": coordinator.adapter,
        "chemotype_inference": chemotype_inference,
        "homology_inference": homology_inference,
        "promiscuity_inference": promiscuity_inference,
        "triage_assessor": lambda payload, context: _assessor_adapter(
            final_snapshot, final_inputs, paths, report_holder,
        )(payload, context),
    }
    supervisor = Supervisor(spec, registry, adapters, store=store)
    try:
        if store.manifest.status == "completed":
            final_snapshot = _snapshot_from_sidecar(store.root / "snapshots" / "final.sqlite")
            final_inputs = {**input_paths, **_assessment_artifact_paths(store)}
            final_versions = {**input_versions, "match_artifact": "chemotype-derived-v1", "homology_artifact": "homology-derived-v1", "recurrence_artifact": "recurrence-derived-v1"}
            report = _build_report(final_snapshot, final_inputs, paths)
            return OrchestratedTriageResult(
                report, Path(csv_path), Path(dossier_path), store.manifest,
                ledger, registry_db, final_snapshot.snapshot_id,
            )

        if not {"acquisition", "curation"}.issubset(store.manifest.completed_phases):
            acquisitions = supervisor.run_phase("acquisition", [
                Invocation("cached-structure-acquisition", {"path": paths.structure_store}, attempt=1),
                Invocation("cached-bioactivity-acquisition", {"source": "chembl", "path": paths.chembl_dir}, attempt=2),
                Invocation("cached-observation-acquisition", {}, attempt=3),
                Invocation("cached-auxiliary-acquisition", {}, attempt=4),
            ])
            acquisitions.require_success()
            prepared = prepare_screen_batch(load_disclosed_hit_batch(paths.screen_extract), seed)
            write_invocations = [
                Invocation("curation-write-coordinator", {
                    "kind": "candidate", "batch": batch,
                    "journal_path": str(store.root / "journals" / "acquisition" / f"{batch.batch_id.replace(':', '_')}.json"),
                }, attempt=index)
                for index, batch in enumerate(acquisitions.results, 1)
            ]
            write_invocations.append(Invocation("curation-write-coordinator", {
                "kind": "prepared_inhouse", "prepared": prepared,
                "journal_path": str(store.root / "journals" / "acquisition" / "prepared_inhouse.json"),
            }, attempt=len(write_invocations) + 1))
            writes = supervisor.run_phase("curation", write_invocations)
            writes.require_success()
            supervisor.close_acquisition(writes)
            _checkpoint(store, supervisor, feedback, phase="acquisition_curation", ledger_path=ledger, input_hashes=initial_hashes)
        else:
            catalog = _read_artifact_catalog(store)

        if supervisor.manifest.inference_snapshot_id is None:
            feedback.begin_inference_rerun(initial=True)
            inference_snapshot = materialize_snapshot(
                ledger, store.root / "snapshots" / "inference.sqlite",
                input_paths=input_paths, input_versions=input_versions,
                motif_library_version=spec.motif_library_version,
                coverage=store.manifest.coverage,
                expected_input_hashes=initial_hashes,
            )
            invocations = [
                Invocation(tool, {
                    "snapshot": inference_snapshot, "snapshot_id": inference_snapshot.snapshot_id,
                    "input_paths": input_paths, "universe_id": FIXTURE_UNIVERSE_ID,
                }, attempt=index)
                for index, tool in enumerate((
                    "chemotype-inference", "homology-inference", "promiscuity-inference",
                ), 1)
            ]
            inference = supervisor.run_phase("inference", invocations)
            inference.require_success()
            supervisor.close_inference(inference, snapshot_id=inference_snapshot.snapshot_id)
            results = _named_results(inference)
            _checkpoint(store, supervisor, feedback, phase="inference", ledger_path=ledger, input_hashes=initial_hashes)
        else:
            inference_snapshot = _snapshot_from_sidecar(store.root / "snapshots" / "inference.sqlite")
            verify_snapshot(inference_snapshot, input_paths=input_paths)
            if inference_snapshot.snapshot_id != supervisor.manifest.inference_snapshot_id:
                raise ResumeError("inference snapshot ID differs from durable manifest")
            results = _resume_inference_results(supervisor, inference_snapshot)

        if not supervisor.manifest.inference_publications_committed:
            _publish_inference(supervisor, coordinator, results)
            _checkpoint(store, supervisor, feedback, phase="inference_publication", ledger_path=ledger, input_hashes=initial_hashes)

        if not supervisor.manifest.feedback_terminal:
            # The canonical map is deliberately ungrouped and therefore cannot
            # generate a live request. Other explicit maps still close normally
            # only after all eligible work has been driven by the caller.
            if spec.domain_group_map.groups:
                raise ResumeError("canonical grouped feedback requires explicit request drivers")
            supervisor.close_feedback()
            _checkpoint(store, supervisor, feedback, phase="feedback", ledger_path=ledger, input_hashes=initial_hashes)

        final_database = store.root / "snapshots" / "final.sqlite"
        derived_paths = _assessment_artifact_paths(store)
        final_inputs = {**input_paths, **derived_paths}
        final_versions = {
            **input_versions, "match_artifact": "chemotype-derived-v1",
            "homology_artifact": "homology-derived-v1", "recurrence_artifact": "recurrence-derived-v1",
        }
        final_snapshot = _materialize_or_verify(
            ledger, final_database, final_inputs, final_versions, spec,
            expected_hashes=initial_hashes,
        )
        assessment_children = [
            child for child in supervisor.manifest.child_runs
            if child.phase == "assessment" and child.status == "completed"
        ]
        if assessment_children:
            if len(assessment_children) != 1:
                raise ResumeError("assessment child and publication gates are inconsistent")
            child = assessment_children[0]
            staging = store.root / "workers" / "assessment" / child.child_run_id
            assessment_result = InferenceResult(
                snapshot_id=final_snapshot.snapshot_id, tool="triage-assessor", rows=(),
                artifacts={"public": [str(staging / "hit_triage_report.csv"), str(staging / "hit_triage_dossier.md")], "private": []},
                status="completed",
            )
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
        _publish_assessment(supervisor, assessment_result, Path(csv_path), Path(dossier_path))
        with Ledger(ledger) as final_ledger:
            validate_manifest_writes(supervisor.manifest, final_ledger)
        evaluation = supervisor.finish()
        if not evaluation["passed"]:
            raise ResumeError("offline execution evaluation failed: " + "; ".join(evaluation["errors"]))
        _checkpoint(store, supervisor, feedback, phase="completed", ledger_path=ledger, input_hashes=initial_hashes)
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
