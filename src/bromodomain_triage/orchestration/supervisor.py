"""Native deterministic phase DAG with bounded, isolated worker execution."""
from __future__ import annotations

import hashlib
import threading
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from pathlib import Path

from .errors import AuthorizationError, OrchestrationError, RegistryError, SnapshotError
from .models import (
    CandidateBatch,
    ChildOutcome,
    InferenceResult,
    RunManifest,
    RunSpec,
    TraceEvent,
    content_key,
    fingerprint,
)
from .persistence import RunStore, atomic_write_json, evaluate_offline_run, sha256_file
from .registry import PHASES, ToolRegistry, validate_worker_cap


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


@dataclass(frozen=True)
class WorkerContext:
    """The only mutable local context a worker receives."""

    run_id: str
    child_run_id: str
    phase: str
    attempt: int
    staging_dir: Path
    snapshot_input: Mapping[str, object] | None = None


@dataclass(frozen=True)
class Invocation:
    tool: str
    payload: object
    attempt: int = 0

    def __post_init__(self) -> None:
        if self.attempt < 0:
            raise ValueError("invocation attempt must be non-negative")


Adapter = Callable[[object, WorkerContext], object]


@dataclass(frozen=True)
class PhaseOutcome:
    phase: str
    results: tuple[object, ...]
    children: tuple[ChildOutcome, ...]

    @property
    def succeeded(self) -> bool:
        return all(child.status in {"completed", "completed_empty", "zero_rows"} for child in self.children)

    def require_success(self) -> None:
        if not self.succeeded:
            failures = [f"{child.tool}:{child.status}" for child in self.children if child.status not in {"completed", "completed_empty", "zero_rows"}]
            raise OrchestrationError(
                f"phase {self.phase!r} is not a completed barrier: {', '.join(failures)}"
            )


def _result_fingerprint(result: object) -> str:
    """Exclude worker paths/local ledger UUIDs/timestamps from logical output."""
    if isinstance(result, InferenceResult):
        artifacts = result.artifacts.get("public", [])
        hashes = []
        if isinstance(artifacts, list):
            for item in artifacts:
                path = Path(str(item))
                if path.is_symlink() or not path.is_file():
                    raise SnapshotError("inference public artifact is absent or a symlink")
                hashes.append({"name": path.name, "sha256": sha256_file(path)})
        stable_rows = []
        for row in result.rows:
            try:
                stable_rows.append(content_key(row))
            except Exception as exc:
                raise SnapshotError("inference result contains a non-stable evidence row") from exc
        return fingerprint({
            "snapshot_id": result.snapshot_id, "tool": result.tool,
            "status": result.status, "rows": stable_rows, "public_content": hashes,
            "error_type": result.error.split(":", 1)[0] if result.error else None,
        })
    # Candidate batches and assessment summaries carry no assigned local ledger
    # IDs. Publication outcomes normalize their WriteRecords below by protocol.
    normalizer = getattr(result, "logical_output", None)
    if callable(normalizer):
        return fingerprint(normalizer())
    return fingerprint(result)


class Supervisor:
    """Only this object advances phases and serializes manifest/trace updates."""

    def __init__(
        self,
        spec: RunSpec,
        registry: ToolRegistry,
        adapters: Mapping[str, Adapter],
        *,
        store: RunStore,
    ) -> None:
        validate_worker_cap(spec.worker_cap)
        if spec.registry_version != registry.registry_version:
            raise RegistryError("run specification and loaded registry versions differ")
        if spec.worker_cap != registry.worker_cap:
            raise RegistryError("run specification and registry worker caps differ")
        self.spec = spec
        self.registry = registry
        self.adapters = dict(adapters)
        self.store = store
        self._sequence = len(store.traces())
        self._children = list(store.manifest.child_runs)
        if not self._children:
            self.store.update_manifest(
                status="running",
                tool_versions={tool.name: tool.adapter_version for tool in registry.tools},
            )
        self._closed_phases: set[str] = set(store.manifest.completed_phases)
        self._feedback_terminal = store.manifest.feedback_terminal or not bool(spec.requery_cap or spec.inference_rerun_cap)
        self._active = 0
        self._active_lock = threading.Lock()
        self._inference_snapshot_id: str | None = store.manifest.inference_snapshot_id
        self._inference_publications_committed = store.manifest.inference_publications_committed
        self._assessment_publications_committed = store.manifest.assessment_publication_committed

    @property
    def manifest(self) -> RunManifest:
        return self.store.manifest

    def _child_id(self, tool: str, phase: str, attempt: int) -> str:
        logical = f"{self.spec.run_id}\0{phase}\0{tool}\0{attempt}"
        return "child-" + hashlib.sha256(logical.encode()).hexdigest()[:24]

    def _span(self, identity: str) -> str:
        return "span-" + hashlib.sha256(identity.encode()).hexdigest()[:20]

    def _event(
        self, child: ChildOutcome, *, status: str, started_at: str, ended_at: str,
        input_fingerprint: str,
    ) -> TraceEvent:
        self._sequence += 1
        return TraceEvent(
            event_id="", parent_run_id=self.spec.run_id, child_run_id=child.child_run_id,
            parent_span_id=self._span("parent:" + self.spec.run_id),
            child_span_id=self._span("child:" + child.child_run_id), tool=child.tool,
            phase=child.phase, attempt=child.attempt, status=status,
            started_at=started_at, ended_at=ended_at,
            input_fingerprint=input_fingerprint,
            output_fingerprint=child.output_fingerprint,
            refusal_fingerprint=child.refusal_fingerprint, sequence=self._sequence,
        )

    def _record_children(
        self, outcomes: Sequence[tuple[ChildOutcome, str, str, str]],
    ) -> None:
        """Persist start/terminal pairs in invocation order, never completion order."""
        events: list[TraceEvent] = []
        for child, started, ended, input_digest in outcomes:
            events.append(self._event(
                child, status="started", started_at=started, ended_at=started,
                input_fingerprint=input_digest,
            ))
            events.append(self._event(
                child, status=child.status, started_at=started, ended_at=ended,
                input_fingerprint=input_digest,
            ))
        for event in events:
            self.store.append_trace(event)
        self._children.extend(child for child, _, _, _ in outcomes)
        self.store.update_manifest(child_runs=tuple(self._children))

    @staticmethod
    def _status_for_result(result: object) -> str:
        if isinstance(result, CandidateBatch):
            return result.status if result.status in {"completed", "completed_empty"} else "failed"
        if isinstance(result, InferenceResult):
            return result.status
        if hasattr(result, "zero_rows") and bool(getattr(result, "zero_rows")):
            return "zero_rows"
        return "completed"

    def run_phase(self, phase: str, invocations: Sequence[Invocation]) -> PhaseOutcome:
        """Preflight every call, then execute independent work with real overlap.

        Curation is intentionally serialized by its declared non-parallel tool;
        acquisition and inference use the configured 1--4 worker pool.
        """
        if phase not in PHASES:
            raise RegistryError(f"unknown supervisor phase {phase!r}")
        if phase == "assessment":
            if len(invocations) != 1:
                raise AuthorizationError("the assessor runs exactly once, last and alone")
            return self.assess(invocations[0])
        ordered = list(invocations)
        # A crash can leave any of a child outcome, trace pair, or staging
        # directory without the others. Advance deterministically past all of
        # them rather than colliding on a fixed logical attempt.
        occupied = {child.child_run_id for child in self._children}
        occupied.update(event.child_run_id for event in self.store.traces())
        attempts: list[int] = []
        identities: list[str] = []
        for index, item in enumerate(ordered, 1):
            attempt = item.attempt or index
            identity = self._child_id(item.tool, phase, attempt)
            while (
                identity in identities or identity in occupied
                or (self.store.root / "workers" / phase / identity).exists()
            ):
                attempt += 1
                identity = self._child_id(item.tool, phase, attempt)
            attempts.append(attempt)
            identities.append(identity)
            occupied.add(identity)

        resolved = []
        preflight: list[ChildOutcome] = []
        refused_outcomes: list[tuple[ChildOutcome, str, str, str]] = []
        for invocation, attempt, child_id in zip(ordered, attempts, identities):
            started = _now()
            input_digest = fingerprint(invocation.payload)
            try:
                # Serial curation is explicit, never an adapter's silent fallback.
                tool = self.registry.resolve(invocation.tool, phase=phase) if phase == "curation" else self.registry.require_parallel(invocation.tool, phase=phase)
                adapter = self.adapters.get(tool.adapter)
                if adapter is None:
                    raise RegistryError(f"no statically bound implementation for {tool.adapter!r}")
                resolved.append((invocation, attempt, child_id, adapter, input_digest))
            except (RegistryError, AuthorizationError) as exc:
                refusal_digest = fingerprint({"refusal": str(exc), "tool": invocation.tool, "phase": phase})
                child = ChildOutcome(
                    child_run_id=child_id, parent_run_id=self.spec.run_id,
                    tool=invocation.tool, phase=phase, attempt=attempt, status="refused",
                    refusal_fingerprint=refusal_digest, error=str(exc),
                )
                preflight.append(child)
                refused_outcomes.append((child, started, _now(), input_digest))
        if preflight:
            self._record_children(refused_outcomes)
            self.store.update_manifest(
                refusals=(*self.manifest.refusals, *({"phase": phase, "child_run_id": child.child_run_id, "fingerprint": child.refusal_fingerprint} for child in preflight)),
                status="failed", ended_at=_now(),
            )
            return PhaseOutcome(phase, (), tuple(preflight))

        def execute(item):
            invocation, attempt, child_id, adapter, input_digest = item
            started = _now()
            staging = self.store.root / "workers" / phase / child_id
            staging.mkdir(parents=True, exist_ok=False)
            with self._active_lock:
                self._active += 1
            try:
                context = WorkerContext(
                    run_id=self.spec.run_id, child_run_id=child_id, phase=phase,
                    attempt=attempt, staging_dir=staging,
                    snapshot_input=invocation.payload if phase == "inference" and isinstance(invocation.payload, Mapping) else None,
                )
                result = adapter(invocation.payload, context)
                if isinstance(result, InferenceResult):
                    manifest_snapshot = invocation.payload.get("snapshot_id") if isinstance(invocation.payload, Mapping) else None
                    if result.snapshot_id != manifest_snapshot:
                        raise SnapshotError("inference result has a missing or wrong snapshot ID")
                if isinstance(result, CandidateBatch):
                    # Preserve the typed result before its terminal trace/manifest.
                    # Exact-scope recovery can therefore finish curation without
                    # repeating a cached acquisition after an interrupted phase.
                    atomic_write_json(
                        staging / "candidate_batch.json", result.to_dict(), safe=False,
                    )
                status = self._status_for_result(result)
                output_digest = _result_fingerprint(result)
                child = ChildOutcome(
                    child_run_id=child_id, parent_run_id=self.spec.run_id,
                    tool=invocation.tool, phase=phase, attempt=attempt, status=status,
                    output_fingerprint=output_digest,
                )
                return result, child, started, _now(), input_digest
            except Exception as exc:
                refusal = isinstance(exc, (AuthorizationError, RegistryError, SnapshotError))
                digest = fingerprint({"refusal" if refusal else "failure": type(exc).__name__, "detail": str(exc)})
                child = ChildOutcome(
                    child_run_id=child_id, parent_run_id=self.spec.run_id,
                    tool=invocation.tool, phase=phase, attempt=attempt,
                    status="refused" if refusal else "failed",
                    refusal_fingerprint=digest if refusal else None,
                    output_fingerprint=digest if not refusal else None,
                    error=f"{type(exc).__name__}: {exc}",
                )
                return None, child, started, _now(), input_digest
            finally:
                with self._active_lock:
                    self._active -= 1

        workers = 1 if phase == "curation" else self.spec.worker_cap
        # pool.map preserves invocation order while worker execution overlaps.
        with ThreadPoolExecutor(max_workers=workers) as pool:
            executed = list(pool.map(execute, resolved))
        self._record_children([(child, started, ended, digest) for _, child, started, ended, digest in executed])
        results = tuple(result for result, *_ in executed)
        coverage = []
        provenance = dict(self.manifest.retrieval_provenance)
        licences = dict(self.manifest.licences)
        known_coverage = {record.coverage_id: record for record in self.manifest.coverage}
        writes = list(self.manifest.writes)
        write_ids = {write.row_id for write in writes}
        artifacts = dict(self.manifest.artifacts)
        for result in results:
            if isinstance(result, CandidateBatch):
                for record in result.coverage:
                    previous = known_coverage.get(record.coverage_id)
                    if previous is not None:
                        if previous != record:
                            raise OrchestrationError(f"coverage {record.coverage_id!r} changed on replay")
                        continue
                    coverage.append(record)
                    known_coverage[record.coverage_id] = record
                provenance[result.batch_id] = result.retrieval_provenance
                licences.update(result.licences)
            for write in getattr(result, "writes", ()):
                if write.row_id in write_ids:
                    previous = next(item for item in writes if item.row_id == write.row_id)
                    if previous != write:
                        raise OrchestrationError("a publication returned contradictory duplicate write metadata")
                    # Reconciling an already merged journal contributes no new row.
                    continue
                writes.append(write)
                write_ids.add(write.row_id)
            for name, digest in getattr(result, "artifact_hashes", {}).items():
                previous = artifacts.get(name)
                if previous is not None and previous != digest:
                    raise OrchestrationError(f"published artifact {name!r} changed within one run")
                artifacts[name] = digest
        self.store.update_manifest(
            coverage=tuple((*self.manifest.coverage, *coverage)),
            retrieval_provenance=provenance, licences=licences,
            writes=tuple(writes), artifacts=artifacts,
        )
        children = tuple(child for _, child, *_ in executed)
        outcome = PhaseOutcome(phase, results, children)
        if outcome.succeeded:
            decision_ids = list(self.manifest.conflict_decisions)
            conflicts = list(self.manifest.conflict_records)
            if phase == "curation":
                for invocation, child, result in zip(ordered, children, results):
                    if child.status not in {"completed", "completed_empty", "zero_rows"}:
                        continue
                    if not bool(getattr(result, "phase_committed", False)):
                        continue
                    payload = invocation.payload if isinstance(invocation.payload, Mapping) else {}
                    decision = payload.get("decision") if payload.get("kind") == "decision" else None
                    if decision is None:
                        continue
                    if decision.decision_id not in decision_ids:
                        decision_ids.append(decision.decision_id)
                    participants = set(decision.participant_row_ids)
                    conflicts = [
                        replace(
                            record, status="resolved",
                            unresolved_reason=f"resolved by authorised curator decision {decision.decision_id}",
                        )
                        if set(record.participant_row_ids) == participants else record
                        for record in conflicts
                    ]
            self._closed_phases.add(phase)
            self.store.update_manifest(
                completed_phases=tuple(sorted(self._closed_phases)),
                conflict_decisions=tuple(decision_ids), conflict_records=tuple(conflicts),
            )
        else:
            self.store.update_manifest(status="failed", ended_at=_now())
        return outcome

    def close_acquisition(self, outcome: PhaseOutcome, publications: Sequence[object] = ()) -> None:
        """No inference starts before workers and all publications are terminal."""
        if outcome.phase not in {"acquisition", "curation"}:
            raise OrchestrationError("acquisition close needs its actual phase outcome")
        outcome.require_success()
        for result in (*outcome.results, *publications):
            if hasattr(result, "phase_committed") and not bool(getattr(result, "phase_committed")):
                raise OrchestrationError("uncommitted cross-store publication forbids inference")
            if hasattr(result, "require_committed"):
                getattr(result, "require_committed")()
        if publications and len(publications) != len(outcome.results):
            raise OrchestrationError("inference/publication outcomes are incomplete")
        self._closed_phases.update({"acquisition", "curation"})
        self.store.update_manifest(completed_phases=tuple(sorted(self._closed_phases)))

    def close_inference(self, outcome: PhaseOutcome, *, snapshot_id: str) -> None:
        """Close the complete same-snapshot barrier before publishing any output."""
        outcome.require_success()
        if outcome.phase != "inference" or len(outcome.results) != 3:
            raise SnapshotError("inference barrier requires chemotype, homology and promiscuity results")
        if {result.tool for result in outcome.results if isinstance(result, InferenceResult)} != {"chemotype-inference", "homology-inference", "promiscuity-inference"}:
            raise SnapshotError("inference worker set is incomplete")
        if any(not isinstance(result, InferenceResult) or result.snapshot_id != snapshot_id for result in outcome.results):
            raise SnapshotError("inference workers did not use the identical declared snapshot")
        self._inference_snapshot_id = snapshot_id
        self._inference_publications_committed = False
        self.store.update_manifest(
            inference_snapshot_id=snapshot_id, inference_publications_committed=False,
            completed_phases=tuple(sorted(self._closed_phases)),
        )

    def mark_inference_published(self, publications: Sequence[object], *, count: int = 3) -> None:
        if self._inference_snapshot_id is None or len(publications) != count:
            raise OrchestrationError("inference publication set is missing or belongs to no barrier")
        if any(not bool(getattr(item, "phase_committed", False)) for item in publications):
            raise OrchestrationError("uncommitted inference artifact/ledger publication")
        self._inference_publications_committed = True
        self.store.update_manifest(inference_publications_committed=True)

    def close_feedback(self) -> None:
        self._feedback_terminal = True
        self.store.update_manifest(feedback_terminal=True)

    def _unresolved_failures(self) -> list[ChildOutcome]:
        events = self.store.traces()
        terminal = [event for event in events if event.status != "started"]
        unresolved = []
        for child in self._children:
            if child.status in {"completed", "completed_empty", "zero_rows"}:
                continue
            own = [event for event in terminal if event.child_run_id == child.child_run_id]
            if not own:
                unresolved.append(child)
                continue
            event = own[-1]
            if not any(
                later.sequence > event.sequence
                and later.input_fingerprint == event.input_fingerprint
                and later.phase == child.phase and later.tool == child.tool
                and later.status in {"completed", "completed_empty", "zero_rows"}
                for later in terminal
            ):
                unresolved.append(child)
        return unresolved

    def assess(self, invocation: Invocation) -> PhaseOutcome:
        """Invoke the declared assessor last and alone after the final barriers."""
        with self._active_lock:
            if self._active:
                raise AuthorizationError("assessment cannot start while another worker is active")
        if self.manifest.status in {"failed", "cap_reached", "incomplete"}:
            raise AuthorizationError("failed/incomplete/cap-terminated runs cannot be assessed")
        if "inference" not in self._closed_phases or self._inference_snapshot_id is None:
            raise AuthorizationError("the required inference phase is not closed")
        if not self._inference_publications_committed or not self._feedback_terminal:
            raise AuthorizationError("the final inference/publication/feedback barrier is not closed")
        if self._unresolved_failures():
            raise AuthorizationError("a failed or refused child prevents assessment")
        return self._run_single_assessment(invocation)

    def _run_single_assessment(self, invocation: Invocation) -> PhaseOutcome:
        attempt = invocation.attempt or 1
        occupied = {child.child_run_id for child in self._children}
        occupied.update(event.child_run_id for event in self.store.traces())
        child_id = self._child_id(invocation.tool, "assessment", attempt)
        while (
            child_id in occupied
            or (self.store.root / "workers" / "assessment" / child_id).exists()
        ):
            attempt += 1
            child_id = self._child_id(invocation.tool, "assessment", attempt)
        started = _now()
        input_digest = fingerprint(invocation.payload)
        try:
            tool = self.registry.resolve(invocation.tool, phase="assessment")
            adapter = self.adapters.get(tool.adapter)
            if adapter is None:
                raise RegistryError(f"no statically bound implementation for {tool.adapter!r}")
        except (RegistryError, AuthorizationError) as exc:
            child = ChildOutcome(
                child_run_id=child_id, parent_run_id=self.spec.run_id,
                tool=invocation.tool, phase="assessment", attempt=attempt,
                status="refused", refusal_fingerprint=fingerprint({"refusal": str(exc)}), error=str(exc),
            )
            self._record_children([(child, started, _now(), input_digest)])
            self.store.update_manifest(
                refusals=(*self.manifest.refusals, {
                    "phase": "assessment", "child_run_id": child_id,
                    "fingerprint": child.refusal_fingerprint,
                }), status="failed", ended_at=_now(),
            )
            return PhaseOutcome("assessment", (), (child,))
        staging = self.store.root / "workers" / "assessment" / child_id
        staging.mkdir(parents=True, exist_ok=False)
        with self._active_lock:
            self._active += 1
        try:
            result = adapter(invocation.payload, WorkerContext(
                run_id=self.spec.run_id, child_run_id=child_id, phase="assessment",
                attempt=attempt, staging_dir=staging,
            ))
            child = ChildOutcome(
                child_run_id=child_id, parent_run_id=self.spec.run_id,
                tool=invocation.tool, phase="assessment", attempt=attempt,
                status="completed", output_fingerprint=_result_fingerprint(result),
            )
        except Exception as exc:
            child = ChildOutcome(
                child_run_id=child_id, parent_run_id=self.spec.run_id,
                tool=invocation.tool, phase="assessment", attempt=attempt,
                status="failed", output_fingerprint=fingerprint({"error": type(exc).__name__}),
                error=f"{type(exc).__name__}: {exc}",
            )
            result = None
        finally:
            with self._active_lock:
                self._active -= 1
        ended = _now()
        self._record_children([(child, started, ended, input_digest)])
        self.store.update_manifest(
            status="running" if child.status == "completed" else "failed",
            ended_at=None if child.status == "completed" else ended,
            assessment_publication_committed=False,
        )
        return PhaseOutcome("assessment", (result,), (child,))

    def mark_assessment_published(
        self, artifacts: Mapping[str, str], *, final_snapshot_id: str | None = None,
    ) -> None:
        """Commit the final artifact set only after its atomic publication succeeds."""
        if not any(child.phase == "assessment" and child.status == "completed" for child in self._children):
            raise AuthorizationError("assessment artifacts cannot precede successful assessment")
        if not artifacts:
            raise OrchestrationError("assessment publication set is empty")
        self._assessment_publications_committed = True
        if final_snapshot_id is not None:
            if (
                self.manifest.final_snapshot_id is not None
                and self.manifest.final_snapshot_id != final_snapshot_id
            ):
                raise SnapshotError("final snapshot identity changed within one run")
            self.store.update_manifest(final_snapshot_id=final_snapshot_id)
        self.store.update_manifest(
            artifacts={**self.manifest.artifacts, **dict(artifacts)},
            assessment_publication_committed=True,
            completed_phases=tuple(sorted(self._closed_phases | {"assessment"})),
        )

    def finish(
        self, *, status: str = "completed",
        inference_snapshot_id: str | None = None,
        final_snapshot_id: str | None = None,
    ) -> dict[str, object]:
        if status not in {"completed", "failed", "cap_reached", "incomplete"}:
            raise ValueError("terminal run status is invalid")
        if status == "completed" and (
            not any(child.phase == "assessment" and child.status == "completed" for child in self._children)
            or not self._assessment_publications_committed
        ):
            raise AuthorizationError("a completed run requires successful assessment and committed artifacts")
        inference = inference_snapshot_id or self._inference_snapshot_id
        final = final_snapshot_id or self.manifest.final_snapshot_id
        if inference_snapshot_id is not None and inference_snapshot_id != self._inference_snapshot_id:
            raise SnapshotError("final evaluation inference snapshot contradicts the closed pass")
        if (
            final_snapshot_id is not None
            and self.manifest.final_snapshot_id is not None
            and final_snapshot_id != self.manifest.final_snapshot_id
        ):
            raise SnapshotError("final evaluation snapshot contradicts assessment publication")
        if status == "completed" and (inference_snapshot_id is not None or final_snapshot_id is not None):
            if not inference or not final:
                raise SnapshotError("completed evaluation requires inference and final snapshot identities")
        manifest = self.store.update_manifest(status=status, ended_at=_now())
        evaluation = evaluate_offline_run(
            manifest, self.store.traces(),
            snapshot_ids=[inference] if inference else None,
            final_snapshot_id=final,
        )
        self.store.write_evaluation(evaluation)
        return evaluation


__all__ = [
    "Invocation", "PhaseOutcome", "Supervisor", "WorkerContext",
]
