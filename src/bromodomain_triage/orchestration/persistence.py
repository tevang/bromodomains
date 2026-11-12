"""Durable local run state, atomic documents, safe traces and offline evaluation."""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import threading
from collections.abc import Mapping
from dataclasses import replace
from pathlib import Path

from bromodomain_triage.ledger import Ledger

from .errors import ConfidentialDocumentError, ResumeError
from .models import (
    Checkpoint,
    RunManifest,
    RunSpec,
    TraceEvent,
    VersionedDocument,
    canonical_json,
    content_key,
    fingerprint,
    normalized_scientific_rows,
)

_BLOCKED_KEYS = frozenset({
    "smiles", "source_smiles", "parent_smiles", "query_smiles", "canonical_smiles",
    "source_form", "molblock", "query_structure", "structure", "connectivity_skeleton",
    "full_unpublished_identifier", "confidential_sequence", "raw_query", "raw_response",
    "query_payload", "response_payload", "raw_private_database", "password", "passwd",
    "secret", "secrets", "api_key", "apikey", "access_token", "authorization", "cookie",
})
_CONFIDENTIAL_MARKERS = ("confidential", "unpublished", "private_secret")


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def assert_safe_document(value: object, *, path: tuple[str, ...] = ()) -> None:
    """Recursively reject confidential structures, raw payloads and secrets.

    Exact target identities in a ``RunSpec`` are handled separately by
    ``RunManifest.public_dict`` which retains the sequence *digest* but removes raw
    sequence text for transport/presentation.  Candidate/source structures are never
    legitimate manifest or trace fields and fail by key, at any nesting depth.
    """
    location = ".".join(path) or "<root>"
    if isinstance(value, Mapping):
        for key, item in value.items():
            name = str(key)
            lowered = name.casefold()
            if lowered in _BLOCKED_KEYS:
                raise ConfidentialDocumentError(f"{location}.{name}: prohibited payload key")
            if any(marker in lowered for marker in _CONFIDENTIAL_MARKERS) and not lowered.endswith(("_ref", "_decision", "_policy")):
                raise ConfidentialDocumentError(f"{location}.{name}: confidential payload is not publishable")
            assert_safe_document(item, path=path + (name,))
    elif isinstance(value, (tuple, list)):
        for index, item in enumerate(value):
            assert_safe_document(item, path=path + (str(index),))


def _fsync_directory(path: Path) -> None:
    descriptor = os.open(path, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def atomic_write_bytes(path: str | Path, payload: bytes, *, mode: int = 0o600) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(temporary, mode)
        os.replace(temporary, path)
        _fsync_directory(path.parent)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise
    return path


def atomic_write_json(path: str | Path, document: object, *, safe: bool = False, mode: int = 0o600) -> Path:
    if safe:
        assert_safe_document(document)
    payload = (json.dumps(document, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    return atomic_write_bytes(path, payload, mode=mode)


class RunStore:
    """One run's durable root; no external service is contacted.

    ``manifest.json`` is the redacted public view. ``private_state.json`` keeps
    the exact typed specification needed for validated local resume, including
    real domain sequences, and never leaves the ignored run root.
    """

    def __init__(self, spec: RunSpec, *, root: str | Path | None = None, registry_fingerprint: str) -> None:
        base = Path(root) if root is not None else Path(".work/orchestration")
        self.root = (base / spec.run_id).resolve()
        expected_parent = base.resolve()
        if self.root.parent != expected_parent:
            raise ValueError("run root must be <root>/<run-id>")
        self.root.mkdir(parents=True, exist_ok=False)
        self.spec = spec
        self.registry_fingerprint = registry_fingerprint
        self._trace_lock = threading.Lock()
        self._manifest_lock = threading.Lock()
        self.manifest = RunManifest(
            run_id=spec.run_id, parent_run_id=spec.parent_run_id, spec=spec,
            registry_version=spec.registry_version, registry_fingerprint=registry_fingerprint,
            status="pending", conflict_policy=spec.conflict_policy, worker_cap=spec.worker_cap,
            requery_cap=spec.requery_cap, inference_rerun_cap=spec.inference_rerun_cap,
        )
        self._write_state()

    @classmethod
    def create(
        cls, spec: RunSpec, *, root: str | Path | None = None, registry_fingerprint: str
    ) -> "RunStore":
        return cls(spec, root=root, registry_fingerprint=registry_fingerprint)

    @classmethod
    def reopen(
        cls, *, root: str | Path, run_id: str, registry_fingerprint: str,
    ) -> "RunStore":
        """Reopen exact private state and verify its redacted public counterpart."""
        base = Path(root)
        run_root = (base / run_id).resolve()
        if run_root.parent != base.resolve() or not run_root.is_dir():
            raise ResumeError("run root or lineage is missing")
        private_path = run_root / "private_state.json"
        try:
            private = json.loads(private_path.read_text(encoding="utf-8"))
            public = json.loads((run_root / "manifest.json").read_text(encoding="utf-8"))
            if private.get("schema_version") != 1:
                raise ResumeError("private run-state schema is unknown")
            manifest = RunManifest.from_dict(private["manifest"])
        except ResumeError:
            raise
        except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
            raise ResumeError("private/public run state is missing or malformed") from exc
        if manifest.run_id != run_id or manifest.spec.run_id != run_id:
            raise ResumeError("persisted run identity does not match its parent directory")
        if manifest.registry_fingerprint != registry_fingerprint:
            raise ResumeError("persisted tool registry is stale")
        if public != manifest.public_dict():
            raise ResumeError("public and private run states are contradictory")
        self = cls.__new__(cls)
        self.root = run_root
        self.spec = manifest.spec
        self.registry_fingerprint = registry_fingerprint
        self._trace_lock = threading.Lock()
        self._manifest_lock = threading.Lock()
        self.manifest = manifest
        return self

    @property
    def manifest_path(self) -> Path:
        return self.root / "manifest.json"

    @property
    def private_state_path(self) -> Path:
        return self.root / "private_state.json"

    @property
    def checkpoint_path(self) -> Path:
        return self.root / "checkpoint.json"

    @property
    def trace_path(self) -> Path:
        return self.root / "events.jsonl"

    @property
    def evaluation_path(self) -> Path:
        return self.root / "evaluation.json"

    def _write_state(self) -> None:
        # Private first: a crash can leave an older redacted view, but can never
        # expose newly persisted private evidence through the public manifest.
        atomic_write_json(self.private_state_path, {
            "schema_version": 1, "manifest": self.manifest.to_dict(),
        }, safe=False, mode=0o600)
        document = self.manifest.public_dict()
        # public_dict replaces target_scope with sequence hashes.  Other manifest
        # sections must never contain confidential structures or secrets.
        assert_safe_document(document)
        atomic_write_json(self.manifest_path, document, safe=True)

    def update_manifest(self, **changes: object) -> RunManifest:
        with self._manifest_lock:
            self.manifest = replace(self.manifest, **changes)
            self._write_state()
            return self.manifest

    def read_checkpoint(self) -> Checkpoint:
        try:
            checkpoint = Checkpoint.from_dict(json.loads(
                self.checkpoint_path.read_text(encoding="utf-8")
            ))
        except (OSError, TypeError, ValueError, json.JSONDecodeError) as exc:
            raise ResumeError("checkpoint is missing or malformed") from exc
        if checkpoint.checkpoint_id not in self.manifest.checkpoints:
            raise ResumeError("checkpoint is not bound to the durable manifest")
        return checkpoint

    def append_trace(self, event: TraceEvent) -> None:
        with self._trace_lock:
            document = event.to_dict()
            assert_safe_document(document)
            serialized = canonical_json(document) + "\n"
            with self.trace_path.open("a", encoding="utf-8") as handle:
                handle.write(serialized)
                handle.flush()
                os.fsync(handle.fileno())

    def traces(self) -> list[TraceEvent]:
        if not self.trace_path.exists():
            return []
        events = []
        for line_number, line in enumerate(self.trace_path.read_text(encoding="utf-8").splitlines(), 1):
            if not line.strip():
                continue
            try:
                document = json.loads(line)
            except json.JSONDecodeError as exc:
                raise ResumeError(f"trace line {line_number} is malformed") from exc
            events.append(TraceEvent.from_dict(document))
        return events

    def write_checkpoint(self, checkpoint: Checkpoint) -> None:
        if checkpoint.run_id != self.spec.run_id:
            raise ResumeError("checkpoint run lineage mismatch")
        if checkpoint.run_fingerprint != self.spec.fingerprint or checkpoint.registry_fingerprint != self.registry_fingerprint:
            raise ResumeError("checkpoint run or registry fingerprint mismatch")
        traces = self.traces()
        if checkpoint.trace_position != len(traces):
            raise ResumeError("checkpoint trace position does not match durable JSONL")
        atomic_write_json(self.checkpoint_path, checkpoint.to_dict(), safe=True)
        self.update_manifest(
            status="resumable" if checkpoint.state != "completed" else self.manifest.status,
            checkpoints=(*self.manifest.checkpoints, checkpoint.checkpoint_id),
            requery_used=checkpoint.requery_used,
            inference_reruns_used=checkpoint.inference_reruns_used,
            writes=checkpoint.writes,
            artifacts=checkpoint.artifact_hashes,
            conflict_decisions=checkpoint.conflict_decisions,
        )

    def validate_resume(
        self,
        checkpoint: Checkpoint,
        *,
        ledger_path: str | Path,
        artifact_paths: Mapping[str, str | Path],
        current_input_hashes: Mapping[str, str] | None = None,
    ) -> None:
        if checkpoint.run_id != self.spec.run_id or checkpoint.parent_run_id != self.spec.parent_run_id:
            raise ResumeError("checkpoint parent/run lineage mismatch")
        if checkpoint.run_fingerprint != self.spec.fingerprint:
            raise ResumeError("checkpoint run specification is stale")
        if checkpoint.registry_fingerprint != self.registry_fingerprint:
            raise ResumeError("checkpoint tool registry is stale")
        worker_count = len(checkpoint.worker_outcomes)
        if checkpoint.worker_outcomes != self.manifest.child_runs[:worker_count]:
            raise ResumeError("checkpoint worker outcomes are stale")
        # A crash may follow a later completed worker/artifact publication before
        # its next checkpoint. Those suffixes are monotonic progress, not a reason
        # to reject the last valid boundary; subsequent phase/journal gates verify
        # them before any new client call or write. Existing checkpoint state must
        # remain an exact prefix/subset of the durable manifest.
        if (
            checkpoint.writes != self.manifest.writes
            or any(
                self.manifest.artifacts.get(name) != digest
                for name, digest in checkpoint.artifact_hashes.items()
            )
        ):
            raise ResumeError("checkpoint write/artifact state is stale")
        if (
            checkpoint.requery_used != self.manifest.requery_used
            or checkpoint.inference_reruns_used != self.manifest.inference_reruns_used
            or checkpoint.conflict_decisions != self.manifest.conflict_decisions
        ):
            raise ResumeError("checkpoint counters or conflict decisions are stale")
        issued = tuple(sorted(request.deduplication_key for request in self.manifest.requests))
        if checkpoint.issued_request_keys != issued:
            raise ResumeError("checkpoint issued-request deduplication state is stale")
        if current_input_hashes is not None and dict(current_input_hashes) != checkpoint.input_fingerprints:
            raise ResumeError("checkpoint immutable-input fingerprints differ")
        if not set(checkpoint.artifact_hashes).issubset(artifact_paths):
            raise ResumeError("checkpoint artifact set is missing or stale")
        for name, digest in checkpoint.artifact_hashes.items():
            path = artifact_paths[name]
            if not Path(path).is_file() or sha256_file(path) != digest:
                raise ResumeError(f"checkpoint artifact {name!r} is missing or tampered")
        with Ledger(ledger_path) as ledger:
            actual = ledger_state_fingerprint(ledger)
            existing = {row["id"]: row for row in ledger.query(include_superseded=True)}
        if actual != checkpoint.ledger_fingerprint:
            raise ResumeError("checkpoint ledger fingerprint no longer matches")
        for write in checkpoint.writes:
            row = existing.get(write.row_id)
            if row is None:
                raise ResumeError(f"checkpoint write {write.row_id!r} is absent")
            if content_key(row) != write.stable_content_key:
                raise ResumeError(f"checkpoint write {write.row_id!r} stable key differs")
        if checkpoint.trace_position > len(self.traces()):
            raise ResumeError("checkpoint trace position is stale")

    def write_evaluation(self, document: Mapping[str, object]) -> Path:
        return atomic_write_json(self.evaluation_path, document, safe=True)


def ledger_state_fingerprint(ledger: Ledger) -> str:
    """Replay-safe digest over full history excluding environment-local identity/timing."""
    history = ledger.query(include_superseded=True)
    return fingerprint(normalized_scientific_rows(history))


def validate_manifest_writes(manifest: RunManifest, ledger: Ledger) -> None:
    history = {row["id"]: row for row in ledger.query(include_superseded=True)}
    stable_counts: dict[str, int] = {}
    for write in manifest.writes:
        row = history.get(write.row_id)
        if row is None:
            raise ResumeError(f"manifest write {write.row_id} is missing from ledger history")
        if content_key(row) != write.stable_content_key:
            raise ResumeError(f"manifest write {write.row_id} stable key mismatch")
        stable_json = canonical_json(write.stable_content_key)
        stable_counts[stable_json] = stable_counts.get(stable_json, 0) + 1
        for link in write.supersession_lineage:
            predecessor = history.get(link.get("superseded_row_id", ""))
            successor = history.get(link.get("superseded_by_row_id", ""))
            if predecessor is None or successor is None or predecessor.get("superseded_by") != successor["id"]:
                raise ResumeError("manifest supersession lineage is not present in ledger history")
    # Repeated observable rows can legitimately share the five-field citation key.
    # Duplicate audit entries for one actual ledger row are never legitimate; distinct
    # row IDs preserve every independent screen measurement without relabelling it as
    # a duplicate write.
    row_ids = [write.row_id for write in manifest.writes]
    if len(row_ids) != len(set(row_ids)):
        raise ResumeError("manifest contains duplicate ledger-row writes")


def evaluate_offline_run(
    manifest: RunManifest,
    events: list[TraceEvent],
    *,
    snapshot_ids: list[str] | None = None,
) -> dict[str, object]:
    """Evaluate execution evidence locally; this is not a LangFuse submission."""
    # Curation is a barrier after BOTH acquisition and inference, not a single
    # globally ordered phase. Feedback can start another bounded acquisition /
    # inference iteration; assessment remains terminal.
    phase_transitions = {
        "acquisition": {"acquisition", "curation"},
        "curation": {"curation", "inference", "feedback", "assessment"},
        "inference": {"inference", "curation", "feedback"},
        "feedback": {"feedback", "acquisition", "inference", "assessment"},
        "assessment": {"assessment"},
    }
    errors: list[str] = []
    event_ids = [event.event_id for event in events]
    if len(event_ids) != len(set(event_ids)):
        errors.append("duplicate trace event IDs")
    terminal = [event for event in events if event.status != "started"]
    children_by_id = {child.child_run_id: child for child in manifest.child_runs}
    if {(event.child_run_id, event.attempt) for event in terminal} != {
        (child.child_run_id, child.attempt) for child in manifest.child_runs
    } or len(terminal) != len(manifest.child_runs):
        errors.append("trace terminal outcomes and manifest child outcomes differ")
    if any(event.parent_run_id != manifest.run_id for event in events):
        errors.append("trace parent run identity differs from manifest lineage")
    for event in terminal:
        child = children_by_id.get(event.child_run_id)
        if child is not None and (
            child.parent_run_id != manifest.run_id
            or (event.tool, event.phase, event.attempt, event.status)
            != (child.tool, child.phase, child.attempt, child.status)
        ):
            errors.append(f"trace outcome differs for child {event.child_run_id}")
        starts = [
            candidate.sequence for candidate in events
            if candidate.child_run_id == event.child_run_id and candidate.status == "started"
        ]
        if len(starts) != 1 or starts[0] >= event.sequence:
            errors.append(f"child {event.child_run_id} lacks one ordered start event")
    sequences = [event.sequence for event in events]
    if sequences != sorted(sequences) or len(sequences) != len(set(sequences)):
        errors.append("trace logical sequence is duplicated or out of order")
    phases = [event.phase for event in events]
    previous_phase = None
    for phase in phases:
        allowed = (
            {"acquisition", "curation", "inference"}
            if previous_phase is None
            else phase_transitions.get(previous_phase, set())
        )
        if phase not in allowed:
            errors.append("trace phase ordering is invalid")
            break
        previous_phase = phase
    attempts_by_tool: dict[tuple[str, str], list[int]] = {}
    for event in terminal:
        attempts_by_tool.setdefault((event.phase, event.tool), []).append(event.attempt)
    if any(
        attempts != sorted(attempts) or len(attempts) != len(set(attempts))
        for attempts in attempts_by_tool.values()
    ):
        errors.append("trace attempt ordering is invalid")
    assessment = [event for event in terminal if event.phase == "assessment"]
    if manifest.status != "completed" and assessment:
        errors.append("assessment occurred on incomplete/cap-terminated run")
    if assessment:
        assessment_sequences = [event.sequence for event in assessment]
        if any(event.phase != "assessment" and event.sequence > min(assessment_sequences) for event in terminal):
            errors.append("assessment was not last")
    if snapshot_ids is not None and (not snapshot_ids or len(set(snapshot_ids)) != 1):
        errors.append("one inference pass used contradictory snapshot IDs")
    if manifest.requery_used > manifest.requery_cap or manifest.inference_reruns_used > manifest.inference_rerun_cap:
        errors.append("counter consumption exceeds cap")
    if manifest.status == "cap_reached" and manifest.attempted_next_operation is None:
        errors.append("cap termination lacks refused operation")
    for child in manifest.child_runs:
        if child.status not in {"completed", "completed_empty", "zero_rows", "failed", "refused", "cap_reached"}:
            errors.append(f"nonterminal child in evaluated run: {child.child_run_id}")
    return {
        "schema_version": 1,
        "evaluation": "offline-order-snapshot-cap-manifest-v1",
        "run_id": manifest.run_id,
        "external_export": "disabled",
        "event_count": len(events),
        "child_count": len(manifest.child_runs),
        "write_count": len(manifest.writes),
        "logical_fingerprint": manifest.logical_fingerprint,
        "checks": {
            "phase_order": not any("assessment" in error for error in errors),
            "trace_manifest_coverage": not any("trace terminal" in error for error in errors),
            "snapshot_identity": not any("snapshot" in error for error in errors),
            "cap_accounting": not any("cap" in error for error in errors),
        },
        "errors": errors,
        "passed": not errors,
    }


__all__ = [
    "RunStore", "assert_safe_document", "atomic_write_bytes", "atomic_write_json",
    "evaluate_offline_run", "ledger_state_fingerprint", "sha256_file", "validate_manifest_writes",
]
