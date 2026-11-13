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
    ChildOutcome,
    RunManifest,
    RunSpec,
    TraceEvent,
    VersionedDocument,
    WriteRecord,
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
        if (
            checkpoint.checkpoint_id in self.manifest.checkpoints
            or checkpoint.checkpoint_id == f"checkpoint-{checkpoint.completed_phase}-{len(self.manifest.checkpoints) + 1}"
        ):
            # The second form closes the atomic-file window between writing a
            # new checkpoint and registering that exact next ID in the manifest.
            # Full prefix/digest validation still runs before any mutation.
            return checkpoint
        raise ResumeError("checkpoint is not bound to the durable manifest")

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
        terminal = self.manifest.status in {"failed", "cap_reached", "incomplete", "completed"}
        self.update_manifest(
            status=self.manifest.status if terminal else (
                "resumable" if checkpoint.state != "completed" else self.manifest.status
            ),
            checkpoints=self.manifest.checkpoints if checkpoint.checkpoint_id in self.manifest.checkpoints else (
                *self.manifest.checkpoints, checkpoint.checkpoint_id,
            ),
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
        # The checkpoint is an exact prefix, while journals may authenticate a
        # monotonic suffix produced after its last phase boundary.
        if checkpoint.writes != self.manifest.writes[:len(checkpoint.writes)]:
            raise ResumeError("checkpoint write state is stale")
        if any(
            self.manifest.artifacts.get(name) != digest
            for name, digest in checkpoint.artifact_hashes.items()
        ):
            raise ResumeError("checkpoint artifact state is stale")
        if (
            self.manifest.requery_used < checkpoint.requery_used
            or self.manifest.inference_reruns_used < checkpoint.inference_reruns_used
            or checkpoint.conflict_decisions != self.manifest.conflict_decisions[:len(checkpoint.conflict_decisions)]
        ):
            raise ResumeError("checkpoint counters or conflict decisions are stale")
        requests = self.manifest.requests
        issued = {request.deduplication_key for request in requests}
        # Issued keys are set membership, not a sorted-list prefix: content
        # hashes may sort before existing keys when an atomic manifest update
        # wins the race immediately before request_checkpoint.  The request
        # sequence still authenticates counter/iteration lineage, and every
        # older key must remain bound to one unmodified typed request.
        if (
            len(issued) != len(requests)
            or self.manifest.requery_used != len(requests)
            or tuple(request.iteration for request in requests) != tuple(range(1, len(requests) + 1))
            or not set(checkpoint.issued_request_keys).issubset(issued)
        ):
            raise ResumeError("checkpoint issued-request deduplication state is stale")
        checkpoint_keys = set(checkpoint.issued_request_keys)
        for request in requests:
            durable_request = self.root / "requests" / request.deduplication_key / "request.json"
            if not durable_request.exists():
                if request.deduplication_key in checkpoint_keys:
                    raise ResumeError("checkpoint issued request lacks its durable identity")
                continue
            try:
                document = json.loads(durable_request.read_text(encoding="utf-8"))
                if not isinstance(document, dict) or document.get("state") != "issued":
                    raise ValueError("invalid issued-request state")
                from .models import RequeryRequest
                persisted = RequeryRequest.from_dict(document["request"])
            except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
                raise ResumeError("durable issued request is malformed") from exc
            if persisted != request:
                raise ResumeError("durable issued request was rebound")
        if current_input_hashes is not None and dict(current_input_hashes) != checkpoint.input_fingerprints:
            raise ResumeError("checkpoint immutable-input fingerprints differ")
        # Validate the complete manifest artifact suffix, not just the older
        # checkpoint subset. Journal-only artifact progress is reconciled later.
        if not set(self.manifest.artifacts).issubset(artifact_paths):
            raise ResumeError("manifest artifact set is missing or stale")
        for name, digest in self.manifest.artifacts.items():
            path = artifact_paths[name]
            if not Path(path).is_file() or Path(path).is_symlink() or sha256_file(path) != digest:
                raise ResumeError(f"manifest artifact {name!r} is missing or tampered")
        events = self.traces()
        if checkpoint.trace_position > len(events):
            raise ResumeError("checkpoint trace position is stale")
        terminal_prefix = [event for event in events[:checkpoint.trace_position] if event.status != "started"]
        if len(terminal_prefix) != len(checkpoint.worker_outcomes) or any(
            (event.child_run_id, event.phase, event.tool, event.attempt, event.status)
            != (child.child_run_id, child.phase, child.tool, child.attempt, child.status)
            for event, child in zip(terminal_prefix, checkpoint.worker_outcomes)
        ):
            raise ResumeError("checkpoint trace prefix is contradictory")
        # Validate every durable suffix before any reconciliation or new work.
        # A single orphan ``started`` event is a legitimate crash window; any
        # terminal event must have exactly one compatible ordered start.
        self._children_from_valid_traces(events)
        with Ledger(ledger_path) as ledger:
            actual = ledger_state_fingerprint(ledger)
            existing = {row["id"]: row for row in ledger.query(include_superseded=True)}
        chain = self._validate_ledger_journal_chain(
            checkpoint.ledger_fingerprint, actual, ledger_path=ledger_path,
        )
        chained_writes = {
            str(raw["row_id"])
            for document in chain for raw in document.get("writes", [])
        }
        if any(write.row_id not in chained_writes for write in self.manifest.writes[len(checkpoint.writes):]):
            raise ResumeError("manifest write suffix is not supported by a journal chain")
        for write in self.manifest.writes:
            row = existing.get(write.row_id)
            if row is None:
                raise ResumeError(f"manifest write {write.row_id!r} is absent")
            if content_key(row) != write.stable_content_key:
                raise ResumeError(f"manifest write {write.row_id!r} stable key differs")

    def _children_from_valid_traces(
        self, events: list[TraceEvent],
    ) -> tuple[ChildOutcome, ...]:
        """Return manifest children plus authenticated structural trace suffixes.

        Trace fingerprints are consistency proofs, not a substitute for worker
        output validation. The runner separately requires a typed staged result
        or a committed journal before treating recovered success as reusable.
        """
        if [event.sequence for event in events] != list(range(1, len(events) + 1)):
            raise ResumeError("trace sequence is not one contiguous ordered chain")
        if any(replace(event, event_id="").event_id != event.event_id for event in events):
            raise ResumeError("trace event identity is inconsistent with its contents")
        starts: dict[str, list[TraceEvent]] = {}
        terminals: dict[str, list[TraceEvent]] = {}
        for event in events:
            (starts if event.status == "started" else terminals).setdefault(
                event.child_run_id, [],
            ).append(event)
        known = {child.child_run_id: child for child in self.manifest.child_runs}
        recovered: list[tuple[int, ChildOutcome]] = []
        for child_id, outcomes in terminals.items():
            if len(outcomes) != 1 or len(starts.get(child_id, ())) != 1:
                raise ResumeError("terminal trace lacks one compatible ordered start")
            start = starts[child_id][0]
            event = outcomes[0]
            if start.sequence >= event.sequence or any(
                (start.parent_run_id, start.tool, start.phase, start.attempt, start.input_fingerprint)
                != (event.parent_run_id, event.tool, event.phase, event.attempt, event.input_fingerprint)
                for _ in (0,)
            ):
                raise ResumeError("terminal trace differs from its ordered start")
            if event.parent_run_id != self.spec.run_id:
                raise ResumeError("trace suffix parent/run lineage mismatch")
            child = known.get(child_id)
            expected = ChildOutcome(
                child_run_id=child_id, parent_run_id=event.parent_run_id,
                tool=event.tool, phase=event.phase, attempt=event.attempt,
                status=event.status, output_fingerprint=event.output_fingerprint,
                refusal_fingerprint=event.refusal_fingerprint,
                error=(child.error if child is not None else (
                    "reconciled terminal failure from durable trace"
                    if event.status in {"failed", "refused", "cap_reached"} else None
                )),
            )
            if child is not None and any(
                getattr(child, field) != getattr(expected, field)
                for field in (
                    "parent_run_id", "tool", "phase", "attempt", "status",
                    "output_fingerprint", "refusal_fingerprint",
                )
            ):
                raise ResumeError("terminal trace contradicts its manifest child")
            recovered.append((event.sequence, expected))
        missing = set(known).difference(terminals)
        if missing:
            raise ResumeError("manifest child lacks its durable terminal trace")
        return tuple(child for _sequence, child in sorted(recovered))

    def reconcile_trace_suffix(self) -> None:
        """Adopt a validated trace/manifest-gap suffix in terminal order."""
        recovered = self._children_from_valid_traces(self.traces())
        if recovered != self.manifest.child_runs:
            self.update_manifest(child_runs=recovered)

    def _validate_ledger_journal_chain(
        self, start: str, actual: str, *, ledger_path: str | Path,
    ) -> list[dict[str, object]]:
        """Authenticate ledger progress using durable pre/post digest links.

        A changed ledger without exactly one unambiguous journal path fails
        closed. Committed journal writes need not yet occur in the manifest;
        their original adapter resumes artifacts and the supervisor merge.
        """
        journal_root = self.root / "journals"
        documents: list[tuple[Path, dict[str, object]]] = []
        if journal_root.exists():
            for path in sorted(journal_root.rglob("*.json")):
                try:
                    document = json.loads(path.read_text(encoding="utf-8"))
                except (OSError, json.JSONDecodeError) as exc:
                    raise ResumeError(f"phase journal {path.name!r} is malformed") from exc
                if not isinstance(document, dict):
                    raise ResumeError(f"phase journal {path.name!r} is not a JSON object")
                if document.get("state") == "prepared":
                    if "ledger_before" not in document:
                        continue
                    with Ledger(ledger_path) as current_ledger:
                        recovered = derive_prepared_ledger_commit(document, current_ledger)
                    if recovered is None:
                        continue
                    document = recovered
                before = document.get("ledger_before")
                after = document.get("ledger_after")
                if not isinstance(before, str) or not isinstance(after, str):
                    raise ResumeError(f"phase journal {path.name!r} lacks ledger authentication")
                documents.append((path, document))
        current = start
        used: list[dict[str, object]] = []
        consumed: set[Path] = set()
        while current != actual:
            candidates = [
                (path, document) for path, document in documents
                if path not in consumed and document["ledger_before"] == current
                and document["ledger_after"] != current
            ]
            if len(candidates) != 1:
                raise ResumeError("checkpoint ledger fingerprint suffix lacks one authenticated journal chain")
            path, document = candidates[0]
            consumed.add(path)
            used.append(document)
            current = str(document["ledger_after"])
        return used

    def write_evaluation(self, document: Mapping[str, object]) -> Path:
        return atomic_write_json(self.evaluation_path, document, safe=True)


def ledger_state_fingerprint(ledger: Ledger) -> str:
    """Replay-safe digest over full history excluding environment-local identity/timing."""
    history = ledger.query(include_superseded=True)
    return fingerprint(normalized_scientific_rows(history))


def derive_prepared_ledger_commit(
    document: Mapping[str, object], ledger: Ledger,
) -> dict[str, object] | None:
    """Authenticate a crash between a ledger append and journal advancement.

    A prepared operation records its pre-append digest, the writer run IDs it
    may touch, and any rows already owned by those runs. A changed state also
    requires the durable ``writer_completed`` marker written only after the
    original writer returned. The acceptable changed state is then an exact
    suffix of newly owned rows plus supersession links to those rows. Removing
    that suffix must reconstruct the recorded pre-append digest exactly;
    otherwise unrelated drift is refused.

    ``None`` means the ledger is still at the pre-append digest and the original
    operation has not appended evidence.  A returned document is suitable for
    the ordinary journal/artifact resume path and never invokes a writer.
    """
    before = document.get("ledger_before")
    run_ids = document.get("append_run_ids")
    previous_ids = document.get("append_previous_row_ids")
    identity = document.get("idempotency_key")
    if (
        document.get("state") != "prepared"
        or not isinstance(before, str)
        or not isinstance(run_ids, list)
        or any(not isinstance(run_id, str) or not run_id for run_id in run_ids)
        or len(set(run_ids)) != len(run_ids)
        or not isinstance(previous_ids, list)
        or any(not isinstance(row_id, str) or not row_id for row_id in previous_ids)
        or not isinstance(identity, Mapping)
        or not isinstance(identity.get("child_run_id"), str)
        or not isinstance(identity.get("operation"), str)
    ):
        raise ResumeError("prepared publication lacks authenticated append identity")
    history = [dict(row) for row in ledger.query(include_superseded=True)]
    actual = fingerprint(normalized_scientific_rows(history))
    if actual == before:
        return None
    if document.get("writer_completed") is not True:
        # A crash/HALT inside a multi-step writer can leave only a strict
        # prefix. Only a durable marker written after the writer returned may
        # relax the prepared state into ledger_committed. Without it, fail
        # closed rather than inferring completeness from row counts/ownership.
        raise ResumeError("prepared publication lacks completed-writer authentication")
    if not run_ids:
        raise ResumeError("prepared zero-row publication cannot explain ledger drift")
    before_ids = set(previous_ids)
    new_rows = [
        row for row in history
        if str(row["run_id"]) in run_ids and str(row["id"]) not in before_ids
    ]
    if not new_rows:
        raise ResumeError("prepared publication has no attributable ledger suffix")
    new_ids = {str(row["id"]) for row in new_rows}
    if len(new_ids) != len(new_rows) or before_ids.intersection(new_ids):
        raise ResumeError("prepared publication ledger suffix is ambiguous")
    restored: list[dict[str, object]] = []
    for row in history:
        if str(row["id"]) in new_ids:
            continue
        restored_row = dict(row)
        if str(restored_row.get("superseded_by")) in new_ids:
            restored_row["superseded_by"] = None
        restored.append(restored_row)
    if fingerprint(normalized_scientific_rows(restored)) != before:
        raise ResumeError("prepared publication ledger suffix contains unexplained drift")
    child_run_id = str(identity["child_run_id"])
    operation = str(identity["operation"])
    writes = []
    for row in new_rows:
        run = ledger.get_run(str(row["run_id"]))
        lineage = tuple({
            "superseded_row_id": str(previous["id"]),
            "superseded_by_row_id": str(row["id"]),
        } for previous in history if previous.get("superseded_by") == row["id"])
        writes.append(WriteRecord(
            row_id=str(row["id"]), stable_content_key=content_key(row),
            agent=str(run["agent"]), child_run_id=child_run_id,
            operation=operation, supersession_lineage=lineage,
        ).to_dict())
    result = dict(document)
    result.update({
        "state": "ledger_committed", "writes": writes, "appended": len(writes),
        "skipped": 0,
        "superseded": sum(
            str(row["id"]) not in new_ids and row.get("superseded_by") in new_ids
            for row in history
        ),
        "ledger_after": actual, "recovered_from_prepared": True,
    })
    return result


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
    final_snapshot_id: str | None = None,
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
    # Attempts retry one exact operation, not every unrelated invocation of a
    # shared adapter. For example initial inference publication uses reserved
    # attempts 101-103 before targeted curation may legitimately use 10-11.
    # The supervisor separately enforces globally unique child identities.
    attempts_by_tool: dict[tuple[str, str, str], list[int]] = {}
    for event in terminal:
        attempts_by_tool.setdefault(
            (event.phase, event.tool, event.input_fingerprint), [],
        ).append(event.attempt)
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
    if final_snapshot_id is not None:
        if not snapshot_ids:
            errors.append("final snapshot evaluation lacks its inference snapshot identity")
        if manifest.inference_snapshot_id is not None and snapshot_ids and snapshot_ids[0] != manifest.inference_snapshot_id:
            errors.append("evaluated inference snapshot differs from durable manifest")
        if manifest.final_snapshot_id is not None and final_snapshot_id != manifest.final_snapshot_id:
            errors.append("evaluated final snapshot differs from durable manifest")
        for label, snapshot_id in (("inference", snapshot_ids[0] if snapshot_ids else ""), ("final", final_snapshot_id)):
            if len(snapshot_id) != 64 or any(character not in "0123456789abcdef" for character in snapshot_id):
                errors.append(f"evaluated {label} snapshot identity is malformed")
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
