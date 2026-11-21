"""Serialized curation writes and honest cross-store phase publication."""
from __future__ import annotations

import os
import shutil
import tempfile
import threading
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.homology.artefacts import validate_transfer_record
from bromodomain_triage.targets.seed import TargetSeed

from .acquisition import publish_bioactivity_candidates, publish_structure_candidates
from .errors import PublicationError
from .inference import read_homology_requests
from .models import (
    CandidateBatch,
    InferenceResult,
    POLICY_DEFAULT,
    WriteRecord,
    canonical_json,
    content_key,
)
from .persistence import (
    assert_safe_document, atomic_write_bytes, atomic_write_json,
    derive_prepared_ledger_commit, ledger_state_fingerprint, sha256_file,
)
from bromodomain_triage.homology.ledger import write_homology_inferences
from bromodomain_triage.promiscuity.ledger_writer import write_observed_binding_rows

if TYPE_CHECKING:
    from bromodomain_triage.ingest import PreparedScreenBatch

_PHASES = ("prepared", "ledger_committed", "artifacts_pending", "verified", "phase_committed")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _writing_agent(ledger: Ledger, row: Mapping[str, object]) -> str:
    return str(ledger.get_run(str(row["run_id"]))["agent"])


def _inhouse_replay_rows(rows: Sequence[Mapping[str, object]]) -> tuple[str, ...]:
    """Compare scientific/run payloads while ignoring storage and run metadata."""
    metadata = {
        "id", "created_at", "superseded_by", "agent", "started_at", "config_hash", "code_version",
    }
    return tuple(sorted(
        canonical_json({key: value for key, value in row.items() if key not in metadata and value is not None})
        for row in rows
    ))


def _is_exact_current_inhouse_batch(
    prepared: PreparedScreenBatch, ledger: Ledger,
    existing: Sequence[Mapping[str, object]],
) -> bool:
    if not existing or any(row.get("superseded_by") is not None for row in existing):
        return False
    if _inhouse_replay_rows(prepared.rows) != _inhouse_replay_rows(existing):
        return False
    expected_agents = {str(row.get("agent")) for row in prepared.rows}
    return len(expected_agents) == 1 and all(
        _writing_agent(ledger, row) == next(iter(expected_agents)) for row in existing
    )


class PhaseJournal:
    """One durable phase journal; later states never erase an earlier failure."""

    def __init__(self, path: str | Path, *, phase_id: str) -> None:
        self.path = Path(path)
        self.phase_id = phase_id
        if self.path.exists():
            import json
            try:
                document = json.loads(self.path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as exc:
                raise PublicationError("phase journal is missing or malformed") from exc
            if not isinstance(document, dict):
                raise PublicationError("phase journal must be a JSON object")
            if document.get("schema_version") != 1 or document.get("phase_id") != phase_id:
                raise PublicationError("phase journal identity/schema mismatch")
            if document.get("state") not in _PHASES:
                raise PublicationError("phase journal has an unknown state")
            if not isinstance(document.get("history"), list):
                raise PublicationError("phase journal history must be a list")
            self._document = document
        else:
            self._document = {
                "schema_version": 1, "phase_id": phase_id, "state": "prepared",
                "history": [{"state": "prepared", "at": _now()}],
                "artifacts": {}, "writes": [], "error": None, "committed": False,
            }
            self._save()

    def _save(self) -> None:
        atomic_write_json(self.path, self._document, safe=True)

    @property
    def state(self) -> str:
        return str(self._document["state"])

    @property
    def committed(self) -> bool:
        return self.state == "phase_committed" and self._document.get("committed") is True

    @property
    def document(self) -> dict:
        return dict(self._document)

    def prepare(self, **details: object) -> None:
        """Durably bind operation/artifact identity before the first mutation."""
        if self.state != "prepared":
            raise PublicationError("journal identity can only be bound while prepared")
        for name, value in details.items():
            if name in self._document and self._document[name] != value:
                raise PublicationError(f"prepared journal identity {name!r} was rebound")
        self._document.update(details)
        self._save()

    def mark_writer_complete(self) -> None:
        """Authenticate that the complete writer returned before journaling."""
        if self.state != "prepared" or "ledger_before" not in self._document:
            raise PublicationError("writer completion requires a prepared ledger operation")
        self._document["writer_completed"] = True
        self._save()

    def advance(self, state: str, **details: object) -> None:
        if state not in _PHASES:
            raise PublicationError(f"unknown phase journal state {state!r}")
        expected = _PHASES[_PHASES.index(self.state) + 1] if self.state != "phase_committed" else None
        if state != expected:
            raise PublicationError(f"invalid journal transition {self.state!r} -> {state!r}")
        self._document.update(details)
        self._document["state"] = state
        self._document["committed"] = state == "phase_committed"
        self._document["history"].append({"state": state, "at": _now()})
        self._save()

    def fail(self, error: BaseException) -> None:
        """Record a handled failure without forging a new phase state or rollback."""
        self._document["error"] = f"{type(error).__name__}: {error}"
        self._document["history"].append({"state": self.state, "error_at": _now()})
        self._save()

    def require_committed(self) -> None:
        if not self.committed:
            raise PublicationError(
                f"phase {self.phase_id!r} stopped at {self.state!r}; inference/assessment is forbidden"
            )


@dataclass(frozen=True)
class PublicationOutcome:
    appended: int
    skipped: int
    superseded: int
    writes: tuple[WriteRecord, ...]
    artifact_hashes: dict[str, str]
    phase_committed: bool

    @property
    def zero_rows(self) -> bool:
        return self.appended == 0

    def logical_output(self) -> dict[str, object]:
        return {
            "appended": self.appended, "skipped": self.skipped,
            "superseded": self.superseded, "phase_committed": self.phase_committed,
            "writes": sorted(({
                "stable_content_key": write.stable_content_key,
                "agent": write.agent, "operation": write.operation,
            } for write in self.writes), key=canonical_json),
            "artifact_content": sorted(self.artifact_hashes.values()),
        }


ArtifactWriter = Callable[[], Mapping[str, str | Path]]
ArtifactVerifier = Callable[[Mapping[str, Path]], None]


def _safe_public_json(document: object) -> None:
    """Inspect JSON while recognizing validated public homology score fields.

    A transfer record's ``structure`` object contains only numeric similarity
    components and coordinate coverage, not a chemical structure. Validate that
    existing public schema before masking this one field for the generic secret/
    confidential-payload walk; arbitrary ``structure`` payloads remain refused.
    """
    candidate = document
    if isinstance(document, Mapping) and "structure" in document:
        try:
            validate_transfer_record(document)
        except Exception as exc:
            raise PublicationError("unvalidated structure payload in public artifact") from exc
        candidate = {key: value for key, value in document.items() if key != "structure"}
        candidate["validated_public_transfer_scores"] = True
    assert_safe_document(candidate)


def assert_safe_public_artifact(path: str | Path) -> None:
    """Recursively inspect structured public artifacts before publication."""
    path = Path(path)
    if path.suffix == ".json":
        import json
        _safe_public_json(json.loads(path.read_text(encoding="utf-8")))
    elif path.suffix == ".jsonl":
        import json
        for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if line.strip():
                try:
                    document = json.loads(line)
                except json.JSONDecodeError as exc:
                    raise PublicationError(f"public JSONL artifact line {line_number} is malformed") from exc
                _safe_public_json(document)


def public_artifact_paths(result: InferenceResult) -> list[Path]:
    """Validate the public/private output envelope before it crosses the barrier."""
    if result.status not in {"completed", "completed_empty"}:
        raise PublicationError("failed/refused inference cannot be published")
    if set(result.artifacts) != {"public", "private"}:
        raise PublicationError("inference artifacts must declare exactly public and private lists")
    public = result.artifacts["public"]
    private = result.artifacts["private"]
    if not isinstance(public, list) or not isinstance(private, list):
        raise PublicationError("inference artifact paths must be lists")
    if any(not isinstance(path, str) or not path for path in (*public, *private)):
        raise PublicationError("inference artifact paths must be non-empty strings")
    paths = [Path(path) for path in public]
    names = [path.name for path in paths]
    if len(names) != len(set(names)) or any(name in {"", ".", ".."} for name in names):
        raise PublicationError("public inference artifact filenames must be unique and safe")
    return paths


def atomic_artifact_writer(
    result: InferenceResult,
    destination: str | Path,
    *,
    verifier: ArtifactVerifier | None = None,
) -> ArtifactWriter:
    """Stage a complete public artifact set, validate it, then rename once.

    Re-invocation after a post-publication crash verifies the existing set and
    returns it without replacing or duplicating files.
    """
    sources = public_artifact_paths(result)
    destination = Path(destination)

    def write() -> dict[str, Path]:
        expected = {source.name: destination / source.name for source in sources}
        if destination.exists():
            if destination.is_symlink() or not destination.is_dir():
                raise PublicationError("published artifact destination is not a private directory")
            entries = list(destination.iterdir())
            actual = {path.name for path in entries}
            if (
                actual != set(expected)
                or any(path.is_symlink() or not path.is_file() for path in entries)
                or any(path.is_symlink() or not path.is_file() for path in expected.values())
            ):
                raise PublicationError("resumed published artifact set is missing or contradictory")
            for path in expected.values():
                assert_safe_public_artifact(path)
            if verifier is not None:
                verifier(expected)
            return expected
        destination.parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=destination.name + ".", dir=destination.parent))
        try:
            staged: dict[str, Path] = {}
            for source in sources:
                if source.is_symlink() or not source.is_file():
                    raise PublicationError(f"staged public artifact is missing or a symlink: {source.name}")
                assert_safe_public_artifact(source)
                target = staging / source.name
                atomic_write_bytes(target, source.read_bytes())
                staged[source.name] = target
            if verifier is not None:
                verifier(staged)
            os.replace(staging, destination)
            return {name: destination / path.name for name, path in staged.items()}
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise

    # The coordinator persists this identity before staging. Function attributes
    # keep the existing callable ArtifactWriter API additive.
    write.artifact_destination = str(destination.resolve())
    write.artifact_files = tuple(sorted(path.name for path in sources))
    write.snapshot_id = result.snapshot_id
    return write


def _artifact_journal_details(writer: ArtifactWriter) -> dict[str, object]:
    destination = getattr(writer, "artifact_destination", None)
    files = getattr(writer, "artifact_files", None)
    snapshot_id = getattr(writer, "snapshot_id", None)
    if destination is None and files is None and snapshot_id is None:
        return {}
    if (
        not isinstance(destination, str) or not destination
        or not isinstance(files, tuple) or not files
        or any(not isinstance(name, str) or not name or Path(name).name != name for name in files)
        or len(set(files)) != len(files)
        or not isinstance(snapshot_id, str) or not snapshot_id
    ):
        raise PublicationError("artifact writer lacks a valid destination/file/snapshot identity")
    return {
        "artifact_destination": destination,
        "artifact_files": list(files),
        "snapshot_id": snapshot_id,
    }


def bind_artifact_journal(journal: PhaseJournal, writer: ArtifactWriter) -> None:
    """Bind or verify the exact atomic artifact set for this publication."""
    details = _artifact_journal_details(writer)
    if not details:
        return
    if journal.state == "prepared":
        journal.prepare(**details)
        return
    for name, expected in details.items():
        if journal.document.get(name) != expected:
            raise PublicationError(f"publication journal artifact identity {name!r} differs")


def _publication_outcome(
    ledger: Ledger,
    *,
    written_ids: Sequence[str],
    before: Mapping[str, object],
    child_run_id: str,
    operation: str,
    skipped: int,
    artifacts: Mapping[str, str],
    supersession_lineage: Mapping[str, Sequence[Mapping[str, str]]] | None = None,
) -> PublicationOutcome:
    history = {row["id"]: row for row in ledger.query(include_superseded=True)}
    if any(row_id not in history for row_id in written_ids):
        raise PublicationError("successful writer returned an absent evidence row")
    writes = tuple(
        WriteRecord(
            row_id=row_id, stable_content_key=content_key(history[row_id]),
            agent=_writing_agent(ledger, history[row_id]), child_run_id=child_run_id,
            operation=operation,
            supersession_lineage=tuple(dict(link) for link in (supersession_lineage or {}).get(row_id, ())),
        )
        for row_id in written_ids
    )
    superseded = sum(
        row_id in before and before[row_id] is None
        and history[row_id].get("superseded_by") is not None
        for row_id in before
    )
    return PublicationOutcome(
        appended=len(writes), skipped=skipped, superseded=superseded,
        writes=writes, artifact_hashes=dict(artifacts), phase_committed=True,
    )


class CurationWriteCoordinator:
    """The sole write-capable adapter used by supervised acquisition/inference."""

    def __init__(
        self,
        ledger_path: str | Path,
        registry_path: str | Path,
        *,
        seed: TargetSeed,
        conflict_policy: str = POLICY_DEFAULT,
    ) -> None:
        self.ledger_path = Path(ledger_path)
        self.registry_path = Path(registry_path)
        self.seed = seed
        self.conflict_policy = conflict_policy
        self._lock = threading.Lock()
        init_ledger(self.ledger_path)
        init_registry(self.registry_path)

    @staticmethod
    def _none() -> dict[str, str | Path]:
        return {}

    def _prepare_ledger_append(
        self,
        journal: PhaseJournal,
        ledger: Ledger,
        *,
        child_run_id: str,
        operation: str,
        run_ids: Sequence[str],
        artifact_writer: ArtifactWriter,
        ledger_before: str,
        extra_identity: Mapping[str, object] | None = None,
        publication_kind: str | None = None,
    ) -> None:
        """Authenticate the append window before invoking any legacy writer."""
        bind_artifact_journal(journal, artifact_writer)
        owners = sorted(set(run_ids))
        previous_ids = sorted(
            str(row["id"]) for row in ledger.query(include_superseded=True)
            if str(row["run_id"]) in owners
        )
        journal.prepare(
            idempotency_key={
                "child_run_id": child_run_id, "operation": operation,
                **dict(extra_identity or {}),
            },
            ledger_before=ledger_before,
            append_run_ids=owners,
            append_previous_row_ids=previous_ids,
            **({"publication_kind": publication_kind} if publication_kind else {}),
        )

    def _recover_prepared(self, journal: PhaseJournal) -> bool:
        """Advance only an exact writer-owned post-append suffix, if present."""
        if journal.state != "prepared" or "ledger_before" not in journal.document:
            return False
        with self._lock, Ledger(self.ledger_path) as ledger:
            recovered = derive_prepared_ledger_commit(journal.document, ledger)
        if recovered is None:
            return False
        details = {
            name: value for name, value in recovered.items()
            if name not in {"schema_version", "phase_id", "state", "history", "committed"}
        }
        journal.advance("ledger_committed", **details)
        return True

    def publish(
        self,
        batch: CandidateBatch,
        *,
        child_run_id: str,
        journal: PhaseJournal,
        artifact_writer: ArtifactWriter | None = None,
        operation: str = "append",
    ) -> PublicationOutcome:
        """Serialize curation, ledger append, artifact publication and verification.

        An artifact exception is propagated after journaling.  Already appended
        evidence is never deleted and ``phase_committed`` remains false.
        """
        artifact_writer = artifact_writer or self._none
        if journal.state != "prepared":
            raise PublicationError("a new publication requires a fresh prepared journal")
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger, CompoundRegistry(self.registry_path) as registry:
                    ledger_before = ledger_state_fingerprint(ledger)
                    before = {
                        row["id"]: row.get("superseded_by")
                        for row in ledger.query(include_superseded=True)
                    }
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id, operation=operation,
                        run_ids=(child_run_id,), artifact_writer=artifact_writer,
                        ledger_before=ledger_before,
                        extra_identity={"batch_id": batch.batch_id},
                    )
                    if batch.source == "pdb":
                        report = publish_structure_candidates(
                            batch, ledger, registry, seed=self.seed, run_id=child_run_id
                        )
                    else:
                        report = publish_bioactivity_candidates(
                            batch, ledger, registry, seed=self.seed, run_id=child_run_id
                        )
                    journal.mark_writer_complete()
                    history = {
                        row["id"]: row for row in ledger.query(include_superseded=True)
                    }
                    writes = tuple(
                        WriteRecord(
                            row_id=row_id,
                            stable_content_key=content_key(history[row_id]),
                            agent=_writing_agent(ledger, history[row_id]),
                            child_run_id=child_run_id,
                            operation=operation,
                        )
                        for row_id in report.written_ids
                    )
                    superseded = sum(
                        row_id in before and before[row_id] is None and history[row_id].get("superseded_by") is not None
                        for row_id in before
                    )
                    journal.advance(
                        "ledger_committed",
                        writes=[write.to_dict() for write in writes],
                        appended=len(writes), skipped=len(report.skipped), superseded=superseded,
                        ledger_before=ledger_before, ledger_after=ledger_state_fingerprint(ledger),
                    )
                journal.advance("artifacts_pending")
                paths = dict(artifact_writer())
                hashes: dict[str, str] = {}
                for name, path in sorted(paths.items()):
                    if not name or not Path(path).is_file():
                        raise PublicationError(f"required artifact {name!r} was not published")
                    hashes[name] = sha256_file(path)
                journal.advance("verified", artifacts=hashes)
                journal.advance("phase_committed")
                return PublicationOutcome(
                    appended=len(writes), skipped=len(report.skipped), superseded=superseded,
                    writes=writes, artifact_hashes=hashes, phase_committed=True,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def publish_rows(
        self,
        rows: list[Mapping[str, object]],
        *,
        child_run_id: str,
        journal: PhaseJournal,
        artifact_writer: ArtifactWriter | None = None,
        operation: str = "inferred",
    ) -> PublicationOutcome:
        """Coordinator-only publication of already curated inference rows."""
        if operation not in {"inferred", "correction_winner", "decision_winner", "append"}:
            raise PublicationError(f"invalid coordinated write operation {operation!r}")
        artifact_writer = artifact_writer or self._none
        if journal.state != "prepared":
            raise PublicationError("a new publication requires a fresh prepared journal")
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger:
                    ledger_before = ledger_state_fingerprint(ledger)
                    before = {
                        row["id"]: row.get("superseded_by")
                        for row in ledger.query(include_superseded=True)
                    }
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id, operation=operation,
                        run_ids=sorted({str(row["run_id"]) for row in rows}),
                        artifact_writer=artifact_writer, ledger_before=ledger_before,
                    )
                    written_ids = ledger.append(rows) if rows else []
                    journal.mark_writer_complete()
                    history = {row["id"]: row for row in ledger.query(include_superseded=True)}
                    writes = tuple(
                        WriteRecord(
                            row_id=row_id, stable_content_key=content_key(history[row_id]),
                            agent=_writing_agent(ledger, history[row_id]), child_run_id=child_run_id,
                            operation=operation,
                        ) for row_id in written_ids
                    )
                    superseded = sum(
                        before[row_id] is None and history[row_id].get("superseded_by") is not None
                        for row_id in before
                    )
                    journal.advance(
                        "ledger_committed", writes=[write.to_dict() for write in writes],
                        appended=len(writes), skipped=0, superseded=superseded,
                        ledger_before=ledger_before, ledger_after=ledger_state_fingerprint(ledger),
                    )
                journal.advance("artifacts_pending")
                paths = dict(artifact_writer())
                hashes: dict[str, str] = {}
                for name, path in sorted(paths.items()):
                    if not name or not Path(path).is_file():
                        raise PublicationError(f"required artifact {name!r} was not published")
                    hashes[name] = sha256_file(path)
                journal.advance("verified", artifacts=hashes)
                journal.advance("phase_committed")
                return PublicationOutcome(
                    appended=len(writes), skipped=0, superseded=superseded,
                    writes=writes, artifact_hashes=hashes, phase_committed=True,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def publish_prepared_inhouse(
        self,
        prepared: PreparedScreenBatch,
        *,
        child_run_id: str,
        journal: PhaseJournal,
        artifact_writer: ArtifactWriter | None = None,
        allow_exact_replay: bool = False,
    ) -> PublicationOutcome:
        """Prepared in-house candidates enter only through this coordinator.

        Exact replay is opt-in for private validation snapshots. It preserves an
        identical current batch without writes; conflicting reingestion still
        reaches the established append-only duplicate-batch refusal.
        """
        from bromodomain_triage.ingest import publish_screen_batch
        artifact_writer = artifact_writer or self._none
        if journal.state != "prepared":
            raise PublicationError("a new publication requires a fresh prepared journal")
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger, CompoundRegistry(self.registry_path) as registry:
                    ledger_before = ledger_state_fingerprint(ledger)
                    before = {
                        row["id"]: row.get("superseded_by")
                        for row in ledger.query(include_superseded=True)
                    }
                    existing = ledger.query({"run_id": prepared.run_id}, include_superseded=True)
                    exact_replay = allow_exact_replay and _is_exact_current_inhouse_batch(
                        prepared, ledger, existing,
                    )
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id, operation="append",
                        run_ids=(prepared.run_id,), artifact_writer=artifact_writer,
                        ledger_before=ledger_before,
                        extra_identity={"batch_id": prepared.batch.batch_id},
                    )
                    if exact_replay:
                        report = None
                    else:
                        report = publish_screen_batch(prepared, ledger, registry)
                    journal.mark_writer_complete()
                    history = {row["id"]: row for row in ledger.query(include_superseded=True)}
                    writes = () if exact_replay else tuple(
                        WriteRecord(
                            row_id=row_id, stable_content_key=content_key(history[row_id]),
                            agent=_writing_agent(ledger, history[row_id]), child_run_id=child_run_id,
                            operation="append",
                        ) for row_id in report.row_ids
                    )
                    appended = len(writes)
                    skipped = len(prepared.rows) if exact_replay else 0
                    journal.advance(
                        "ledger_committed", writes=[write.to_dict() for write in writes],
                        appended=appended, skipped=skipped,
                        superseded=sum(before[row_id] is None and history[row_id].get("superseded_by") is not None for row_id in before),
                        ledger_before=ledger_before, ledger_after=ledger_state_fingerprint(ledger),
                    )
                journal.advance("artifacts_pending")
                paths = dict(artifact_writer())
                hashes = {}
                for name, path in sorted(paths.items()):
                    if not Path(path).is_file():
                        raise PublicationError(f"required artifact {name!r} was not published")
                    hashes[name] = sha256_file(path)
                journal.advance("verified", artifacts=hashes)
                journal.advance("phase_committed")
                return PublicationOutcome(
                    appended=appended, skipped=skipped, superseded=0, writes=writes,
                    artifact_hashes=hashes, phase_committed=True,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def resume(
        self,
        journal: PhaseJournal,
        *,
        artifact_writer: ArtifactWriter | None = None,
    ) -> PublicationOutcome:
        """Resume after ledger/artifact failure without repeating an append."""
        artifact_writer = artifact_writer or self._none
        bind_artifact_journal(journal, artifact_writer)
        if journal.state == "prepared" and not self._recover_prepared(journal):
            raise PublicationError("a prepared journal has no completed append to resume")
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger:
                    history = {row["id"]: row for row in ledger.query(include_superseded=True)}
                    writes: list[WriteRecord] = []
                    for raw in journal.document.get("writes", []):
                        write = WriteRecord.from_dict(raw)
                        row = history.get(write.row_id)
                        if row is None or content_key(row) != write.stable_content_key:
                            raise PublicationError("journal ledger write is missing or contradictory")
                        if _writing_agent(ledger, row) != write.agent:
                            raise PublicationError("journal writing agent differs from ledger run metadata")
                        writes.append(write)
                paths: dict[str, str | Path] | None = None
                if journal.state == "ledger_committed":
                    journal.advance("artifacts_pending")
                if journal.state == "artifacts_pending":
                    paths = dict(artifact_writer())
                    hashes: dict[str, str] = {}
                    for name, path in sorted(paths.items()):
                        if not name or Path(path).is_symlink() or not Path(path).is_file():
                            raise PublicationError(f"required artifact {name!r} was not safely published")
                        hashes[name] = sha256_file(path)
                    journal.advance("verified", artifacts=hashes)
                if journal.state == "verified":
                    if paths is None:
                        paths = dict(artifact_writer())
                    for name, expected in journal.document.get("artifacts", {}).items():
                        path = paths.get(name)
                        if path is None or sha256_file(path) != expected:
                            raise PublicationError(f"verified artifact {name!r} changed before phase commit")
                    journal.advance("phase_committed")
                return PublicationOutcome(
                    appended=len(writes), skipped=int(journal.document.get("skipped", 0)),
                    superseded=int(journal.document.get("superseded", 0)),
                    writes=tuple(writes),
                    artifact_hashes=dict(journal.document.get("artifacts", {})),
                    phase_committed=True,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def _finish_locked(
        self,
        journal: PhaseJournal,
        *,
        child_run_id: str,
        written_ids: Sequence[str],
        before: Mapping[str, object],
        operation: str,
        skipped: int,
        artifact_writer: ArtifactWriter,
        supersession_lineage: Mapping[str, Sequence[Mapping[str, str]]] | None = None,
        ledger_before: str | None = None,
    ) -> PublicationOutcome:
        journal.mark_writer_complete()
        with Ledger(self.ledger_path) as ledger:
            ledger_before = ledger_before or ledger_state_fingerprint(ledger)
            outcome = _publication_outcome(
                ledger, written_ids=written_ids, before=before,
                child_run_id=child_run_id, operation=operation, skipped=skipped,
                artifacts={}, supersession_lineage=supersession_lineage,
            )
            journal.advance(
                "ledger_committed", writes=[write.to_dict() for write in outcome.writes],
                appended=outcome.appended, skipped=skipped, superseded=outcome.superseded,
                ledger_before=ledger_before, ledger_after=ledger_state_fingerprint(ledger),
            )
        journal.advance("artifacts_pending")
        paths = dict(artifact_writer())
        hashes: dict[str, str] = {}
        for name, path in sorted(paths.items()):
            if not name or Path(path).is_symlink() or not Path(path).is_file():
                raise PublicationError(f"required artifact {name!r} was not safely published")
            hashes[name] = sha256_file(path)
        journal.advance("verified", artifacts=hashes)
        journal.advance("phase_committed", verification="ledger-and-artifact-v1")
        return PublicationOutcome(
            appended=outcome.appended, skipped=outcome.skipped,
            superseded=outcome.superseded, writes=outcome.writes,
            artifact_hashes=hashes, phase_committed=True,
        )

    def _journal_for(self, payload: Mapping[str, object], context) -> PhaseJournal:
        path = payload.get("journal_path")
        if not isinstance(path, str) or not path:
            raise PublicationError("coordinated publication requires a durable journal path")
        return PhaseJournal(path, phase_id=f"{context.run_id}:{context.child_run_id}:{context.phase}")

    def adapter(self, payload: Mapping[str, object], context) -> PublicationOutcome:
        """Statically bound ``curation_write`` implementation used by Supervisor."""
        kind = payload.get("kind")
        journal_path = Path(str(payload.get("journal_path") or ""))
        # The journal path is the stable operation identity. A replacement
        # curation child may reconcile it after a crash; embedding the fresh
        # child ID here would make legitimate authenticated resume impossible.
        phase_id = f"{context.run_id}:{context.phase}:{journal_path.resolve()}"
        journal = PhaseJournal(journal_path, phase_id=phase_id)
        writer = self._none
        if kind in {"homology", "derived"}:
            result = payload.get("result")
            destination = payload.get("artifact_destination")
            if not isinstance(result, InferenceResult) or not isinstance(destination, str) or not destination:
                raise PublicationError("inference publication lacks its typed result/destination")
            writer = atomic_artifact_writer(result, destination)
        bind_artifact_journal(journal, writer)
        writer_child_run_id = context.child_run_id
        if journal.state == "prepared" and "idempotency_key" in journal.document:
            identity = journal.document["idempotency_key"]
            if (
                not isinstance(identity, Mapping)
                or not isinstance(identity.get("child_run_id"), str)
                or not identity["child_run_id"]
                or not isinstance(identity.get("operation"), str)
                or not identity["operation"]
            ):
                raise PublicationError("prepared journal has an invalid writer identity")
            # A rollback retry gets a fresh supervisor/child trace, but it must
            # reuse the original writer/run identity already bound in the
            # journal. Rebinding would weaken exactly-once operation identity.
            writer_child_run_id = identity["child_run_id"]
        if journal.state != "prepared" or self._recover_prepared(journal):
            # A journal-authenticated append is never followed by another writer
            # invocation, even when the supervisor allocates a recovery child.
            outcome = self.resume(journal, artifact_writer=writer)
        else:
            try:
                if kind == "homology":
                    outcome = self.publish_homology(
                        payload["result"], child_run_id=writer_child_run_id, journal=journal,
                        artifact_destination=Path(str(payload["artifact_destination"])),
                    )
                elif kind == "derived":
                    outcome = self.publish_derived(
                        payload["result"], child_run_id=writer_child_run_id, journal=journal,
                        artifact_destination=Path(str(payload["artifact_destination"])),
                    )
                elif kind == "decision":
                    outcome = self.apply_curator_decision(
                        payload["decision"], child_run_id=writer_child_run_id, journal=journal,
                    )
                elif kind == "correction":
                    outcome = self.apply_observation_correction(
                        payload["correction"], child_run_id=writer_child_run_id, journal=journal,
                        decision=payload.get("decision"),
                    )
                elif kind == "prepared_inhouse":
                    outcome = self.publish_prepared_inhouse(
                        payload["prepared"], child_run_id=writer_child_run_id, journal=journal,
                        allow_exact_replay=payload.get("allow_exact_replay") is True,
                    )
                elif kind == "candidate":
                    outcome = self.publish_candidate(
                        payload["batch"], child_run_id=writer_child_run_id, journal=journal,
                    )
                else:
                    raise PublicationError(f"unknown statically declared curation operation {kind!r}")
            except BaseException as exc:
                if journal.state == "prepared":
                    journal.fail(exc)
                raise
        prefix = str(payload.get("artifact_prefix") or "").strip("/")
        if prefix:
            outcome = PublicationOutcome(
                appended=outcome.appended, skipped=outcome.skipped,
                superseded=outcome.superseded, writes=outcome.writes,
                artifact_hashes={
                    f"{prefix}/{name}": digest
                    for name, digest in outcome.artifact_hashes.items()
                },
                phase_committed=outcome.phase_committed,
            )
        return outcome

    def publish_candidate(
        self,
        batch: CandidateBatch,
        *,
        child_run_id: str,
        journal: PhaseJournal,
    ) -> PublicationOutcome:
        """Curate/replay candidates with the original source-specific writer."""
        if not isinstance(batch, CandidateBatch):
            raise PublicationError("candidate publication requires a typed CandidateBatch")
        artifact_writer = self._none
        with self._lock:
            try:
                init_ledger(self.ledger_path)
                init_registry(self.registry_path)
                with Ledger(self.ledger_path) as ledger, CompoundRegistry(self.registry_path) as registry:
                    ledger_before = ledger_state_fingerprint(ledger)
                    before = {row["id"]: row.get("superseded_by") for row in ledger.query(include_superseded=True)}
                    run_ids = () if batch.source == "zinc-availability" else (child_run_id,)
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id, operation="replay",
                        run_ids=run_ids, artifact_writer=artifact_writer,
                        ledger_before=ledger_before,
                        extra_identity={"batch_id": batch.batch_id},
                    )
                    if batch.source == "pdb":
                        report = publish_structure_candidates(
                            batch, ledger, registry, seed=self.seed, run_id=child_run_id,
                        )
                    elif batch.source == "pdb-exact-lookup":
                        report = write_observed_binding_rows(
                            batch.candidates, ledger, registry, run_id=child_run_id,
                        )
                    elif batch.source == "zinc-availability":
                        # Auxiliary availability remains a validated versioned input,
                        # exactly as in the legacy pipeline; it is not evidence to append.
                        class _Report:
                            written_ids: list[str] = []
                            skipped: list[dict[str, object]] = []
                        report = _Report()
                    else:
                        report = publish_bioactivity_candidates(
                            batch, ledger, registry, seed=self.seed, run_id=child_run_id,
                        )
                    journal.mark_writer_complete()
                    outcome = _publication_outcome(
                        ledger, written_ids=report.written_ids, before=before,
                        child_run_id=child_run_id, operation="replay",
                        skipped=len(report.skipped), artifacts={},
                    )
                    journal.advance(
                        "ledger_committed", writes=[write.to_dict() for write in outcome.writes],
                        appended=outcome.appended, skipped=outcome.skipped,
                        superseded=outcome.superseded,
                        idempotency_key={
                            "batch_id": batch.batch_id, "child_run_id": child_run_id,
                            "operation": "replay",
                        },
                        ledger_before=ledger_before, ledger_after=ledger_state_fingerprint(ledger),
                    )
                journal.advance("artifacts_pending")
                paths = dict(artifact_writer())
                journal.advance("verified", artifacts={
                    name: sha256_file(path) for name, path in sorted(paths.items())
                })
                journal.advance("phase_committed", verification="ledger-and-artifact-v1")
                return outcome
            except BaseException as exc:
                journal.fail(exc)
                raise

    def apply_curator_decision(
        self,
        decision,
        *,
        child_run_id: str,
        journal: PhaseJournal,
        artifact_writer: ArtifactWriter | None = None,
    ) -> PublicationOutcome:
        """Journaled exact-key arbitration; no direct worker ledger capability."""
        from .conflicts import apply_decision
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger:
                    ledger_before = ledger_state_fingerprint(ledger)
                    before = {row["id"]: row.get("superseded_by") for row in ledger.query(include_superseded=True)}
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id,
                        operation="decision_winner", run_ids=(decision.decision_run_id,),
                        artifact_writer=artifact_writer or self._none,
                        ledger_before=ledger_before,
                        extra_identity={"decision_id": decision.decision_id},
                    )
                    applied = apply_decision(
                        ledger, decision, expected_policy=self.conflict_policy,
                    )
                lineage = {
                    applied.winner_row_id: tuple({
                        "superseded_row_id": row_id,
                        "superseded_by_row_id": applied.winner_row_id,
                    } for row_id in applied.superseded_row_ids),
                }
                return self._finish_locked(
                    journal, child_run_id=child_run_id,
                    written_ids=(applied.winner_row_id,), before=before,
                    operation=applied.operation, skipped=0,
                    artifact_writer=artifact_writer or self._none,
                    supersession_lineage=lineage, ledger_before=ledger_before,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def apply_observation_correction(
        self,
        correction,
        *,
        child_run_id: str,
        journal: PhaseJournal,
        decision=None,
        artifact_writer: ArtifactWriter | None = None,
    ) -> PublicationOutcome:
        """Journaled same-observation correction under the declared policy."""
        from .conflicts import apply_correction
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger:
                    ledger_before = ledger_state_fingerprint(ledger)
                    before = {row["id"]: row.get("superseded_by") for row in ledger.query(include_superseded=True)}
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id,
                        operation="correction_winner",
                        run_ids=(correction.correction_id,),
                        artifact_writer=artifact_writer or self._none,
                        ledger_before=ledger_before,
                        extra_identity={"correction_id": correction.correction_id},
                    )
                    applied = apply_correction(
                        ledger, correction, decision=decision,
                        expected_policy=self.conflict_policy,
                    )
                lineage = {
                    applied.winner_row_id: tuple({
                        "superseded_row_id": row_id,
                        "superseded_by_row_id": applied.winner_row_id,
                    } for row_id in applied.superseded_row_ids),
                }
                return self._finish_locked(
                    journal, child_run_id=child_run_id,
                    written_ids=(applied.winner_row_id,), before=before,
                    operation=applied.operation, skipped=0,
                    artifact_writer=artifact_writer or self._none,
                    supersession_lineage=lineage, ledger_before=ledger_before,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def publish_homology(
        self,
        result: InferenceResult,
        *,
        child_run_id: str,
        journal: PhaseJournal,
        artifact_destination: str | Path,
    ) -> PublicationOutcome:
        """Write accepted homology rows through its legacy idempotent writer."""
        requests = read_homology_requests(result)
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger:
                    ledger_before = ledger_state_fingerprint(ledger)
                    before = {row["id"]: row.get("superseded_by") for row in ledger.query(include_superseded=True)}
                    artifact_writer = atomic_artifact_writer(result, artifact_destination)
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id, operation="inferred",
                        run_ids=(child_run_id,), artifact_writer=artifact_writer,
                        ledger_before=ledger_before, publication_kind="homology",
                    )
                    report = write_homology_inferences(requests, ledger, run_id=child_run_id)
                    written_ids = list(report.written_ids)
                    skipped = len(report.skipped)
                return self._finish_locked(
                    journal, child_run_id=child_run_id, written_ids=written_ids,
                    before=before, operation="inferred", skipped=skipped,
                    ledger_before=ledger_before,
                    artifact_writer=artifact_writer,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def publish_derived(
        self,
        result: InferenceResult,
        *,
        child_run_id: str,
        journal: PhaseJournal,
        artifact_destination: str | Path,
    ) -> PublicationOutcome:
        """Publish a validated chemotype/recurrence artifact without inventing rows."""
        if result.tool not in {"chemotype-inference", "promiscuity-inference"}:
            raise PublicationError("derived publication accepts chemotype or recurrence only")
        artifact_writer = atomic_artifact_writer(result, artifact_destination)
        with self._lock:
            try:
                with Ledger(self.ledger_path) as ledger:
                    ledger_before = ledger_state_fingerprint(ledger)
                    self._prepare_ledger_append(
                        journal, ledger, child_run_id=child_run_id, operation="inferred",
                        run_ids=(), artifact_writer=artifact_writer,
                        ledger_before=ledger_before,
                    )
                return self._finish_locked(
                    journal, child_run_id=child_run_id, written_ids=(), before={},
                    operation="inferred", skipped=0,
                    artifact_writer=artifact_writer, ledger_before=ledger_before,
                )
            except BaseException as exc:
                journal.fail(exc)
                raise


__all__ = [
    "CurationWriteCoordinator", "PhaseJournal", "PublicationOutcome",
    "assert_safe_public_artifact", "atomic_artifact_writer", "public_artifact_paths",
]
