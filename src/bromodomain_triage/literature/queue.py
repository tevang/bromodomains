"""Append-only canonical JSONL queue with durable writes and monotonic folding."""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
from collections.abc import Iterable, Mapping
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path

from bromodomain_triage.orchestration.errors import ContractError

from .models import LiteratureDocument, canonical_json, fingerprint, normalize_doi, _iso, _nonempty

EVENT_TYPES = frozenset({
    "PaperAdmission", "CandidatePresented", "CandidateCorrected", "ReviewDecision",
    "VerificationRecorded", "CitationChecked", "PublicationRecorded",
})


@dataclass(frozen=True)
class QueueEvent(LiteratureDocument):
    event_type: str
    run_id: str
    recorded_at: str
    logical_payload: dict[str, object]
    publication_id: str = ""
    candidate_key: str = ""
    decision_id: str = ""
    event_id: str = ""

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.event_type not in EVENT_TYPES:
            raise ContractError(f"unknown literature queue event type {self.event_type!r}")
        _nonempty(self.run_id, "queue event run_id")
        _iso(self.recorded_at, "queue event recorded_at")
        if self.publication_id:
            object.__setattr__(self, "publication_id", normalize_doi(self.publication_id))
        for name in ("candidate_key", "decision_id"):
            value = getattr(self, name)
            if value and (len(value) != 64 or any(char not in "0123456789abcdef" for char in value)):
                raise ContractError(f"queue {name} must be SHA-256 when supplied")
        expected = self.logical_id()
        if self.event_id and self.event_id != expected:
            raise ContractError("queue event logical identity drift")
        object.__setattr__(self, "event_id", expected)

    def logical_id(self) -> str:
        return fingerprint({
            "schema_version": self.schema_version,
            "event_type": self.event_type,
            "run_id": self.run_id,
            "publication_id": self.publication_id,
            "candidate_key": self.candidate_key,
            "decision_id": self.decision_id,
            "logical_payload": self.logical_payload,
        })

    @classmethod
    def create(
        cls,
        event_type: str,
        *,
        run_id: str,
        recorded_at: str,
        logical_payload: Mapping[str, object],
        publication_id: str = "",
        candidate_key: str = "",
        decision_id: str = "",
    ) -> "QueueEvent":
        return cls(
            event_type=event_type,
            run_id=run_id,
            recorded_at=recorded_at,
            logical_payload=json.loads(canonical_json(logical_payload)),
            publication_id=publication_id,
            candidate_key=candidate_key,
            decision_id=decision_id,
        )

    def replay_equivalent(self, other: "QueueEvent") -> bool:
        return (
            self.event_id == other.event_id
            and self.to_dict() | {"recorded_at": "", "event_id": ""}
            == other.to_dict() | {"recorded_at": "", "event_id": ""}
        )


@dataclass
class QueueState:
    admissions: dict[str, QueueEvent] = field(default_factory=dict)
    candidates: dict[str, QueueEvent] = field(default_factory=dict)
    verifications: dict[str, QueueEvent] = field(default_factory=dict)
    citations: dict[str, QueueEvent] = field(default_factory=dict)
    decisions: dict[str, QueueEvent] = field(default_factory=dict)
    publications: dict[str, QueueEvent] = field(default_factory=dict)
    corrected_candidates: dict[str, str] = field(default_factory=dict)

    def admitted_paper(self, presentation: QueueEvent) -> QueueEvent:
        """Return the exact pre-extraction admission authorizing a presentation."""
        from .admission import iso_week

        key = f"{iso_week(presentation.recorded_at)}:{presentation.publication_id}"
        admission = self.admissions.get(key)
        if admission is None or admission.logical_payload.get("status") != "admitted":
            raise ContractError("candidate presentation requires an admitted paper in its ISO week")
        return admission

    def apply(self, event: QueueEvent) -> None:
        payload = event.logical_payload
        if event.event_type == "PaperAdmission":
            key = str(payload["iso_week"]) + ":" + event.publication_id
            self._unique(self.admissions, key, event, "paper admission")
            status = payload.get("status")
            if status not in {"admitted", "review_budget_exceeded"}:
                raise ContractError("paper admission has malformed status")
        elif event.event_type == "CandidatePresented":
            if event.candidate_key in self.corrected_candidates:
                raise ContractError("a corrected candidate cannot be resurrected")
            self.admitted_paper(event)
            self._unique(self.candidates, event.candidate_key, event, "candidate presentation")
        elif event.event_type == "CandidateCorrected":
            predecessor = str(payload["predecessor_key"])
            if predecessor not in self.candidates or predecessor in self.corrected_candidates:
                raise ContractError("candidate correction must reference one current predecessor")
            if predecessor in self.publications:
                raise ContractError("published history cannot be corrected through queue state")
            if event.candidate_key == predecessor:
                raise ContractError("corrected candidate must have a new content key")
            self.corrected_candidates[predecessor] = event.candidate_key
        elif event.event_type == "VerificationRecorded":
            if event.candidate_key not in self.candidates:
                raise ContractError("verification requires a presented candidate")
            self._unique(self.verifications, event.candidate_key, event, "verification record")
        elif event.event_type == "CitationChecked":
            key = event.candidate_key or event.publication_id
            self._unique(self.citations, key, event, "citation record")
        elif event.event_type == "ReviewDecision":
            if event.candidate_key not in self.candidates:
                raise ContractError("review decision requires a presented candidate")
            self.admitted_paper(self.candidates[event.candidate_key])
            if event.logical_payload.get("review_kind") == "library_implied_inactive":
                from .library import ImpliedInactiveReview

                decision = ImpliedInactiveReview.from_logical_payload(
                    event.logical_payload, decided_at=event.recorded_at,
                )
            else:
                from .review import ReviewDecision

                decision = ReviewDecision.from_logical_payload(
                    event.logical_payload, decided_at=event.recorded_at,
                )
            if decision.decision_id != event.decision_id or decision.candidate_key != event.candidate_key:
                raise ContractError("review decision identity or candidate binding drift")
            self._unique(self.decisions, event.candidate_key, event, "review decision")
            if event.candidate_key in self.corrected_candidates:
                raise ContractError("a superseded candidate cannot receive new approval")
        elif event.event_type == "PublicationRecorded":
            self._unique(self.publications, event.candidate_key, event, "publication")
            decision_event = self.decisions.get(event.candidate_key)
            if decision_event is None:
                raise ContractError("publication event requires a prior review decision")
            self.admitted_paper(self.candidates[event.candidate_key])
            if decision_event.logical_payload.get("decision", {}).get("status") != "approved":
                raise ContractError("publication event requires an approved review decision")
            if event.candidate_key in self.corrected_candidates:
                raise ContractError("a superseded candidate cannot be published")

    @staticmethod
    def _unique(target: dict[str, QueueEvent], key: str, event: QueueEvent, description: str) -> None:
        if not key:
            raise ContractError(f"{description} lacks deterministic identity")
        previous = target.get(key)
        if previous is not None and previous.event_id != event.event_id:
            raise ContractError(f"conflicting {description} events fail closed")
        target[key] = previous or event


def _chain(previous: str, event: QueueEvent) -> str:
    return hashlib.sha256((previous + canonical_json(event.to_dict())).encode("utf-8")).hexdigest()


class ReviewQueue:
    """One shared system-wide queue file, safely reopened after interruption."""

    ZERO_CHAIN = "0" * 64

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self.lock_path = self.path.with_suffix(self.path.suffix + ".lock")
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def read_envelopes(self) -> list[dict[str, object]]:
        if not self.path.exists():
            return []
        raw = self.path.read_bytes()
        if raw and not raw.endswith(b"\n"):
            raise ContractError("queue history is truncated (final JSONL record is incomplete)")
        envelopes = []
        previous_chain = self.ZERO_CHAIN
        event_ids: set[str] = set()
        try:
            lines = raw.splitlines()
            for raw_line in lines:
                envelope = json.loads(raw_line)
                if not isinstance(envelope, Mapping) or set(envelope) != {"event", "previous_chain", "chain_digest"}:
                    raise ContractError("queue envelope is malformed")
                event = QueueEvent.from_dict(envelope["event"])
                if envelope["previous_chain"] != previous_chain:
                    raise ContractError("queue hash-chain predecessor mismatch")
                expected = _chain(previous_chain, event)
                if envelope["chain_digest"] != expected:
                    raise ContractError("queue event/chain digest tampering detected")
                if event.event_id in event_ids:
                    raise ContractError("queue contains duplicate logical event identities")
                event_ids.add(event.event_id)
                previous_chain = expected
                envelopes.append(dict(envelope))
            events = [QueueEvent.from_dict(envelope["event"]) for envelope in envelopes]
            fold_events(events)
        except (json.JSONDecodeError, UnicodeDecodeError, KeyError, TypeError) as exc:
            raise ContractError("queue history is malformed") from exc
        return envelopes

    def events(self) -> list[QueueEvent]:
        return [QueueEvent.from_dict(envelope["event"]) for envelope in self.read_envelopes()]

    def state(self) -> QueueState:
        return fold_events(self.events())

    @contextmanager
    def locked(self):
        """Hold the interprocess lock across a read/validate/append transaction."""
        with self.lock_path.open("a+b") as lock:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(lock.fileno(), fcntl.LOCK_UN)

    def append(self, event: QueueEvent) -> bool:
        """Serialize validation+append; return false for idempotent replay."""
        with self.locked():
            return self._append_locked(event)

    def _append_locked(self, event: QueueEvent) -> bool:
        """Append while the caller holds :meth:`locked` (used by admission)."""
        envelopes = self.read_envelopes()
        for envelope in envelopes:
            existing = QueueEvent.from_dict(envelope["event"])
            if existing.event_id == event.event_id:
                if not existing.replay_equivalent(event):
                    raise ContractError("same queue event ID carries conflicting content")
                return False
        fold_events([*(QueueEvent.from_dict(item["event"]) for item in envelopes), event])
        previous = self.ZERO_CHAIN if not envelopes else str(envelopes[-1]["chain_digest"])
        envelope = {"event": event.to_dict(), "previous_chain": previous, "chain_digest": _chain(previous, event)}
        line = (canonical_json(envelope) + "\n").encode("utf-8")
        flags = os.O_WRONLY | os.O_CREAT | os.O_APPEND
        descriptor = os.open(self.path, flags, 0o600)
        try:
            written = os.write(descriptor, line)
            if written != len(line):
                raise OSError("partial queue append")
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
        directory = os.open(self.path.parent, os.O_RDONLY)
        try:
            os.fsync(directory)
        finally:
            os.close(directory)
        return True


def fold_events(events: Iterable[QueueEvent]) -> QueueState:
    state = QueueState()
    for event in events:
        state.apply(event)
    return state


__all__ = ["EVENT_TYPES", "QueueEvent", "QueueState", "ReviewQueue", "fold_events"]
