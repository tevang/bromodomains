"""System-wide deterministic pre-extraction paper admission budget."""
from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from datetime import datetime
from typing import TypeVar

from bromodomain_triage.orchestration.errors import ContractError

from .models import ReviewBudget, normalize_doi
from .queue import QueueEvent, ReviewQueue

T = TypeVar("T")


def iso_week(at: str) -> str:
    try:
        parsed = datetime.fromisoformat(at.replace("Z", "+00:00"))
    except ValueError as exc:
        raise ContractError("paper admission timestamp must be ISO-8601") from exc
    if parsed.tzinfo is None or parsed.utcoffset() is None:
        raise ContractError("paper admission timestamp must include a timezone")
    week = parsed.isocalendar()
    return f"{week.year:04d}-W{week.week:02d}"


@dataclass(frozen=True)
class PaperAdmissionResult:
    publication_id: str
    iso_week: str
    status: str
    event: QueueEvent
    newly_admitted: bool


class PaperAdmissionBudget:
    """Serialize admission across every literature worker using one queue file."""

    def __init__(self, queue: ReviewQueue, budget: ReviewBudget | None = None) -> None:
        self.queue = queue
        self.budget = budget or ReviewBudget()

    def admit(
        self,
        publication_ids: Iterable[str],
        *,
        at: str,
        run_id: str,
    ) -> tuple[PaperAdmissionResult, ...]:
        week = iso_week(at)
        try:
            ordered = tuple(sorted({normalize_doi(value) for value in publication_ids}))
        except TypeError as exc:
            raise ContractError("paper admission identities must be DOI strings") from exc
        results: list[PaperAdmissionResult] = []
        # Counting and every append share one lock, so workers cannot each admit
        # a fifth/sixth paper concurrently. Engine calls happen only after release.
        with self.queue.locked():
            state = self.queue.state()
            for publication_id in ordered:
                key = f"{week}:{publication_id}"
                existing = state.admissions.get(key)
                if existing is not None:
                    results.append(PaperAdmissionResult(
                        publication_id, week, str(existing.logical_payload["status"]), existing, False,
                    ))
                    continue
                used = {
                    admitted.publication_id
                    for admission_key, admitted in state.admissions.items()
                    if admission_key.startswith(week + ":")
                    and admitted.logical_payload.get("status") == "admitted"
                }
                status = "admitted" if len(used) < self.budget.papers_per_iso_week else "review_budget_exceeded"
                event = QueueEvent.create(
                    "PaperAdmission",
                    run_id=run_id,
                    recorded_at=at,
                    publication_id=publication_id,
                    logical_payload={
                        "iso_week": week,
                        "status": status,
                        "budget": self.budget.version,
                        "papers_per_iso_week": self.budget.papers_per_iso_week,
                    },
                )
                self.queue._append_locked(event)
                state.apply(event)
                results.append(PaperAdmissionResult(publication_id, week, status, event, status == "admitted"))
        return tuple(results)

    def admit_and_extract(
        self,
        extractors: Mapping[str, Callable[[], T]],
        *,
        at: str,
        run_id: str,
    ) -> tuple[tuple[PaperAdmissionResult, T | None], ...]:
        """Durably admit first; invoke only newly admitted papers, never deferrals.

        Replays do not invoke an engine again. An engine exception is not converted
        to zero evidence: admission remains durable and the exception propagates to
        the acquisition layer, which records its typed unavailable/failed outcome.
        """
        callbacks: dict[str, Callable[[], T]] = {}
        for publication_id, callback in extractors.items():
            normalized = normalize_doi(publication_id)
            if normalized in callbacks:
                raise ContractError("duplicate normalized paper identity in extraction batch")
            callbacks[normalized] = callback
        admissions = self.admit(callbacks, at=at, run_id=run_id)
        output: list[tuple[PaperAdmissionResult, T | None]] = []
        for admission in admissions:
            extracted = callbacks[admission.publication_id]() if admission.newly_admitted else None
            output.append((admission, extracted))
        return tuple(output)


__all__ = ["PaperAdmissionBudget", "PaperAdmissionResult", "iso_week"]
