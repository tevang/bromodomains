"""Pre-extraction deterministic system-wide ISO-week paper budget."""
from __future__ import annotations

from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.models import ReviewBudget
from bromodomain_triage.literature.queue import ReviewQueue

AT = "2026-01-05T12:00:00+00:00"


def paper(number: int) -> str:
    return f"10.1234/public-{number:02d}"


def test_sixth_paper_is_deferred_before_engine_and_replay_is_idempotent(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    calls: list[str] = []
    extractors = {
        paper(number): (lambda number=number: calls.append(paper(number)) or f"raw-{number}")
        for number in range(6, 0, -1)
    }
    budget = PaperAdmissionBudget(queue)
    first = budget.admit_and_extract(extractors, at=AT, run_id="run-1")
    assert [item[0].publication_id for item in first] == [paper(number) for number in range(1, 7)]
    assert [item[0].status for item in first] == ["admitted"] * 5 + ["review_budget_exceeded"]
    assert calls == [paper(number) for number in range(1, 6)]
    assert first[-1][1] is None
    assert len(queue.events()) == 6

    replay = budget.admit_and_extract(extractors, at="2026-01-07T12:00:00+00:00", run_id="run-2")
    assert all(not item[0].newly_admitted for item in replay)
    assert all(item[1] is None for item in replay)
    assert calls == [paper(number) for number in range(1, 6)]
    assert len(queue.events()) == 6

    next_week = budget.admit_and_extract(
        {paper(6): extractors[paper(6)]}, at="2026-01-12T00:00:00+00:00", run_id="run-3",
    )
    assert next_week[0][0].status == "admitted"
    assert next_week[0][0].newly_admitted
    assert calls[-1] == paper(6)
    assert len(queue.state().admissions) == 7


def test_zero_budget_is_explicit_and_never_calls_engine(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    calls = []
    result = PaperAdmissionBudget(
        queue, ReviewBudget(version="review-budget.disabled.v1", papers_per_iso_week=0, explicit_override=True),
    ).admit_and_extract({paper(1): lambda: calls.append("called")}, at=AT, run_id="zero")
    assert result[0][0].status == "review_budget_exceeded"
    assert result[0][1] is None
    assert calls == []
    key = result[0][0].iso_week + ":" + paper(1)
    assert queue.state().admissions[key].logical_payload["papers_per_iso_week"] == 0


def test_same_paper_does_not_consume_budget_twice_across_runs(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    budget = PaperAdmissionBudget(queue)
    first = budget.admit([paper(1)], at=AT, run_id="run-a")
    second = budget.admit([paper(1).upper()], at="2026-01-06T00:00:00+00:00", run_id="run-b")
    assert first[0].event.event_id == second[0].event.event_id
    assert len(queue.events()) == 1
    rest = budget.admit([paper(number) for number in range(2, 7)], at=AT, run_id="run-c")
    assert [item.status for item in rest] == ["admitted"] * 4 + ["review_budget_exceeded"]
