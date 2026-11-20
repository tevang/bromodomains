"""Durable queue hash-chain, replay and monotonic conflict contracts."""
from __future__ import annotations

import json

import pytest

from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.models import ReviewBudget
from bromodomain_triage.literature.queue import QueueEvent, ReviewQueue
from bromodomain_triage.orchestration.errors import ContractError

AT = "2026-01-05T12:00:00+00:00"
DOI = "10.1234/public.synthetic"
CANDIDATE = "a" * 64


def admission(at=AT, doi=DOI, run="run-1", status="admitted"):
    return QueueEvent.create(
        "PaperAdmission", run_id=run, recorded_at=at,
        logical_payload={"iso_week": "2026-W02", "status": status, "budget": "review-budget.v1"},
        publication_id=doi,
    )


def presented(fingerprint_value="one", at=AT, key=CANDIDATE):
    return QueueEvent.create(
        "CandidatePresented", run_id="run-1", recorded_at=at,
        logical_payload={"candidate_fingerprint": fingerprint_value},
        publication_id=DOI, candidate_key=key,
    )


def test_atomic_append_duplicate_replay_restart_and_deterministic_ids(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    first = admission()
    second = admission(at="2026-01-05T14:00:00+00:00")
    assert first.event_id == second.event_id
    assert queue.append(first) is True
    assert queue.append(second) is False
    assert queue.append(presented()) is True
    reopened = ReviewQueue(tmp_path / "queue.jsonl")
    assert len(reopened.events()) == 2
    assert len(reopened.state().admissions) == 1
    assert reopened.events()[0].event_id == first.event_id
    assert queue.append(presented()) is False


def test_malformed_and_truncated_history_fail_closed(tmp_path):
    path = tmp_path / "queue.jsonl"
    queue = ReviewQueue(path)
    queue.append(admission())
    path.write_bytes(path.read_bytes() + b'{"event":')
    with pytest.raises(ContractError, match="truncated"):
        queue.events()
    path.write_bytes(b"not-json\n")
    with pytest.raises(ContractError, match="malformed|truncated"):
        queue.state()


def test_modified_history_digest_and_duplicate_event_ids_fail(tmp_path):
    path = tmp_path / "queue.jsonl"
    queue = ReviewQueue(path)
    queue.append(admission())
    envelope = json.loads(path.read_text(encoding="utf-8"))
    envelope["event"]["logical_payload"]["status"] = "review_budget_exceeded"
    path.write_text(json.dumps(envelope) + "\n", encoding="utf-8")
    with pytest.raises(ContractError, match="logical identity drift|digest tampering|malformed"):
        queue.events()


def test_conflicting_candidate_events_cannot_silently_alter_state(tmp_path):
    path = tmp_path / "queue.jsonl"
    queue = ReviewQueue(path)
    PaperAdmissionBudget(queue).admit([DOI], at=AT, run_id="admission-run")
    queue.append(presented("original"))
    before = path.read_bytes()
    with pytest.raises(ContractError, match="conflicting candidate presentation"):
        queue.append(presented("changed"))
    assert path.read_bytes() == before
    with pytest.raises(ContractError, match="conflicting"):
        queue.append(presented("changed")).state()


@pytest.mark.parametrize("deferred", [False, True], ids=["never_admitted", "review_budget_exceeded"])
def test_presentation_refuses_unadmitted_and_deferred_papers(tmp_path, deferred):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    if deferred:
        PaperAdmissionBudget(
            queue,
            ReviewBudget(version="review-budget.disabled.v1", papers_per_iso_week=0, explicit_override=True),
        ).admit([DOI], at=AT, run_id="deferred-admission")
    with pytest.raises(ContractError, match="admitted paper in its ISO week"):
        queue.append(presented())
    assert queue.state().candidates == {}
    assert queue.state().decisions == {}
    assert queue.state().publications == {}


def test_presentation_requires_admission_from_its_own_iso_week(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    PaperAdmissionBudget(queue).admit([DOI], at="2026-01-12T00:00:00+00:00", run_id="next-week")
    with pytest.raises(ContractError, match="admitted paper in its ISO week"):
        queue.append(presented())
    assert queue.state().candidates == {}


def test_correction_is_monotonic_and_published_history_cannot_be_resurrected(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    queue.append(admission())
    queue.append(presented())
    corrected_key = "b" * 64
    correction = QueueEvent.create(
        "CandidateCorrected", run_id="run-1", recorded_at=AT,
        logical_payload={"predecessor_key": CANDIDATE, "reason": "engine output corrected"},
        candidate_key=corrected_key, publication_id=DOI,
    )
    queue.append(correction)
    assert queue.state().corrected_candidates[CANDIDATE] == corrected_key
    with pytest.raises(ContractError, match="resurrected"):
        queue.append(presented("same old candidate"))


def test_publication_requires_prior_decision_and_unknown_candidate_review_fails(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    publication = QueueEvent.create(
        "PublicationRecorded", run_id="run-1", recorded_at=AT,
        logical_payload={"row_ids": ["row-1"]}, candidate_key=CANDIDATE,
    )
    with pytest.raises(ContractError, match="prior review decision"):
        queue.append(publication)
    from tests.test_literature_review import approved

    decision = approved().event(
        run_id="run-1", recorded_at=AT, publication_id=DOI,
    )
    with pytest.raises(ContractError, match="presented candidate"):
        queue.append(decision)
