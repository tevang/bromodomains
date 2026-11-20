"""End-to-end offline public-fixture literature workflows; no scientific claims."""
from __future__ import annotations

from dataclasses import replace

import pytest

from bromodomain_triage.ledger.store import Ledger
from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.journal import LiteraturePublicationJournal
from bromodomain_triage.literature.models import SourceLocation
from bromodomain_triage.literature.publication import LiteratureWriteCoordinator, scientific_row_content
from bromodomain_triage.literature.queue import QueueEvent, ReviewQueue
from bromodomain_triage.literature.review import CuratorChecklist, ReviewDecision, ReviewEvidence
from bromodomain_triage.literature.structures import verify_independent_ocsr
from bromodomain_triage.orchestration.errors import PublicationError
from tests.test_literature_models import sha
from tests.test_literature_ocsr_verification import reading
from tests.test_literature_publication import AT, enqueue, make_item
from tests.test_literature_targets import domain, seed


def rows_and_decisions(ledger_path, queue):
    with Ledger(ledger_path) as ledger:
        rows = [scientific_row_content(row) for row in ledger.query(include_superseded=True)]
    decisions = {
        key: event.to_dict() for key, event in queue.state().decisions.items()
    }
    return rows, decisions


def coordinator_for(tmp_path, item):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    enqueue(queue, item)
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=seed(domain()),
    )
    return coordinator, queue


def test_approved_rejected_and_changed_output_workflows_have_stable_rereview_and_replay(tmp_path):
    approved = make_item()
    coordinator, queue = coordinator_for(tmp_path, approved)
    journal = tmp_path / "approved-journal.json"
    kwargs = dict(run_id="approved-fixture-run", started_at=AT, journal_path=journal)
    result = coordinator.publish((approved,), queue, **kwargs)
    rows, decisions = rows_and_decisions(tmp_path / "ledger.sqlite", queue)
    replay = coordinator.resume((approved,), queue, **kwargs)
    assert replay.row_ids == result.row_ids and replay.logical_manifest() == result.logical_manifest()
    assert rows_and_decisions(tmp_path / "ledger.sqlite", queue) == (rows, decisions)

    rejected = make_item(
        candidate_changes={"ligand": "rejected fixture ligand", "raw_output_sha256": sha("rejected output")},
        decision_status="rejected",
    )
    enqueue(queue, rejected)
    with pytest.raises(PublicationError, match="human approval"):
        coordinator.publish(
            (rejected,), queue, run_id="rejected-fixture-run", started_at=AT,
            journal_path=tmp_path / "rejected-journal.json",
        )
    assert rows_and_decisions(tmp_path / "ledger.sqlite", queue)[0] == rows

    changed = make_item(candidate_changes={"value": 2.4, "raw_output_sha256": sha("changed engine output")})
    queue.append(QueueEvent.create(
        "CandidatePresented", run_id="changed-acquisition", recorded_at=AT,
        publication_id=changed.source.doi, candidate_key=changed.candidate.content_key,
        logical_payload={"candidate_fingerprint": changed.candidate.fingerprint},
    ))
    stale_approval = replace(changed, decision=approved.decision)
    with pytest.raises(PublicationError, match="durable human decision"):
        coordinator.publish(
            (stale_approval,), queue, run_id="stale-approval-run", started_at=AT,
            journal_path=tmp_path / "stale-journal.json",
        )
    assert changed.candidate.content_key not in queue.state().decisions
    assert rows_and_decisions(tmp_path / "ledger.sqlite", queue)[0] == rows

    # Only a new, exact hash-bound review authorizes the changed extraction.
    assert changed.decision.record(queue, run_id="changed-rereview", publication_id=changed.source.doi)
    changed_kwargs = dict(
        run_id="changed-approved-run", started_at=AT,
        journal_path=tmp_path / "changed-journal.json",
    )
    changed_result = coordinator.publish((changed,), queue, **changed_kwargs)
    changed_rows, changed_decisions = rows_and_decisions(tmp_path / "ledger.sqlite", queue)
    assert len(changed_rows) == 2 and changed.candidate.content_key in changed_decisions
    changed_replay = coordinator.resume((changed,), queue, **changed_kwargs)
    assert changed_replay.logical_manifest() == changed_result.logical_manifest()
    assert changed_replay.row_ids == changed_result.row_ids
    assert rows_and_decisions(tmp_path / "ledger.sqlite", queue) == (changed_rows, changed_decisions)


def _disagreement_item():
    item = make_item(candidate_changes={
        "location": SourceLocation(page=4, figure="Figure 1", region="panel B"),
        "depiction_sha256": sha("public fixture depiction"),
    })
    primary = reading(item.candidate, "MARCUS DECIMER", "a" * 40, "CCO")
    secondary = reading(item.candidate, "MARCUS MolScribe", "b" * 40, "CCN")
    disagreement = verify_independent_ocsr(
        item.candidate, item.standardized, primary, secondary,
        database_verification=item.verification,
    )
    assert disagreement.status == "ocsr_disagreement"
    evidence = ReviewEvidence.from_records(
        item.candidate, item.source, item.standardized, item.target_resolution,
        item.bindings, disagreement, item.citation, item.retraction,
    )
    decision = ReviewDecision(
        candidate_key=item.candidate.content_key, status="approved",
        curator_id="local-curator", decided_at=AT,
        rationale="Reviewed disagreement; coordinator must still refuse publication",
        evidence=evidence, checklist=CuratorChecklist(True, True, True, True, True, True),
    )
    return replace(item, verification=disagreement, decision=decision)


def test_ocsr_disagreement_and_retraction_outage_never_become_empty_or_published(tmp_path):
    disagreement = _disagreement_item()
    ocsr_root = tmp_path / "ocsr"
    coordinator, queue = coordinator_for(ocsr_root, disagreement)
    for attempt in range(2):
        with pytest.raises(PublicationError, match="structure verification"):
            coordinator.publish(
                (disagreement,), queue, run_id="ocsr-disagreement-run", started_at=AT,
                journal_path=ocsr_root / "journal.json",
            )
        assert rows_and_decisions(ocsr_root / "ledger.sqlite", queue)[0] == []
        assert queue.state().publications == {}

    outage = make_item(retraction_status="check_unavailable")
    outage_root = tmp_path / "retraction-outage"
    coordinator, queue = coordinator_for(outage_root, outage)
    for attempt in range(2):
        with pytest.raises(PublicationError, match="retraction"):
            coordinator.publish(
                (outage,), queue, run_id="retraction-outage-run", started_at=AT,
                journal_path=outage_root / "journal.json",
            )
        assert rows_and_decisions(outage_root / "ledger.sqlite", queue)[0] == []
        assert queue.state().publications == {}


def test_sixth_public_fixture_is_deferred_without_engine_invocation(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    identifiers = [f"10.1234/public-{number}" for number in range(6, 0, -1)]
    calls = []
    engines = {
        doi: (lambda doi=doi: calls.append(doi) or {"synthetic_fixture_output": doi})
        for doi in identifiers
    }
    admissions = PaperAdmissionBudget(queue).admit_and_extract(engines, at=AT, run_id="six-fixtures")
    assert [item[0].status for item in admissions] == ["admitted"] * 5 + ["review_budget_exceeded"]
    assert admissions[-1][1] is None and len(calls) == 5
    events = [event.to_dict() for event in queue.events()]
    replay = PaperAdmissionBudget(queue).admit_and_extract(engines, at=AT, run_id="six-fixtures-replay")
    assert all(item[1] is None for item in replay)
    assert calls == sorted(identifiers)[:5]
    assert [event.to_dict() for event in queue.events()] == events
    assert queue.state().candidates == {} and queue.state().decisions == {}


def test_interrupted_publication_reconciles_then_replays_identically(tmp_path, monkeypatch):
    item = make_item()
    coordinator, queue = coordinator_for(tmp_path, item)
    journal_path = tmp_path / "interrupted-journal.json"
    kwargs = dict(run_id="interrupted-fixture-run", started_at=AT, journal_path=journal_path)
    original_advance = LiteraturePublicationJournal.advance

    def crash_after_commit(self, state, **details):
        if self.path == journal_path and state == "ledger_committed":
            raise RuntimeError("injected post-commit fixture interruption")
        return original_advance(self, state, **details)

    monkeypatch.setattr(LiteraturePublicationJournal, "advance", crash_after_commit)
    with pytest.raises(RuntimeError, match="post-commit"):
        coordinator.publish((item,), queue, **kwargs)
    committed_rows, decisions = rows_and_decisions(tmp_path / "ledger.sqlite", queue)
    assert len(committed_rows) == 1 and queue.state().publications == {}

    monkeypatch.setattr(LiteraturePublicationJournal, "advance", original_advance)
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("recovery appended duplicate evidence"))
    resumed = coordinator.resume((item,), queue, **kwargs)
    recovered_rows, recovered_decisions = rows_and_decisions(tmp_path / "ledger.sqlite", queue)
    assert recovered_rows == committed_rows and recovered_decisions == decisions
    replay = coordinator.resume((item,), queue, **kwargs)
    assert replay.row_ids == resumed.row_ids and replay.logical_manifest() == resumed.logical_manifest()
    assert rows_and_decisions(tmp_path / "ledger.sqlite", queue) == (committed_rows, decisions)
