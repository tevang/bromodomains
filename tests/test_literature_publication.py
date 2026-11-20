"""Coordinator gates, exact replay, write lineage and crash reconciliation."""
from __future__ import annotations

import json
import sqlite3
from dataclasses import replace

import pytest

from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.ledger.store import Ledger
from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.citations import EuropePMCRetractionAdapter
from bromodomain_triage.literature.journal import LiteraturePublicationJournal
from bromodomain_triage.literature.models import CitationRecord, RetractionCheck
from bromodomain_triage.literature.publication import DirectPublicationItem, LiteratureWriteCoordinator
from bromodomain_triage.literature.queue import QueueEvent, ReviewQueue
from bromodomain_triage.literature.review import CuratorChecklist, ReviewDecision, ReviewEvidence
from bromodomain_triage.literature.structures import ChemicalDatabaseVerifier, negative_verification, standardize_candidate
from bromodomain_triage.literature.targets import TargetAssayBinding
from bromodomain_triage.orchestration.errors import PublicationError, ResumeError
from tests.test_literature_models import candidate, sha, source
from tests.test_literature_targets import domain, seed

AT = "2026-01-05T12:00:00+00:00"


def database_response(standardized):
    return {"PropertyTable": {"Properties": [{
        "CID": 2244, "InChIKey": standardized.inchikey, "SMILES": standardized.parent_smiles,
    }]}}


def retraction_response(doc):
    return {"resultList": {"result": [{"doi": doc.doi}]}}


def make_item(
    *, candidate_changes=None, retraction_status="no_retraction_flag_found",
    decision_status="approved", target_domain_id="Q00001:1-3", target_sequence="AAA",
):
    doc = source()
    extracted = candidate(doc, **(candidate_changes or {}))
    standardized = standardize_candidate(extracted)
    verification = ChemicalDatabaseVerifier().verify_cached(
        extracted, standardized, database_response(standardized), database="pubchem", match_type="exact_inchikey",
        endpoint="offline-cache", retrieved_at=AT, request_sha256="1" * 64,
    )
    binding = TargetAssayBinding(
        candidate_key=extracted.content_key, target_domain_id=target_domain_id, target_sequence=target_sequence,
        assay_method=extracted.assay_method, assay_observable=extracted.assay_observable,
        outcome=extracted.outcome, source_relation=extracted.relation, source_outcome=extracted.source_outcome,
        value=extracted.value, units=extracted.units,
        threshold_value=extracted.threshold_value, threshold_comparator=extracted.threshold_comparator,
    )
    citation = CitationRecord.from_source(doc)
    if retraction_status == "no_retraction_flag_found":
        retraction = EuropePMCRetractionAdapter().check_cached(
            doc, retraction_response(doc), checked_at=AT, endpoint="offline-cache",
        )
    else:
        retraction = RetractionCheck(
            doi=doc.doi, source_content_sha256=doc.content_sha256, source_version=doc.version,
            endpoint="offline-cache", checked_at=AT, status=retraction_status,
            response_sha256=sha("retraction-" + retraction_status),
            detail="offline outage" if retraction_status == "check_unavailable" else "",
        )
    evidence = ReviewEvidence.from_records(
        extracted, doc, standardized, (binding,), verification, citation, retraction,
    )
    decision = ReviewDecision(
        candidate_key=extracted.content_key, status=decision_status,
        curator_id="local-curator", decided_at=AT,
        rationale="Synthetic source and every gate checked",
        evidence=evidence, checklist=CuratorChecklist(True, True, True, True, True, True),
    )
    return DirectPublicationItem(
        extracted, doc, standardized, (binding,), verification, citation, retraction, decision,
    )


def enqueue(queue, item):
    PaperAdmissionBudget(queue).admit([item.source.doi], at=AT, run_id="admission-run")
    queue.append(QueueEvent.create(
        "CandidatePresented", run_id="acquisition-run", recorded_at=AT,
        publication_id=item.source.doi, candidate_key=item.candidate.content_key,
        logical_payload={"candidate_fingerprint": item.candidate.fingerprint},
    ))
    item.decision.record(queue, run_id="review-run", publication_id=item.source.doi)
    return item


def harness(tmp_path):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    item = enqueue(queue, make_item())
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=seed(domain()),
    )
    path = tmp_path / "publication-journal.json"
    kwargs = dict(run_id="publication-run", started_at=AT, journal_path=path)
    return coordinator, queue, item, path, kwargs


def test_only_exact_approved_candidates_publish_with_complete_lineage_and_replay(tmp_path):
    coordinator, queue, item, path, kwargs = harness(tmp_path)
    result = coordinator.publish((item,), queue, **kwargs)
    assert result.journal_state == "phase_committed" and not result.replayed
    assert len(result.row_ids) == 1
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query(include_superseded=True)
    assert len(rows) == 1
    note = json.loads(rows[0]["infra_note"])
    for token in (
        "candidate_key", "decision_id", "engine_name", "engine_version", "engine_revision",
        "source_snapshot_fingerprint", "structure_verification_fingerprint", "retraction_check_fingerprint",
        "citation_fingerprint", "target_assay_binding_fingerprint",
    ):
        assert note[token]
    assert rows[0]["confidence_value"] is None
    assert "no calibrated extraction probability" in rows[0]["confidence_reason"]
    assert queue.state().publications[item.candidate.content_key].logical_payload["row_count"] == 1
    journal = LiteraturePublicationJournal(path, batch_key=result.batch_key).document
    assert journal["expected_row_count"] == 1 and len(journal["expected_row_digests"]) == 1
    assert journal["curation_writer_completed"] and journal["writer_completed"]

    replay = coordinator.resume((item,), queue, **kwargs)
    assert replay.row_ids == result.row_ids and replay.replayed
    assert replay.logical_manifest() == result.logical_manifest()
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 1
    with CompoundRegistry(tmp_path / "registry.sqlite") as registry:
        assert registry.count_compounds() == 1


def test_reused_exact_rows_with_a_fresh_journal_are_reported_as_replay(tmp_path):
    coordinator, queue, item, _, kwargs = harness(tmp_path)
    first = coordinator.publish((item,), queue, **kwargs)
    replacement_journal = tmp_path / "replacement-journal.json"
    replay = coordinator.resume(
        (item,), queue, **{**kwargs, "journal_path": replacement_journal},
    )
    assert replay.replayed
    assert replay.row_ids == first.row_ids
    assert replay.logical_manifest() == first.logical_manifest()
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 1


def test_final_direct_publication_revalidates_admission_before_writers(tmp_path, monkeypatch):
    coordinator, queue, item, path, kwargs = harness(tmp_path)
    invalid_state = queue.state()
    invalid_state.admissions = {}
    monkeypatch.setattr(queue, "state", lambda: invalid_state)
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("unadmitted ledger append"))
    monkeypatch.setattr(CompoundRegistry, "curate", lambda *args, **kwargs: pytest.fail("unadmitted registry write"))
    with pytest.raises(PublicationError, match="pre-extraction paper admission"):
        coordinator.publish((item,), queue, **kwargs)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []


def test_unreviewed_and_negative_gates_never_invoke_either_writer(tmp_path, monkeypatch):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    item = make_item()  # Valid-looking worker output, deliberately not enqueued/reviewed.
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=seed(domain()),
    )
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("unreviewed ledger append"))
    monkeypatch.setattr(CompoundRegistry, "curate", lambda *args, **kwargs: pytest.fail("unreviewed registry write"))
    with pytest.raises(PublicationError, match="durable queue"):
        coordinator.publish((item,), queue, run_id="no-write", started_at=AT, journal_path=tmp_path / "j.json")
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []
    assert CompoundRegistry(tmp_path / "registry.sqlite").count_compounds() == 0


@pytest.mark.parametrize("changes", [
    {"target_sequence": "CCC"},
    {"target_domain_id": "Q00001:4-6", "target_sequence": "CCC"},
])
def test_direct_publication_rejects_target_identity_or_sequence_outside_curated_seed(tmp_path, monkeypatch, changes):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    item = enqueue(queue, make_item(**changes))
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=seed(domain()),
    )
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("forged target ledger append"))
    monkeypatch.setattr(CompoundRegistry, "curate", lambda *args, **kwargs: pytest.fail("forged target registry write"))
    with pytest.raises(PublicationError, match="curated literature target"):
        coordinator.publish(
            (item,), queue, run_id="forged-target", started_at=AT,
            journal_path=tmp_path / "journal.json",
        )
    assert queue.state().publications == {}
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []


def test_batch_retraction_outage_is_atomic_before_curation(tmp_path, monkeypatch):
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    valid = enqueue(queue, make_item())
    unavailable = enqueue(queue, make_item(
        candidate_changes={"ligand": "second", "raw_output_sha256": sha("second output")},
        retraction_status="check_unavailable",
    ))
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=seed(domain()),
    )
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("negative gate ledger append"))
    monkeypatch.setattr(CompoundRegistry, "curate", lambda *args, **kwargs: pytest.fail("negative gate registry write"))
    with pytest.raises(PublicationError, match="retraction"):
        coordinator.publish((valid, unavailable), queue, run_id="no-write", started_at=AT, journal_path=tmp_path / "j.json")
    assert queue.state().publications == {}
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []


def test_crash_before_atomic_commit_can_resume_without_unexplained_rows(tmp_path, monkeypatch):
    coordinator, queue, item, path, kwargs = harness(tmp_path)
    original = Ledger.append
    def crash(self, rows):
        raise RuntimeError("injected pre-commit crash")
    monkeypatch.setattr(Ledger, "append", crash)
    with pytest.raises(RuntimeError, match="pre-commit"):
        coordinator.publish((item,), queue, **kwargs)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []
    monkeypatch.setattr(Ledger, "append", original)
    result = coordinator.resume((item,), queue, **kwargs)
    assert result.journal_state == "phase_committed"
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 1


def test_crash_after_commit_reconciles_exact_rows_without_second_append(tmp_path, monkeypatch):
    coordinator, queue, item, path, kwargs = harness(tmp_path)
    original = LiteraturePublicationJournal.advance
    def crash(self, state, **details):
        if self.path == path and state == "ledger_committed":
            raise RuntimeError("injected post-commit crash")
        return original(self, state, **details)
    monkeypatch.setattr(LiteraturePublicationJournal, "advance", crash)
    with pytest.raises(RuntimeError, match="post-commit"):
        coordinator.publish((item,), queue, **kwargs)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        committed = ledger.query(include_superseded=True)
    assert len(committed) == 1
    assert LiteraturePublicationJournal(path, batch_key=json.loads(path.read_text())["batch_key"]).state == "prepared"
    monkeypatch.setattr(LiteraturePublicationJournal, "advance", original)
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("resume appended a duplicate"))
    result = coordinator.resume((item,), queue, **kwargs)
    assert result.journal_state == "phase_committed"
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == committed


def test_partial_missing_or_modified_committed_rows_fail_closed(tmp_path, monkeypatch):
    coordinator, queue, item, path, kwargs = harness(tmp_path)
    original = LiteraturePublicationJournal.advance
    def crash(self, state, **details):
        if self.path == path and state == "ledger_committed":
            raise RuntimeError("post-commit")
        return original(self, state, **details)
    monkeypatch.setattr(LiteraturePublicationJournal, "advance", crash)
    with pytest.raises(RuntimeError):
        coordinator.publish((item,), queue, **kwargs)
    connection = sqlite3.connect(tmp_path / "ledger.sqlite")
    connection.execute("DELETE FROM evidence_row")
    connection.commit()
    connection.close()
    monkeypatch.setattr(LiteraturePublicationJournal, "advance", original)
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("missing evidence was silently rewritten"))
    with pytest.raises(ResumeError, match="rows are absent"):
        coordinator.resume((item,), queue, **kwargs)


def test_conflicting_current_stable_row_halts_without_another_write(tmp_path):
    coordinator, queue, item, path, kwargs = harness(tmp_path)
    result = coordinator.publish((item,), queue, **kwargs)
    connection = sqlite3.connect(tmp_path / "ledger.sqlite")
    connection.execute("UPDATE evidence_row SET value = 99.0 WHERE id = ?", (result.row_ids[0],))
    connection.commit()
    connection.close()
    with pytest.raises(PublicationError, match="conflicts with approved content"):
        coordinator.resume((item,), queue, **kwargs)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        history = ledger.query(include_superseded=True)
    assert len(history) == 1 and history[0]["value"] == 99.0


def test_changed_current_row_and_modified_journal_halt_and_superseded_replay_does_not_append(tmp_path):
    coordinator, queue, item, path, kwargs = harness(tmp_path)
    result = coordinator.publish((item,), queue, **kwargs)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        stored = ledger.query(include_superseded=True)[0]
        replacement = {key: value for key, value in stored.items() if key not in {"id", "created_at", "superseded_by"}}
        replacement.update(agent="literature-publication-coordinator", started_at=AT)
        ledger.supersede(result.row_ids[0], replacement)
        assert len(ledger.query(include_superseded=True)) == 2
    replay = coordinator.resume((item,), queue, **kwargs)
    assert replay.row_ids == result.row_ids
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 2
        current = ledger.query()
        assert len(current) == 1 and current[0]["id"] != result.row_ids[0]

    document = json.loads(path.read_text())
    document["expected_row_count"] = 99
    path.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(PublicationError, match="digest tampering"):
        coordinator.resume((item,), queue, **kwargs)
