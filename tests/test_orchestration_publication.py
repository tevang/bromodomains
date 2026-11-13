"""Serialized coordinator writes and incomplete cross-store journals."""
from __future__ import annotations

import json
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

from bromodomain_triage.ledger import Ledger
from bromodomain_triage.orchestration.errors import (
    ConfidentialDocumentError, PublicationError, ResumeError,
)
from bromodomain_triage.orchestration.models import InferenceResult
from bromodomain_triage.orchestration.publication import (
    CurationWriteCoordinator,
    PhaseJournal,
    atomic_artifact_writer,
)
from tests.structures_helpers import make_seed
from tests.test_ingest_screen import FRAGMENTS


def _row(index: int):
    from bromodomain_triage.chemistry import standardise_structure
    return {
        "compound_id": standardise_structure(FRAGMENTS[index % len(FRAGMENTS)]).inchikey,
        "target_domain_id": "P12346:100-107",
        "target_sequence": "AAAAYNAA",
        "assay_method": "NMR-CSP",
        "assay_observable": "weighted CSP",
        "outcome": "active",
        "value": 0.2,
        "units": "ppm",
        "threshold_value": 0.1,
        "threshold_comparator": ">=",
        "measured_on": "P12346:100-107",
        "evidence_type": "direct_measurement",
        "confidence_reason": "synthetic public orchestration test",
        "provenance_kind": "internal_plate_well",
        "provenance_ref": f"batch-{index}/Plate 1/A1",
        "agent": "orchestration-test",
        "run_id": f"child-{index}",
    }


def test_coordinator_serializes_writes_and_records_every_local_id(tmp_path, monkeypatch):
    seed = make_seed()
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=seed
    )
    original = Ledger.append
    active = 0
    maximum = 0
    guard = threading.Lock()

    def observing_append(self, rows):
        nonlocal active, maximum
        with guard:
            active += 1
            maximum = max(maximum, active)
        try:
            return original(self, rows)
        finally:
            with guard:
                active -= 1

    monkeypatch.setattr(Ledger, "append", observing_append)

    def publish(index):
        return coordinator.publish_rows(
            [_row(index)], child_run_id=f"child-{index}",
            journal=PhaseJournal(tmp_path / f"journal-{index}.json", phase_id=f"phase-{index}"),
        )

    with ThreadPoolExecutor(max_workers=4) as pool:
        outcomes = list(pool.map(publish, range(4)))
    assert maximum == 1
    assert sum(outcome.appended for outcome in outcomes) == 4
    assert all(outcome.phase_committed for outcome in outcomes)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        history = ledger.query(include_superseded=True)
    recorded = {write.row_id for outcome in outcomes for write in outcome.writes}
    assert recorded == {row["id"] for row in history}


def test_artifact_failure_after_append_is_incomplete_not_rolled_back(tmp_path):
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=make_seed()
    )
    journal = PhaseJournal(tmp_path / "journal.json", phase_id="acquisition")

    def fail_artifacts():
        return {"required-derived-artifact": tmp_path / "missing.json"}

    with pytest.raises(PublicationError):
        coordinator.publish_rows(
            [_row(1)], child_run_id="child-artifact-failure", journal=journal,
            artifact_writer=fail_artifacts,
        )
    assert journal.state == "artifacts_pending"
    assert journal.committed is False
    assert journal.document["appended"] == 1
    with pytest.raises(Exception, match="forbidden"):
        journal.require_committed()
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        (preserved,) = ledger.query(include_superseded=True)
    assert preserved["provenance_ref"] == "batch-1/Plate 1/A1"


def _crash_before_ledger_commit(monkeypatch, journal):
    original = PhaseJournal.advance

    def stop(self, state, **details):
        if self is journal and state == "ledger_committed":
            raise RuntimeError("crash after ledger commit before journal advancement")
        return original(self, state, **details)

    monkeypatch.setattr(PhaseJournal, "advance", stop)
    return original


def test_prepared_recovery_authenticates_multiple_new_rows_without_reappending(
    tmp_path, monkeypatch,
):
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=make_seed(),
    )
    journal = PhaseJournal(tmp_path / "journal.json", phase_id="multi-row-append")
    original_advance = _crash_before_ledger_commit(monkeypatch, journal)
    with pytest.raises(RuntimeError, match="after ledger commit"):
        coordinator.publish_rows(
            [_row(1), _row(2)], child_run_id="coordinator-child",
            journal=journal, operation="append",
        )
    assert journal.state == "prepared"
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        before_resume = ledger.query(include_superseded=True)
    assert len(before_resume) == 2

    monkeypatch.setattr(PhaseJournal, "advance", original_advance)

    def no_second_append(self, rows):
        pytest.fail("journal-authenticated recovery invoked Ledger.append again")

    monkeypatch.setattr(Ledger, "append", no_second_append)
    artifact = tmp_path / "artifact.json"
    artifact.write_text('{"verified":true}\n')
    artifact_calls = []

    def artifacts():
        artifact_calls.append(True)
        return {"artifact.json": artifact}

    recovered = coordinator.resume(journal, artifact_writer=artifacts)
    assert recovered.appended == 2
    assert len(recovered.writes) == 2
    assert {write.child_run_id for write in recovered.writes} == {"coordinator-child"}
    assert {write.operation for write in recovered.writes} == {"append"}
    assert journal.document["recovered_from_prepared"] is True
    assert journal.committed is True
    assert len(artifact_calls) == 1
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == before_resume


def test_prepared_changed_suffix_without_writer_completion_is_refused(tmp_path, monkeypatch):
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=make_seed(),
    )
    journal = PhaseJournal(tmp_path / "journal.json", phase_id="unauthenticated-writer-suffix")
    original_advance = _crash_before_ledger_commit(monkeypatch, journal)
    with pytest.raises(RuntimeError, match="after ledger commit"):
        coordinator.publish_rows(
            [_row(1), _row(2)], child_run_id="coordinator-child",
            journal=journal, operation="append",
        )
    document = json.loads(journal.path.read_text())
    assert document["writer_completed"] is True
    document.pop("writer_completed")
    journal.path.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")
    journal = PhaseJournal(journal.path, phase_id=journal.phase_id)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        before_resume = ledger.query(include_superseded=True)
    monkeypatch.setattr(PhaseJournal, "advance", original_advance)

    with pytest.raises(ResumeError, match="completed-writer authentication"):
        coordinator.resume(journal)
    assert journal.state == "prepared"
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == before_resume


def test_prepared_recovery_rejects_unrelated_ledger_drift(tmp_path, monkeypatch):
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=make_seed(),
    )
    journal = PhaseJournal(tmp_path / "journal.json", phase_id="append-with-drift")
    original_advance = _crash_before_ledger_commit(monkeypatch, journal)
    with pytest.raises(RuntimeError, match="after ledger commit"):
        coordinator.publish_rows(
            [_row(1), _row(2)], child_run_id="coordinator-child",
            journal=journal, operation="append",
        )
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        ledger.append([_row(9)])
    monkeypatch.setattr(PhaseJournal, "advance", original_advance)
    with pytest.raises(ResumeError, match="unexplained drift"):
        coordinator.resume(journal)
    assert journal.state == "prepared"


def test_zero_row_publication_is_explicitly_not_an_append(tmp_path):
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=make_seed()
    )
    journal = PhaseJournal(tmp_path / "journal.json", phase_id="acquisition")
    artifact = tmp_path / "empty.json"
    artifact.write_text("{}\n", encoding="utf-8")
    outcome = coordinator.publish_rows(
        [], child_run_id="child-empty", journal=journal,
        artifact_writer=lambda: {"coverage": artifact},
    )
    assert outcome.zero_rows is True
    assert outcome.appended == outcome.skipped == outcome.superseded == 0
    assert outcome.writes == ()
    assert outcome.artifact_hashes["coverage"]
    assert journal.committed is True


def test_public_artifact_guard_recursively_refuses_secrets_but_allows_validated_homology_scores(tmp_path):
    source = tmp_path / "transfer_records.jsonl"
    source.write_bytes(Path("data/homology/transfer_records.jsonl").read_bytes())
    result = InferenceResult(
        snapshot_id="a" * 64, tool="homology-inference", status="completed",
        artifacts={"public": [str(source)], "private": []},
    )
    published = atomic_artifact_writer(result, tmp_path / "published")()
    assert published["transfer_records.jsonl"].read_bytes() == source.read_bytes()

    nested = tmp_path / "nested.json"
    nested.write_text(json.dumps({"outer": [{"query_payload": "raw confidential request"}]}))
    with pytest.raises(ConfidentialDocumentError):
        atomic_artifact_writer(result.__class__(
            snapshot_id="a" * 64, tool="promiscuity-inference", status="completed",
            artifacts={"public": [str(nested), str(source)], "private": []},
        ), tmp_path / "refused")()
    assert not (tmp_path / "refused").exists()

    raw_structure = tmp_path / "structure.json"
    raw_structure.write_text(json.dumps({"structure": "unpublished connectivity"}))
    with pytest.raises(PublicationError, match="unvalidated structure"):
        atomic_artifact_writer(result.__class__(
            snapshot_id="a" * 64, tool="chemotype-inference", status="completed",
            artifacts={"public": [str(raw_structure)], "private": []},
        ), tmp_path / "also-refused")()
