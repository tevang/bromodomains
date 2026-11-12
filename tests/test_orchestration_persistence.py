"""Durable redacted state, checkpoints and fail-closed resume."""
from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest

from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.orchestration.errors import (
    ConfidentialDocumentError,
    ContractError,
    ResumeError,
)
from bromodomain_triage.orchestration.models import (
    Checkpoint,
    ChildOutcome,
    ConflictRecord,
    ExactExperimentalKey,
    QueryScope,
    RequeryRequest,
    TraceEvent,
    WriteRecord,
    content_key,
)
from bromodomain_triage.orchestration.persistence import (
    RunStore,
    assert_safe_document,
    atomic_write_json,
    evaluate_offline_run,
    validate_manifest_writes,
    ledger_state_fingerprint,
    sha256_file,
)
from bromodomain_triage.orchestration.publication import (
    CurationWriteCoordinator,
    PhaseJournal,
)
from bromodomain_triage.orchestration.registry import ToolRegistry
from tests.structures_helpers import make_seed
from tests.test_orchestration_contracts import spec
from tests.test_orchestration_publication import _row


def checkpoint_for(store: RunStore, ledger_path: Path, **changes) -> Checkpoint:
    with Ledger(ledger_path) as ledger:
        ledger_digest = ledger_state_fingerprint(ledger)
    values = dict(
        checkpoint_id="checkpoint-test",
        run_id=store.spec.run_id,
        parent_run_id=store.spec.parent_run_id,
        completed_phase="test-boundary",
        run_fingerprint=store.spec.fingerprint,
        registry_fingerprint=store.registry_fingerprint,
        input_fingerprints=store.spec.inputs,
        worker_outcomes=store.manifest.child_runs,
        requery_used=store.manifest.requery_used,
        inference_reruns_used=store.manifest.inference_reruns_used,
        issued_request_keys=tuple(sorted(
            request.deduplication_key for request in store.manifest.requests
        )),
        writes=store.manifest.writes,
        artifact_hashes=store.manifest.artifacts,
        conflict_decisions=store.manifest.conflict_decisions,
        trace_position=len(store.traces()),
        ledger_fingerprint=ledger_digest,
        state="phase_committed",
    )
    values.update(changes)
    return Checkpoint(**values)


def trace_for(store: RunStore, child: ChildOutcome, status: str, sequence: int) -> TraceEvent:
    started = status == "started"
    return TraceEvent(
        event_id="", parent_run_id=store.spec.run_id, child_run_id=child.child_run_id,
        parent_span_id="span-parent", child_span_id="span-" + child.child_run_id,
        tool=child.tool, phase=child.phase, attempt=child.attempt, status=status,
        started_at="2026-01-01T00:00:00+00:00",
        ended_at=f"2026-01-01T00:00:0{1 if started else 2}+00:00",
        input_fingerprint="0" * 64,
        output_fingerprint=child.output_fingerprint if not started else None,
        refusal_fingerprint=child.refusal_fingerprint if not started else None,
        sequence=sequence,
    )


def _persistence_request(run_spec, *, chemotype_id: str, iteration: int) -> RequeryRequest:
    return RequeryRequest(
        request_id=f"request-{chemotype_id}", chemotype_id=chemotype_id,
        chemotype_version="chemotypes-v1", motif_library_version="motifs-v1",
        support_rows=(content_key({
            "evidence_type": "structural_pose", "provenance_kind": "pdb_id",
            "provenance_ref": "PUB1/LIG/A", "compound_id": "PUBLIC-COMPOUND",
            "target_domain_id": run_spec.target_scope.targets[0].target_domain_id,
        }),),
        source="chembl", domain_group="A", target_scope=run_spec.target_scope,
        reason="completed-empty curated coverage", iteration=iteration,
    )


def _persist_request(store: RunStore, request: RequeryRequest) -> Path:
    path = store.root / "requests" / request.deduplication_key / "request.json"
    atomic_write_json(path, {"state": "issued", "request": request.to_dict()}, safe=False)
    return path


def test_checkpoint_request_keys_are_order_independent_but_checkpointed_files_are_required(tmp_path):
    run_spec = spec(run_id="checkpoint-request-order", requery_cap=3)
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    first = _persistence_request(run_spec, chemotype_id="first", iteration=1)
    second = next(
        candidate for index in range(100)
        if (candidate := _persistence_request(
            run_spec, chemotype_id=f"later-{index}", iteration=2,
        )).deduplication_key < first.deduplication_key
    )
    first_path = _persist_request(store, first)
    store.update_manifest(requests=(first,), requery_used=1)
    ledger_path = tmp_path / "ledger.sqlite"
    init_db(ledger_path)
    checkpoint = checkpoint_for(store, ledger_path)
    store.write_checkpoint(checkpoint)

    # The later request sorts before the checkpointed key. Set-subset semantics
    # accept that atomic manifest suffix without mistaking it for a rebind.
    store.update_manifest(requests=(first, second), requery_used=2)
    assert second.deduplication_key < first.deduplication_key
    assert not (store.root / "requests" / second.deduplication_key / "request.json").exists()
    store.validate_resume(checkpoint, ledger_path=ledger_path, artifact_paths={})

    first_path.unlink()
    with pytest.raises(ResumeError, match="checkpoint issued request lacks"):
        store.validate_resume(checkpoint, ledger_path=ledger_path, artifact_paths={})
    _persist_request(store, first)
    store.update_manifest(requests=(first, replace(second, iteration=3)))
    with pytest.raises(ResumeError, match="issued-request deduplication state"):
        store.validate_resume(checkpoint, ledger_path=ledger_path, artifact_paths={})


def test_public_state_is_recursive_and_redacted_while_private_resume_state_is_local(tmp_path):
    private_scope = QueryScope(
        scope_id="unpublished-query", universe_id="private-universe",
        public=False, compound_ids=("UNPUBLISHED-HIT-42",),
    )
    run_spec = spec(run_id="redacted-resume", query_scope=private_scope)
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    assert store.manifest.status == "pending"
    assert json.loads(store.manifest_path.read_text())["status"] == "pending"
    child = ChildOutcome(
        child_run_id="child-secret-error", parent_run_id=run_spec.run_id,
        tool="cached-bioactivity-acquisition", phase="acquisition", attempt=1,
        status="failed", error="raw response contained UNPUBLISHED-HIT-42 and CCO",
    )
    store.update_manifest(child_runs=(child,), status="failed")
    public = json.loads(store.manifest_path.read_text())
    private = json.loads(store.private_state_path.read_text())
    serialized = json.dumps(public)
    assert "ACDE" not in serialized
    assert "UNPUBLISHED-HIT-42" not in serialized
    assert "raw response" not in serialized
    assert public["child_runs"][0]["error_fingerprint"]
    assert "target_sequence" in private["manifest"]["spec"]["target_scope"]["targets"][0]
    assert private["manifest"]["spec"]["query_scope"]["compound_ids"] == ["UNPUBLISHED-HIT-42"]
    with pytest.raises(ResumeError):
        RunStore.reopen(
            root=tmp_path / "missing", run_id=run_spec.run_id,
            registry_fingerprint=registry.fingerprint,
        )

    for payload in (
        {"nested": [{"smiles": "CCO"}]},
        {"nested": {"full_unpublished_identifier": "UNPUBLISHED-HIT-42"}},
        {"nested": {"connectivity_skeleton": "unpublished connectivity"}},
        {"nested": {"confidential_sequence": "ACDE"}},
        {"nested": {"raw_private_database": {"row": "secret"}}},
        {"nested": {"response_payload": {"status": 200}}},
        {"nested": [{"api_key": "secret"}]},
    ):
        with pytest.raises(ConfidentialDocumentError):
            assert_safe_document(payload)
    event = TraceEvent(
        event_id="", parent_run_id=run_spec.run_id, child_run_id="child-safe",
        parent_span_id="span-parent", child_span_id="span-child",
        tool="cached-bioactivity-acquisition", phase="acquisition", attempt=1,
        status="refused", started_at="2026-01-01T00:00:00+00:00",
        ended_at="2026-01-01T00:00:01+00:00", input_fingerprint="0" * 64,
        refusal_fingerprint="1" * 64,
    )
    store.append_trace(event)
    assert store.traces()[-1].refusal_fingerprint == "1" * 64
    assert store.manifest.trace_export == "disabled"


def test_private_manifest_redacts_nested_conflicts_writes_and_attempted_operations(tmp_path):
    run_spec = spec(
        run_id="recursive-private-redaction",
        query_scope=QueryScope(
            scope_id="private-nested", universe_id="unpublished-nested",
            public=False, compound_ids=("UNPUBLISHED-HIT-42",),
        ),
    )
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    stable = content_key({
        "compound_id": "UNPUBLISHED-HIT-42", "target_sequence": "ACDE",
        "target_domain_id": "P12345:1-4", "evidence_type": "direct_measurement",
        "provenance_kind": "internal_plate_well", "provenance_ref": "nested-review-1",
    })
    exact = ExactExperimentalKey(
        compound_id="UNPUBLISHED-HIT-42", target_domain_id="P12345:1-4",
        target_sequence="ACDE", evidence_type="direct_measurement",
        assay_method="NMR-CSP", assay_observable="CSP", canonical_units="ppm",
        context_fingerprint="nested-review-context",
    )
    conflict = ConflictRecord(
        conflict_id="conflict-private-nested", exact_key=exact,
        participant_row_ids=("row-private-1", "row-private-2"),
        participant_content_keys=(stable, stable),
    )
    write = WriteRecord(
        row_id="row-private-1", stable_content_key=stable,
        agent="test-curator", child_run_id="child-private-review", operation="append",
    )
    store.update_manifest(
        conflict_records=(conflict,), writes=(write,),
        attempted_next_operation={
            "request": {"support_rows": [{"content": stable}]},
            "conflict": {"participant_content_keys": [stable]},
        },
    )
    public_text = store.manifest_path.read_text()
    assert "UNPUBLISHED-HIT-42" not in public_text
    assert "ACDE" not in public_text

    def keys(value):
        if isinstance(value, dict):
            for key, item in value.items():
                yield key
                yield from keys(item)
        elif isinstance(value, list):
            for item in value:
                yield from keys(item)

    public = json.loads(public_text)
    assert "compound_id" not in set(keys(public))
    assert "target_sequence" not in set(keys(public))
    private_text = store.private_state_path.read_text()
    assert "UNPUBLISHED-HIT-42" in private_text
    assert "ACDE" in private_text


def test_checkpoint_resume_retains_inputs_artifacts_counters_and_write_history(tmp_path, make_row):
    run_spec = spec(run_id="checkpoint-resume", inputs={"seed": "3" * 64})
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    ledger_path = tmp_path / "ledger.sqlite"
    init_db(ledger_path)
    with Ledger(ledger_path) as ledger:
        (row_id,) = ledger.append([make_row()])
        row = ledger.query({"id": row_id})[0]
    artifact = tmp_path / "artifact.json"
    artifact.write_text('{"verified":true}\n')
    write = WriteRecord(
        row_id=row_id, stable_content_key=content_key(row), agent="test-agent",
        child_run_id="child-write", operation="append",
    )
    request = RequeryRequest(
        request_id="checkpoint-request", chemotype_id="checkpoint-chemotype",
        chemotype_version="chemotypes-v1", motif_library_version="motifs-v1",
        support_rows=(content_key({
            "evidence_type": "structural_pose", "provenance_kind": "pdb_id",
            "provenance_ref": "PUB1/LIG/A", "compound_id": "PUBLIC-COMPOUND",
            "target_domain_id": run_spec.target_scope.targets[0].target_domain_id,
        }),),
        source="chembl", domain_group="A", target_scope=run_spec.target_scope,
        reason="completed-empty curated coverage", iteration=1,
    )
    atomic_write_json(
        store.root / "requests" / request.deduplication_key / "request.json",
        {"state": "issued", "request": request.to_dict()}, safe=False,
    )
    store.update_manifest(
        writes=(write,), artifacts={"derived.json": sha256_file(artifact)},
        requery_used=1, inference_reruns_used=1, requests=(request,),
    )
    store.write_checkpoint(checkpoint_for(store, ledger_path))
    with pytest.raises(ResumeError, match="tool registry is stale"):
        RunStore.reopen(
            root=tmp_path / "runs", run_id=run_spec.run_id,
            registry_fingerprint="0" * 64,
        )
    reopened = RunStore.reopen(
        root=tmp_path / "runs", run_id=run_spec.run_id,
        registry_fingerprint=registry.fingerprint,
    )
    checkpoint = reopened.read_checkpoint()
    for tampered, message in (
        (replace(checkpoint, run_fingerprint="0" * 64), "run specification is stale"),
        (replace(checkpoint, parent_run_id="wrong-parent"), "parent/run lineage"),
        (replace(checkpoint, registry_fingerprint="0" * 64), "tool registry is stale"),
    ):
        with pytest.raises(ResumeError, match=message):
            reopened.validate_resume(
                tampered, ledger_path=ledger_path,
                artifact_paths={"derived.json": artifact},
                current_input_hashes={"seed": "3" * 64},
            )
    reopened.validate_resume(
        checkpoint, ledger_path=ledger_path,
        artifact_paths={"derived.json": artifact},
        current_input_hashes={"seed": "3" * 64},
    )
    assert reopened.manifest.requery_used == 1
    assert reopened.manifest.inference_reruns_used == 1
    assert reopened.manifest.writes == (write,)

    artifact.write_text('{"verified":false}\n')
    with pytest.raises(ResumeError, match="missing or tampered"):
        reopened.validate_resume(
            reopened.read_checkpoint(), ledger_path=ledger_path,
            artifact_paths={"derived.json": artifact},
            current_input_hashes={"seed": "3" * 64},
        )
    artifact.write_text('{"verified":true}\n')
    with pytest.raises(ResumeError, match="immutable-input"):
        reopened.validate_resume(
            reopened.read_checkpoint(), ledger_path=ledger_path,
            artifact_paths={"derived.json": artifact},
            current_input_hashes={"seed": "4" * 64},
        )
    with Ledger(ledger_path) as ledger:
        from bromodomain_triage.orchestration.models import content_key as stable_key
        successor = make_row(
            provenance_ref="10.1000/correction", outcome="inactive",
            run_id="tampered-ledger",
        )
        ledger.supersede(row_id, successor)
    with pytest.raises(ResumeError, match="ledger fingerprint"):
        reopened.validate_resume(
            reopened.read_checkpoint(), ledger_path=ledger_path,
            artifact_paths={"derived.json": artifact},
            current_input_hashes={"seed": "3" * 64},
        )


def test_resume_accepts_verified_post_checkpoint_suffixes_not_changed_prefixes(tmp_path):
    run_spec = spec(run_id="monotonic-checkpoint-resume")
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    ledger_path = tmp_path / "ledger.sqlite"
    init_db(ledger_path)
    first_artifact = tmp_path / "first.json"
    later_artifact = tmp_path / "later.json"
    first_artifact.write_text('{"phase":"first"}\n')
    later_artifact.write_text('{"phase":"later"}\n')
    first = ChildOutcome(
        child_run_id="child-checkpoint", parent_run_id=run_spec.run_id,
        tool="cached-structure-acquisition", phase="acquisition", attempt=1,
        status="completed", output_fingerprint="1" * 64,
    )
    later = ChildOutcome(
        child_run_id="child-after-checkpoint", parent_run_id=run_spec.run_id,
        tool="cached-bioactivity-acquisition", phase="acquisition", attempt=2,
        status="completed_empty", output_fingerprint="2" * 64,
    )
    for index, status in enumerate(("started", first.status), 1):
        store.append_trace(trace_for(store, first, status, index))
    store.update_manifest(
        child_runs=(first,), artifacts={"first.json": sha256_file(first_artifact)},
    )
    checkpoint = checkpoint_for(store, ledger_path)
    store.write_checkpoint(checkpoint)

    for index, status in enumerate(("started", later.status), 3):
        store.append_trace(trace_for(store, later, status, index))
    store.update_manifest(
        child_runs=(first, later),
        artifacts={
            "first.json": sha256_file(first_artifact),
            "later.json": sha256_file(later_artifact),
        },
    )
    reopened = RunStore.reopen(
        root=tmp_path / "runs", run_id=run_spec.run_id,
        registry_fingerprint=registry.fingerprint,
    )
    reopened.validate_resume(
        checkpoint, ledger_path=ledger_path,
        artifact_paths={"first.json": first_artifact, "later.json": later_artifact},
    )
    assert len(reopened.traces()) == checkpoint.trace_position + 2
    assert reopened.manifest.child_runs[:1] == checkpoint.worker_outcomes

    changed_prefix = replace(
        checkpoint, worker_outcomes=(replace(first, status="failed"),)
    )
    with pytest.raises(ResumeError, match="worker outcomes are stale"):
        reopened.validate_resume(
            changed_prefix, ledger_path=ledger_path,
            artifact_paths={"first.json": first_artifact, "later.json": later_artifact},
        )


def test_offline_evaluation_covers_order_lineage_outcomes_snapshots_and_disabled_export(tmp_path):
    run_spec = spec(run_id="offline-evaluation")
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    children = tuple(
        ChildOutcome(
            child_run_id=f"child-evaluation-{index}", parent_run_id=run_spec.run_id,
            tool=tool, phase="acquisition", attempt=index, status=status,
            output_fingerprint=None if status == "refused" else f"{index}" * 64,
            refusal_fingerprint="f" * 64 if status == "refused" else None,
            error="synthetic handled failure" if status == "failed" else None,
        )
        for index, (tool, status) in enumerate((
            ("cached-structure-acquisition", "zero_rows"),
            ("cached-bioactivity-acquisition", "refused"),
            ("cached-observation-acquisition", "failed"),
            ("cached-auxiliary-acquisition", "completed_empty"),
        ), 1)
    )
    store.update_manifest(child_runs=children, status="failed")
    events = []
    for child in children:
        events.extend((
            trace_for(store, child, "started", len(events) + 1),
            trace_for(store, child, child.status, len(events) + 2),
        ))
    evaluation = evaluate_offline_run(store.manifest, events, snapshot_ids=["a" * 64] * 3)
    assert evaluation["passed"] is True
    assert evaluation["external_export"] == "disabled"
    assert evaluation["event_count"] == 8
    assert evaluation["child_count"] == 4
    assert all(event.input_fingerprint == "0" * 64 for event in events)
    assert events[3].refusal_fingerprint == "f" * 64
    assert events[-1].event_id == trace_for(store, children[-1], children[-1].status, 8).event_id

    contradictory = evaluate_offline_run(
        store.manifest, events, snapshot_ids=["a" * 64, "b" * 64, "a" * 64]
    )
    assert contradictory["passed"] is False
    assert "contradictory snapshot IDs" in contradictory["errors"][0]
    wrong_parent = [*events[:-1], replace(events[-1], parent_run_id="other-parent", event_id="")]
    lineage = evaluate_offline_run(store.manifest, wrong_parent)
    assert "trace parent run identity differs from manifest lineage" in lineage["errors"]
    missing_terminal = evaluate_offline_run(store.manifest, events[:-1])
    assert any("trace terminal outcomes" in error for error in missing_terminal["errors"])


def test_offline_evaluation_accepts_both_curation_barriers_but_not_uncurated_inference(tmp_path):
    run_spec = spec(run_id="offline-phase-dag")
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )

    def execution(phases):
        children = tuple(
            ChildOutcome(
                child_run_id=f"child-phase-{index}", parent_run_id=run_spec.run_id,
                tool=f"phase-tool-{index}", phase=phase, attempt=1, status="completed",
                output_fingerprint=f"{index}" * 64,
            )
            for index, phase in enumerate(phases, 1)
        )
        events = []
        for child in children:
            events.extend((
                trace_for(store, child, "started", len(events) + 1),
                trace_for(store, child, child.status, len(events) + 2),
            ))
        return children, events

    children, events = execution(
        ("acquisition", "curation", "inference", "curation", "assessment")
    )
    store.update_manifest(
        child_runs=children, status="completed", assessment_publication_committed=True,
    )
    evaluated = evaluate_offline_run(store.manifest, events, snapshot_ids=["a" * 64])
    assert evaluated["passed"] is True

    invalid_children, invalid_events = execution(("acquisition", "inference"))
    store.update_manifest(
        child_runs=invalid_children, status="failed", assessment_publication_committed=False,
    )
    rejected = evaluate_offline_run(store.manifest, invalid_events)
    assert rejected["passed"] is False
    assert "trace phase ordering is invalid" in rejected["errors"]


def test_manifest_rejects_duplicate_row_ids_not_distinct_repeated_observations(tmp_path, make_row):
    run_spec = spec(run_id="manifest-write-uniqueness")
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    ledger_path = tmp_path / "repeated-observations.sqlite"
    init_db(ledger_path)
    with Ledger(ledger_path) as ledger:
        first_id, second_id = ledger.append([make_row(), make_row()])
        first, second = ledger.query(include_superseded=True)
        first_write = WriteRecord(
            row_id=first_id, stable_content_key=content_key(first), agent="test-agent",
            child_run_id="child-observations", operation="append",
        )
        second_write = WriteRecord(
            row_id=second_id, stable_content_key=content_key(second), agent="test-agent",
            child_run_id="child-observations", operation="append",
        )
        assert first_write.stable_content_key == second_write.stable_content_key
        store.update_manifest(writes=(first_write, second_write))
        validate_manifest_writes(store.manifest, ledger)
        with pytest.raises(ContractError, match="duplicate write IDs"):
            store.update_manifest(writes=(first_write, second_write, first_write))


def test_manifest_resolves_correction_history_and_rejects_missing_or_false_lineage(
    tmp_path, make_row
):
    run_spec = spec(run_id="manifest-correction-history")
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    ledger_path = tmp_path / "ledger.sqlite"
    init_db(ledger_path)
    with Ledger(ledger_path) as ledger:
        (predecessor_id,) = ledger.append([make_row(run_id="original-observation")])
        predecessor = ledger.query({"id": predecessor_id})[0]
        winner_id = ledger.supersede(
            predecessor_id,
            make_row(outcome="inactive", value=0.01, run_id="curated-correction"),
        )
        winner = ledger.query({"id": winner_id})[0]
        original_write = WriteRecord(
            row_id=predecessor_id, stable_content_key=content_key(predecessor),
            agent="test-agent", child_run_id="child-original", operation="append",
        )
        correction_write = WriteRecord(
            row_id=winner_id, stable_content_key=content_key(winner),
            agent="test-curator", child_run_id="child-correction",
            operation="correction_winner",
            supersession_lineage=({
                "superseded_row_id": predecessor_id,
                "superseded_by_row_id": winner_id,
            },),
        )
        store.update_manifest(writes=(original_write, correction_write))
        validate_manifest_writes(store.manifest, ledger)

        false_lineage = replace(
            correction_write,
            supersession_lineage=({
                "superseded_row_id": predecessor_id,
                "superseded_by_row_id": "0" * 32,
            },),
        )
        store.update_manifest(writes=(original_write, false_lineage))
        with pytest.raises(ResumeError, match="supersession lineage"):
            validate_manifest_writes(store.manifest, ledger)

        store.update_manifest(writes=(replace(original_write, row_id="0" * 32),))
        with pytest.raises(ResumeError, match="missing from ledger history"):
            validate_manifest_writes(store.manifest, ledger)


def test_coordinator_resume_never_repeats_an_append_or_artifact_set(tmp_path):
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=make_seed(),
    )
    journal = PhaseJournal(tmp_path / "journal.json", phase_id="resume-after-append")
    artifact = tmp_path / "required.json"

    def missing_artifact():
        return {"required": artifact}

    with pytest.raises(Exception):
        coordinator.publish_rows(
            [_row(1)], child_run_id="child-resume", journal=journal,
            artifact_writer=missing_artifact,
        )
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 1
    artifact.write_text('{"published":true}\n')
    first = coordinator.resume(journal, artifact_writer=missing_artifact)
    second = coordinator.resume(journal, artifact_writer=missing_artifact)
    assert first.phase_committed is second.phase_committed is True
    assert first.artifact_hashes == second.artifact_hashes
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 1

    tampered = tmp_path / "tampered-journal.json"
    document = json.loads(journal.path.read_text())
    document["writes"][0]["row_id"] = "0" * 32
    tampered.write_text(json.dumps(document))
    other = PhaseJournal(tampered, phase_id="resume-after-append")
    with pytest.raises(Exception, match="missing or contradictory"):
        coordinator.resume(other, artifact_writer=missing_artifact)
