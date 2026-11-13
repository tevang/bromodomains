"""Native bounded scheduler, preflight refusal and final-barrier tests."""
from __future__ import annotations

import threading

import pytest

from bromodomain_triage.orchestration.publication import PublicationOutcome

from bromodomain_triage.orchestration.errors import AuthorizationError, OrchestrationError
from bromodomain_triage.orchestration.models import CandidateBatch, InferenceResult
from bromodomain_triage.orchestration.persistence import RunStore
from bromodomain_triage.orchestration.registry import ToolRegistry
from bromodomain_triage.orchestration.supervisor import Invocation, Supervisor

from tests.test_orchestration_contracts import scope, spec


def supervisor(tmp_path, *, workers=4, adapters=None, **changes):
    run_spec = spec(worker_cap=workers, **changes)
    registry = ToolRegistry.load(worker_cap=workers)
    store = RunStore.create(
        run_spec, root=tmp_path / ".work" / "orchestration",
        registry_fingerprint=registry.fingerprint,
    )
    return Supervisor(run_spec, registry, adapters or {}, store=store)


def completed_batch(payload, context):
    return CandidateBatch(
        batch_id=f"batch-{payload['id']}", tool="cached-structure-acquisition",
        source="pdb", target_scope=scope(), candidates=({"candidate": payload["id"]},),
        coverage=(), status="completed", retrieval_provenance={}, licences={"pdb": "CC0"},
    )


def test_acquisition_workers_actually_overlap_and_manifest_order_is_deterministic(tmp_path):
    ready = threading.Barrier(4, timeout=5)
    active = 0
    maximum = 0
    lock = threading.Lock()

    def blocking(payload, context):
        nonlocal active, maximum
        with lock:
            active += 1
            maximum = max(maximum, active)
        try:
            ready.wait()
            return completed_batch(payload, context)
        finally:
            with lock:
                active -= 1

    supervised = supervisor(
        tmp_path, adapters={"cached_structure": blocking},
    )
    outcome = supervised.run_phase("acquisition", [
        Invocation("cached-structure-acquisition", {"id": f"public-{index}"})
        for index in range(4)
    ])
    outcome.require_success()
    assert maximum == 4
    ids = [child.child_run_id for child in outcome.children]
    assert ids == [child.child_run_id for child in supervised.manifest.child_runs]
    terminals = [event for event in supervised.store.traces() if event.status != "started"]
    assert [event.child_run_id for event in terminals] == ids


def test_inference_workers_share_snapshot_but_have_isolated_staging(tmp_path):
    ready = threading.Barrier(3, timeout=5)
    inputs = []

    def blocking(payload, context):
        inputs.append((payload, context))
        ready.wait()
        assert context.staging_dir.is_dir()
        assert not any(context.staging_dir.parent.glob("*/ sibling-*"))
        return InferenceResult(
            tool=payload["tool"], snapshot_id=payload["snapshot_id"],
            rows=(), artifacts={"public": [], "private": []}, status="completed",
        )

    supervised = supervisor(tmp_path, workers=3, adapters={
        name: blocking for name in ("chemotype_inference", "homology_inference", "promiscuity_inference")
    })
    snapshot_id = "a" * 64
    outcome = supervised.run_phase("inference", [
        Invocation(tool, {"tool": tool, "snapshot_id": snapshot_id, "declared_inputs": {}})
        for tool in ("chemotype-inference", "homology-inference", "promiscuity-inference")
    ])
    outcome.require_success()
    supervised.close_inference(outcome, snapshot_id=snapshot_id)
    assert len({payload["snapshot_id"] for payload, _ in inputs}) == 1
    assert len({context.staging_dir for _, context in inputs}) == 3
    with pytest.raises(AuthorizationError, match="publication"):
        supervised.assess(Invocation("triage-assessor", {}))
    supervised.mark_inference_published([
        PublicationOutcome(0, 0, 0, (), {}, True) for _ in range(3)
    ])
    supervised.close_feedback()
    refused = supervised.assess(Invocation("undeclared-assessor", {}))
    assert refused.children[0].status == "refused"
    assert supervised.manifest.status == "failed"


def test_one_wrong_phase_call_refuses_whole_phase_before_any_adapter_starts(tmp_path):
    entered = []
    supervised = supervisor(tmp_path, adapters={"cached_structure": lambda *args: entered.append(args)})
    outcome = supervised.run_phase("acquisition", [
        Invocation("cached-structure-acquisition", {"id": "valid"}),
        Invocation("homology-inference", {"snapshot_id": "not-started"}),
    ])
    assert entered == []
    assert outcome.succeeded is False
    assert [child.status for child in outcome.children] == ["refused"]
    assert supervised.manifest.status == "failed"
    assert supervised.manifest.refusals
    with pytest.raises(AuthorizationError):
        supervised.assess(Invocation("triage-assessor", {}))


def test_assessment_runs_alone_last_and_cap_termination_suppresses_it(tmp_path):
    calls = []

    def inference(payload, context):
        return InferenceResult(
            tool=payload["tool"], snapshot_id=payload["snapshot_id"],
            rows=(), artifacts={"public": [], "private": []}, status="completed",
        )

    supervised = supervisor(tmp_path, workers=3, adapters={
        name: inference for name in ("chemotype_inference", "homology_inference", "promiscuity_inference")
    } | {"triage_assessor": lambda payload, context: calls.append(context) or {"ok": True}})
    outcome = supervised.run_phase("inference", [
        Invocation(tool, {"tool": tool, "snapshot_id": "b" * 64}) for tool in
        ("chemotype-inference", "homology-inference", "promiscuity-inference")
    ])
    supervised.close_inference(outcome, snapshot_id="b" * 64)
    supervised.mark_inference_published([
        PublicationOutcome(0, 0, 0, (), {}, True) for _ in range(3)
    ])
    supervised.close_feedback()
    assessment = supervised.assess(Invocation("triage-assessor", {"artifact_set": {}}))
    assert assessment.succeeded and len(calls) == 1
    assert supervised.manifest.status == "running"
    with pytest.raises(AuthorizationError, match="committed artifacts"):
        supervised.finish()
    supervised.mark_assessment_published({"report.csv": "d" * 64})
    supervised.finish()
    assert supervised.manifest.status == "completed"
    capped = supervisor(tmp_path / "capped", requery_cap=0, inference_rerun_cap=0)
    capped.store.update_manifest(
        status="cap_reached", exhausted_counter="requery",
        attempted_next_operation={"operation": "targeted_requery", "request_fingerprint": "c" * 64},
    )
    with pytest.raises(AuthorizationError, match="cap-terminated"):
        capped.assess(Invocation("triage-assessor", {}))


def test_one_still_active_inference_worker_blocks_assessment(tmp_path):
    all_started = threading.Barrier(3, timeout=5)
    two_finished = threading.Event()
    release_last = threading.Event()
    finished = 0
    lock = threading.Lock()

    def result(payload):
        return InferenceResult(
            tool=payload["tool"], snapshot_id=payload["snapshot_id"],
            rows=(), artifacts={"public": [], "private": []}, status="completed",
        )

    def blocking(payload, context):
        nonlocal finished
        all_started.wait()
        if payload["tool"] == "homology-inference":
            release_last.wait(timeout=5)
        else:
            with lock:
                finished += 1
                if finished == 2:
                    two_finished.set()
        return result(payload)

    supervised = supervisor(tmp_path, workers=3, adapters={
        name: blocking for name in (
            "chemotype_inference", "homology_inference", "promiscuity_inference"
        )
    })
    invocations = [
        Invocation(tool, {"tool": tool, "snapshot_id": "e" * 64})
        for tool in ("chemotype-inference", "homology-inference", "promiscuity-inference")
    ]
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=1) as driver:
        future = driver.submit(supervised.run_phase, "inference", invocations)
        try:
            assert two_finished.wait(timeout=5)
            with pytest.raises(AuthorizationError, match="worker is active"):
                supervised.assess(Invocation("triage-assessor", {}))
        finally:
            release_last.set()
        outcome = future.result(timeout=5)
    outcome.require_success()


def test_partial_inference_failure_cannot_close_or_publish_the_barrier(tmp_path):
    def inference(payload, context):
        if payload["tool"] == "homology-inference":
            raise RuntimeError("synthetic partial worker failure")
        return InferenceResult(
            tool=payload["tool"], snapshot_id=payload["snapshot_id"],
            rows=(), artifacts={"public": [], "private": []}, status="completed",
        )

    supervised = supervisor(tmp_path, workers=3, adapters={
        name: inference for name in (
            "chemotype_inference", "homology_inference", "promiscuity_inference"
        )
    })
    outcome = supervised.run_phase("inference", [
        Invocation(tool, {"tool": tool, "snapshot_id": "f" * 64})
        for tool in ("chemotype-inference", "homology-inference", "promiscuity-inference")
    ])
    assert [child.status for child in outcome.children] == [
        "completed", "failed", "completed"
    ]
    assert outcome.results[0] is not None
    assert outcome.results[1] is None
    assert outcome.results[2] is not None
    with pytest.raises(OrchestrationError, match="failed"):
        supervised.close_inference(outcome, snapshot_id="f" * 64)
    assert supervised.manifest.inference_snapshot_id is None
    assert supervised.manifest.inference_publications_committed is False
    with pytest.raises(AuthorizationError, match="failed/incomplete/cap-terminated"):
        supervised.assess(Invocation("triage-assessor", {}))
