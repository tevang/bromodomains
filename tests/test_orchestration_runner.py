"""Runner-level crash recovery and real feedback/conflict integration tests.

The expensive scientific computations are replaced with tiny deterministic
artifacts.  Scheduling, candidate serialization, ledgers, snapshots,
journals, checkpoints and atomic publication remain the production paths.
"""
from __future__ import annotations

import json
from collections import Counter
from dataclasses import dataclass, replace
from pathlib import Path
from types import SimpleNamespace

import pytest

from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.ledger.errors import LedgerError
from bromodomain_triage.bioactivity.ledger_writer import LedgerSession
from bromodomain_triage.orchestration import runner
from bromodomain_triage.orchestration.conflicts import apply_decision
from bromodomain_triage.orchestration.errors import (
    AuthorizationError, OrchestrationError, PublicationError, ResumeError,
)
from bromodomain_triage.orchestration.inference import (
    homology_inference as real_homology_inference,
)
from bromodomain_triage.orchestration.acquisition import (
    bioactivity_target_candidates,
    cached_bioactivity_candidates as real_cached_bioactivity_candidates,
    target_scope_from_seed,
)
from bromodomain_triage.orchestration.feedback import FeedbackController
from bromodomain_triage.orchestration.models import (
    CandidateBatch,
    ChemotypeSupport,
    CoverageRecord,
    CuratorDecision,
    DomainGroupMap,
    EvidenceSnapshot,
    InferenceResult,
    QueryScope,
    RequeryRequest,
    TargetScope,
    content_key,
    fingerprint,
)
from bromodomain_triage.orchestration.persistence import RunStore, validate_manifest_writes
from bromodomain_triage.orchestration.publication import CurationWriteCoordinator, PhaseJournal
from bromodomain_triage.orchestration.registry import ToolRegistry
from bromodomain_triage.orchestration.snapshot import hash_input_path
from bromodomain_triage.orchestration.supervisor import Invocation, Supervisor
from bromodomain_triage.targets import load_seed
from tests.bioactivity_helpers import fake_request, make_seed as make_bioactivity_seed
from tests.structures_helpers import make_seed
from tests.test_orchestration_contracts import scope, spec, target


@dataclass(frozen=True)
class _ScreenBatchStub:
    batch_id: str


@dataclass(frozen=True)
class _PreparedScreenStub:
    run_id: str
    batch: _ScreenBatchStub


class RunnerHarness:
    def __init__(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, run_id="runner-crash",
        groups: DomainGroupMap | None = None, target_scope=None,
        requery_cap=0, inference_rerun_cap=0, query_scope=None,
        ledger_path: Path | None = None, registry_path: Path | None = None,
    ) -> None:
        self.root = tmp_path / "runs"
        self.ledger_path = ledger_path
        self.registry_path = registry_path
        self.run_id = run_id
        self.target_scope = target_scope or scope()
        self.groups = groups or DomainGroupMap(
            version="groups-v1", groups={}, curation_ref="curated:none",
        )
        files = {}
        for name in runner.CanonicalInputPaths().as_dict():
            path = tmp_path / "inputs" / f"{name}.txt"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(f"validated {name}\n".encode())
            files[name] = path
        self.paths = runner.CanonicalInputPaths(**files)
        inputs = {name: hash_input_path(path) for name, path in files.items()}
        inputs["domain_group_map"] = __import__("hashlib").sha256(
            runner._json_bytes(self.groups.to_dict())
        ).hexdigest()
        self.spec = spec(
            run_id=run_id, target_scope=self.target_scope,
            query_scope=query_scope or QueryScope(
                scope_id="public-test", universe_id="public", public=True,
            ),
            domain_group_map=self.groups, inputs=inputs,
            requery_cap=requery_cap, inference_rerun_cap=inference_rerun_cap,
        )
        self.seed = make_seed()
        self.claims = ()
        self.calls = Counter()
        self.custom_bioactivity = None
        self.real_cached_bioactivity = False
        self.custom_homology = None
        self.driver = None
        monkeypatch.setattr(runner, "load_seed", lambda _path: self.seed)
        monkeypatch.setattr(runner, "load_library", lambda _path: SimpleNamespace(
            version=self.spec.motif_library_version,
        ))
        monkeypatch.setattr(runner, "load_disclosed_hit_batch", lambda _path: None)
        monkeypatch.setattr(
            runner, "prepare_screen_batch",
            lambda _batch, _seed: _PreparedScreenStub(
                run_id="test-inhouse", batch=_ScreenBatchStub(batch_id="test-inhouse"),
            ),
        )

        def empty_prepared(*_args, **_kwargs):
            return SimpleNamespace(row_ids=(), run_id="test-inhouse", n_compounds=0)

        import bromodomain_triage.ingest
        monkeypatch.setattr(bromodomain_triage.ingest, "publish_screen_batch", empty_prepared)

        def empty(tool, source, target_scope, *, proof=False):
            coverage = CoverageRecord(
                coverage_id=tool + ":coverage", source=source,
                target_scope=target_scope, domain_group=None,
                status="completed" if proof else "cached_without_coverage_proof",
                coverage_proof=fingerprint({"scope": target_scope.to_dict(), "empty": True}) if proof else None,
                record_count=0,
            )
            return CandidateBatch(
                batch_id=tool, tool=tool, source=source, target_scope=target_scope,
                candidates=(), coverage=(coverage,), status="completed",
                retrieval_provenance={"validated_cache": True}, licences={source: "test-public"},
            )

        def structure(_path, *, target_scope, **_kwargs):
            self.calls["structure"] += 1
            return empty("cached-structure-acquisition", "pdb", target_scope)

        def bioactivity(source, path, *, target_scope, **kwargs):
            self.calls["bioactivity"] += 1
            if self.custom_bioactivity is not None:
                return self.custom_bioactivity(source, target_scope, **kwargs)
            if self.real_cached_bioactivity:
                # The runner itself chooses these proof arguments. Never infer
                # coverage from a test scope name or manufacture a proof hash.
                assert kwargs["ledgered_active_only"] is True
                assert kwargs["coverage_proof"] is (kwargs["domain_group"] is not None)
                return real_cached_bioactivity_candidates(
                    source, path, target_scope=target_scope, **kwargs,
                )
            return empty("cached-bioactivity-acquisition", source, target_scope)

        monkeypatch.setattr(runner, "cached_structure_candidates", structure)
        monkeypatch.setattr(runner, "cached_bioactivity_candidates", bioactivity)
        monkeypatch.setattr(
            runner, "cached_observation_candidates",
            lambda *_args, target_scope, **_kwargs: empty(
                "cached-observation-acquisition", "pdb-exact-lookup", target_scope,
            ),
        )
        monkeypatch.setattr(
            runner, "cached_auxiliary_candidates",
            lambda *_args, target_scope, **_kwargs: empty(
                "cached-auxiliary-acquisition", "zinc-availability", target_scope,
            ),
        )

        def chemotype(_payload, context):
            self.calls["chemotype"] += 1
            (context.staging_dir / "matches.jsonl").write_bytes(b"")
            return InferenceResult(
                snapshot_id=_payload["snapshot_id"], tool="chemotype-inference",
                rows=(), artifacts={"public": [str(context.staging_dir / "matches.jsonl")], "private": []},
                status="completed_empty",
            )

        def homology(_payload, context):
            self.calls["homology"] += 1
            if self.custom_homology is not None:
                self.custom_homology()
            public = []
            for name in (
                "family_alignment.fasta", "family_alignment.json", "reference_manifest.json",
                "pocket_projections.json", "whole_domain_identity_report.json",
                "calibration_status.json", "transfer_records.jsonl",
            ):
                path = context.staging_dir / name
                if name.endswith(".json"):
                    path.write_text('{"rows":[]}\n')
                else:
                    path.write_bytes(b"")
                public.append(str(path))
            private = context.staging_dir / "homology_requests.jsonl"
            private.write_bytes(b"")
            return InferenceResult(
                snapshot_id=_payload["snapshot_id"], tool="homology-inference",
                rows=(), artifacts={"public": public, "private": [str(private)]},
                status="completed_empty",
            )

        def promiscuity(_payload, context):
            self.calls["promiscuity"] += 1
            path = context.staging_dir / "recurrence.json"
            path.write_text('{"rows":[]}\n')
            return InferenceResult(
                snapshot_id=_payload["snapshot_id"], tool="promiscuity-inference",
                rows=(), artifacts={"public": [str(path)], "private": []},
                status="completed_empty",
            )

        monkeypatch.setattr(runner, "chemotype_inference", chemotype)
        monkeypatch.setattr(runner, "homology_inference", homology)
        monkeypatch.setattr(runner, "promiscuity_inference", promiscuity)
        monkeypatch.setattr(
            runner, "_support_claims_from_matches",
            lambda _path, motif_library_version: self.claims,
        )
        monkeypatch.setattr(
            runner, "_build_report",
            lambda snapshot, _inputs, _paths: SimpleNamespace(snapshot_id=snapshot.snapshot_id),
        )

        def assessor(snapshot, _inputs, _paths, report_holder):
            def assess(payload, context):
                self.calls["assessor"] += 1
                assert payload["snapshot"] is snapshot
                assert payload["snapshot_id"] == snapshot.snapshot_id
                outputs = []
                for name in ("hit_triage_report.csv", "hit_triage_dossier.md"):
                    path = context.staging_dir / name
                    path.write_bytes(f"{name}:{snapshot.snapshot_id}\n".encode())
                    outputs.append(str(path))
                report_holder["report"] = SimpleNamespace(snapshot_id=snapshot.snapshot_id)
                return InferenceResult(
                    snapshot_id=snapshot.snapshot_id, tool="triage-assessor", rows=(),
                    artifacts={"public": outputs, "private": []}, status="completed",
                )
            return assess

        monkeypatch.setattr(runner, "_assessor_adapter", assessor)

    def run(self, *, resume=False):
        output = self.root / self.run_id / "outputs"
        return runner.run_orchestrated(
            self.spec, self.paths, store_root=self.root,
            csv_path=output / "hit_triage_report.csv",
            dossier_path=output / "hit_triage_dossier.md",
            resume=resume, requery_driver=self.driver,
            ledger_path=self.ledger_path, registry_path=self.registry_path,
        )

    def store(self):
        registry = ToolRegistry.load(worker_cap=self.spec.worker_cap)
        return RunStore.reopen(
            root=self.root, run_id=self.run_id,
            registry_fingerprint=registry.fingerprint,
        )


class _InjectedWriterCrash(BaseException):
    """A BaseException fault that bypasses Supervisor's ordinary-error capture."""


def _replacement_bioactivity_setup(tmp_path: Path):
    seed = make_bioactivity_seed()
    target_scope = target_scope_from_seed(seed, accessions={"O60885"})
    acquired = bioactivity_target_candidates(
        "chembl", "O60885", seed=seed, target_scope=target_scope,
        staging_dir=tmp_path / "mining", sleep=lambda _seconds: None,
        request=fake_request, retrieval_date="2026-10-31",
        retrieved_at="2026-10-31T00:00:00+00:00",
    )
    first = dict(acquired.candidates[0])
    first.update({
        "assay_description": "BRD4-BD1 curated assay", "source_record_id": "fixture-replacement-1",
        "classification": "active", "normalised_pactivity": 8.0,
        "reported_value": "10", "reported_relation": "=", "reported_units": "nM",
        "rejection_reason": None, "ledger_status": "written",
    })
    second = dict(first, source_record_id="fixture-replacement-2")
    appended = dict(first, source_record_id="fixture-new-append")
    return seed, target_scope, acquired, (first, second, appended)


@pytest.mark.parametrize("fault", ["before_writer", "hard_crash", "ledger_error"])
def test_real_runner_bioactivity_supersede_append_is_exactly_once(
    tmp_path, monkeypatch, fault,
):
    seed, target_scope, acquired, records = _replacement_bioactivity_setup(tmp_path)
    ledger_path = tmp_path / "old-rules-ledger.sqlite"
    registry_path = tmp_path / "old-rules-registry.sqlite"
    with LedgerSession(
        ledger_path=ledger_path, registry_path=registry_path, seed=seed,
        run_id="legacy-old-rules", rules_version="pactivity_v0",
    ) as session:
        original = session.write_bioactivity_rows([dict(records[0]), dict(records[1])])
    assert len(original.written_ids) == 2
    with Ledger(ledger_path) as ledger:
        before_fault = ledger.query(include_superseded=True)
        old_live_ids = {row["id"] for row in ledger.query()}

    harness = RunnerHarness(
        tmp_path, monkeypatch, run_id=f"bioactivity-atomic-{fault}",
        target_scope=target_scope, ledger_path=ledger_path, registry_path=registry_path,
    )
    harness.seed = seed

    def replacements(source, candidate_scope, **_kwargs):
        assert source == "chembl"
        return replace(
            acquired, tool="cached-bioactivity-acquisition", target_scope=candidate_scope,
            candidates=tuple(dict(record) for record in records),
            coverage=(replace(acquired.coverage[0], record_count=len(records)),),
            content_fingerprint="",
        )

    harness.custom_bioactivity = replacements
    from bromodomain_triage.orchestration import publication
    original_candidate_writer = publication.publish_bioactivity_candidates
    original_supersede = Ledger.supersede
    adapter_calls = []
    writer_calls = []
    writer_run_ids = []
    injected = {"value": True}

    def candidate_writer(*args, **kwargs):
        adapter_calls.append(True)
        if fault == "before_writer" and injected["value"]:
            injected["value"] = False
            raise _InjectedWriterCrash("prepared journal before bioactivity writer entry")
        writer_calls.append(True)
        writer_run_ids.append(kwargs["run_id"])
        return original_candidate_writer(*args, **kwargs)

    def fail_after_first_supersede(self, row_id, new_row, *, allow_key_change=False):
        new_id = original_supersede(
            self, row_id, new_row, allow_key_change=allow_key_change,
        )
        if self._path == ledger_path and injected["value"]:
            injected["value"] = False
            if fault == "hard_crash":
                raise _InjectedWriterCrash("hard crash after first supersede before batch append")
            raise LedgerError("injected writer HALT after first supersede before batch append")
        return new_id

    monkeypatch.setattr(publication, "publish_bioactivity_candidates", candidate_writer)
    if fault != "before_writer":
        monkeypatch.setattr(Ledger, "supersede", fail_after_first_supersede)

    if fault == "ledger_error":
        with pytest.raises(OrchestrationError, match="completed barrier"):
            harness.run()
    else:
        with pytest.raises(_InjectedWriterCrash):
            harness.run()
    assert harness.calls["assessor"] == 0
    with Ledger(ledger_path) as ledger:
        assert ledger.query(include_superseded=True) == before_fault
    store = harness.store()
    prepared = [
        document for _path, document in runner._journal_documents(store.root / "journals")
        if document.get("state") == "prepared"
        and document.get("idempotency_key", {}).get("batch_id") == acquired.batch_id
    ]
    assert len(prepared) == 1
    assert "ledger_before" in prepared[0]
    assert prepared[0].get("writer_completed") is not True
    assert "after first supersede" in prepared[0]["error"] or "before bioactivity writer" in prepared[0]["error"]

    result = harness.run(resume=True)
    assert result.manifest.status == "completed"
    assert harness.calls["assessor"] == 1
    assert len(adapter_calls) == 2
    assert len(writer_calls) == (1 if fault == "before_writer" else 2)
    assert len(set(writer_run_ids)) == 1
    assert writer_run_ids[-1] == prepared[0]["idempotency_key"]["child_run_id"]
    assessment = [child for child in result.manifest.child_runs if child.phase == "assessment"]
    assert [(child.status, child.attempt) for child in assessment] == [("completed", 1)]

    with Ledger(ledger_path) as ledger:
        history = ledger.query(include_superseded=True)
        live = ledger.query()
        assert len(history) == 5
        assert len(live) == 3
        new_rows = [row for row in history if row["run_id"] != "legacy-old-rules"]
        assert len(new_rows) == 3
        assert {row["provenance_ref"] for row in new_rows} == {
            "fixture-replacement-1", "fixture-replacement-2", "fixture-new-append",
        }
        replacements_by_old = {
            row["id"]: row["superseded_by"] for row in history if row["id"] in old_live_ids
        }
        assert len(set(replacements_by_old.values())) == 2
        assert None not in replacements_by_old.values()
        assert {row["id"] for row in new_rows}.issuperset(replacements_by_old.values())
        validate_manifest_writes(result.manifest, ledger)

    repeated = harness.run(resume=True)
    assert repeated.manifest.logical_fingerprint == result.manifest.logical_fingerprint
    assert harness.calls["assessor"] == 1
    assert len(adapter_calls) == 2
    with Ledger(ledger_path) as ledger:
        assert ledger.query(include_superseded=True) == history


def test_real_runner_recovers_prepared_nonempty_homology_without_writer_replay(
    tmp_path, monkeypatch, make_row,
):
    from bromodomain_triage.homology.artefacts import read_jsonl, validate_transfer_record

    homology_dir = Path("data/homology").resolve()
    transfer = read_jsonl(homology_dir / "transfer_records.jsonl", validate_transfer_record)[0]
    source = transfer["source_target"]
    ledger_path = tmp_path / "homology-runner-ledger.sqlite"
    init_db(ledger_path)
    with Ledger(ledger_path) as ledger:
        source_id = ledger.append([make_row(
            target_domain_id=source["target_domain_id"],
            target_sequence=source["domain_sequence"],
            measured_on=source["target_domain_id"],
            provenance_ref="runner-nonempty-homology-source",
        )])[0]

    harness = RunnerHarness(
        tmp_path, monkeypatch, run_id="prepared-nonempty-homology",
        ledger_path=ledger_path, registry_path=tmp_path / "homology-registry.sqlite",
    )
    harness.paths = replace(harness.paths, homology_dir=homology_dir)
    harness.spec = replace(harness.spec, inputs={
        **harness.spec.inputs, "homology_dir": hash_input_path(homology_dir),
    })
    homology_calls = []

    def counted_homology(payload, context):
        homology_calls.append(payload["snapshot_id"])
        return real_homology_inference(payload, context)

    monkeypatch.setattr(runner, "homology_inference", counted_homology)
    original_advance = PhaseJournal.advance
    injected = {"value": True}

    def crash_after_homology_writer(self, state, **details):
        if (
            injected["value"] and state == "ledger_committed"
            and self.document.get("publication_kind") == "homology"
        ):
            injected["value"] = False
            raise _InjectedWriterCrash("complete homology writer before ledger_committed")
        return original_advance(self, state, **details)

    monkeypatch.setattr(PhaseJournal, "advance", crash_after_homology_writer)
    with pytest.raises(_InjectedWriterCrash):
        harness.run()
    assert harness.calls["assessor"] == 0
    assert len(homology_calls) == 1
    with Ledger(ledger_path) as ledger:
        after_writer = ledger.query(include_superseded=True)
        assert len(ledger.query({"evidence_type": "inferred_by_homology"})) == 1
        assert ledger.query({"id": source_id})[0]["superseded_by"] is None

    store = harness.store()
    journal_path = store.root / "journals" / "inference"
    prepared = [
        document for _path, document in runner._journal_documents(journal_path)
        if document.get("state") == "prepared"
        and document.get("publication_kind") == "homology"
    ]
    assert len(prepared) == 1
    assert prepared[0]["writer_completed"] is True
    assert prepared[0]["error"].startswith("_InjectedWriterCrash")

    monkeypatch.setattr(PhaseJournal, "advance", original_advance)

    def no_writer_replay(*_args, **_kwargs):
        pytest.fail("journal-authenticated homology recovery replayed its writer")

    monkeypatch.setattr(
        "bromodomain_triage.orchestration.publication.write_homology_inferences",
        no_writer_replay,
    )
    result = harness.run(resume=True)
    assert result.manifest.status == "completed"
    assert harness.calls["assessor"] == 1
    assert len(homology_calls) == 1
    homology_writes = [
        write for write in result.manifest.writes
        if write.stable_content_key["evidence_type"] == "inferred_by_homology"
    ]
    assert len(homology_writes) == 1
    assert homology_writes[0].stable_content_key["target_domain_id"] == (
        transfer["claimed_target"]["target_domain_id"]
    )
    journals = [
        document for _path, document in runner._journal_documents(journal_path)
        if document.get("publication_kind") == "homology"
    ]
    assert len(journals) == 1
    assert journals[0]["state"] == "phase_committed"
    assert journals[0]["recovered_from_prepared"] is True
    with Ledger(ledger_path) as ledger:
        assert ledger.query(include_superseded=True) == after_writer
        validate_manifest_writes(result.manifest, ledger)

    # Reconstruct the runner's typed inference result, not only its ledger row:
    # this is the nonempty citation set whose terminal fingerprint is resumed.
    reopened = harness.store()
    snapshot = runner._snapshot_from_sidecar(reopened.root / "snapshots" / "inference.sqlite")
    inputs = {
        **harness.paths.as_dict(),
        "domain_group_map": reopened.root / "inputs" / "domain_group_map.json",
    }
    supervisor = SimpleNamespace(store=reopened, manifest=reopened.manifest)
    reconstructed = runner._resume_inference_results(supervisor, snapshot, inputs)
    citations = reconstructed["homology-inference"].rows
    assert citations == tuple(write.stable_content_key for write in homology_writes)
    assert citations
    repeated = harness.run(resume=True)
    assert repeated.manifest.logical_fingerprint == result.manifest.logical_fingerprint
    assert harness.calls["assessor"] == 1
    assert len(homology_calls) == 1


def test_missing_and_unregistered_initial_checkpoint_both_resume_once(tmp_path, monkeypatch):
    harness = RunnerHarness(tmp_path, monkeypatch)
    original_checkpoint = runner._checkpoint
    first = {"value": True}

    def no_initial_checkpoint(*args, **kwargs):
        if first["value"] and kwargs["phase"] == "initialized":
            raise RuntimeError("crash before initial checkpoint")
        return original_checkpoint(*args, **kwargs)

    monkeypatch.setattr(runner, "_checkpoint", no_initial_checkpoint)
    with pytest.raises(RuntimeError, match="before initial"):
        harness.run()
    monkeypatch.setattr(runner, "_checkpoint", original_checkpoint)
    first_result = harness.run(resume=True)
    assert first_result.manifest.status == "completed"
    assert len([c for c in first_result.manifest.child_runs if c.phase == "acquisition"]) == 4

    # Explicitly request the canonical second run so an overridden per-test
    # fallback cannot be selected by the stale typed specification.
    second = RunnerHarness(
        tmp_path / "second", monkeypatch, run_id="checkpoint-registration-gap",
    )
    original_update = RunStore.update_manifest
    injected = {"value": True}

    def crash_before_registration(self, **changes):
        if injected["value"] and changes.get("checkpoints"):
            injected["value"] = False
            raise RuntimeError("crash after atomic checkpoint before registration")
        return original_update(self, **changes)

    monkeypatch.setattr(RunStore, "update_manifest", crash_before_registration)
    with pytest.raises(RuntimeError, match="before registration"):
        second.run()
    monkeypatch.setattr(RunStore, "update_manifest", original_update)
    result = second.run(resume=True)
    assert result.manifest.status == "completed"
    assert result.manifest.checkpoints[0] == "checkpoint-initialized-1"
    assert len([c for c in result.manifest.child_runs if c.phase == "acquisition"]) == 4


def test_trace_manifest_gap_recovers_staged_acquisition_without_repeating_it(tmp_path, monkeypatch):
    harness = RunnerHarness(tmp_path, monkeypatch)
    original_update = RunStore.update_manifest
    injected = {"value": True}

    def crash_after_traces(self, **changes):
        if injected["value"] and changes.get("child_runs"):
            injected["value"] = False
            raise RuntimeError("terminal traces durable before child manifest")
        return original_update(self, **changes)

    monkeypatch.setattr(RunStore, "update_manifest", crash_after_traces)
    with pytest.raises(RuntimeError, match="before child manifest"):
        harness.run()
    monkeypatch.setattr(RunStore, "update_manifest", original_update)
    acquisition_counts = (harness.calls["structure"], harness.calls["bioactivity"])
    result = harness.run(resume=True)
    assert (harness.calls["structure"], harness.calls["bioactivity"]) == acquisition_counts
    assert result.manifest.status == "completed"
    assert len([c for c in result.manifest.child_runs if c.phase == "acquisition"]) == 4
    assert json.loads((harness.root / harness.run_id / "evaluation.json").read_text())["passed"]


def test_only_failed_inference_sibling_is_retried_and_empty_passes_can_complete(tmp_path, monkeypatch):
    harness = RunnerHarness(tmp_path, monkeypatch)
    failed = {"value": True}

    def fail_once():
        if failed["value"]:
            failed["value"] = False
            raise RuntimeError("injected homology failure")

    harness.custom_homology = fail_once
    with pytest.raises(Exception, match="completed barrier"):
        harness.run()
    result = harness.run(resume=True)
    assert result.manifest.status == "completed"
    assert harness.calls["homology"] == 2
    assert harness.calls["chemotype"] == harness.calls["promiscuity"] == 1
    assert any(c.tool == "homology-inference" and c.status == "failed" for c in result.manifest.child_runs)
    assert {c.status for c in result.manifest.child_runs if c.phase == "inference"} >= {
        "completed_empty", "failed",
    }


def test_journal_only_artifacts_reconcile_before_checkpoint(tmp_path, monkeypatch):
    harness = RunnerHarness(tmp_path, monkeypatch)
    original = CurationWriteCoordinator.adapter
    injected = {"value": True}

    def crash_after_derived_commit(self, payload, context):
        outcome = original(self, payload, context)
        if injected["value"] and payload.get("kind") == "derived":
            injected["value"] = False
            raise RuntimeError("derived journal committed before child outcome")
        return outcome

    monkeypatch.setattr(CurationWriteCoordinator, "adapter", crash_after_derived_commit)
    with pytest.raises(Exception, match="completed barrier"):
        harness.run()
    monkeypatch.setattr(CurationWriteCoordinator, "adapter", original)
    inference_counts = tuple(harness.calls[name] for name in ("chemotype", "homology", "promiscuity"))
    result = harness.run(resume=True)
    assert tuple(harness.calls[name] for name in ("chemotype", "homology", "promiscuity")) == inference_counts
    assert result.manifest.inference_publications_committed
    assert len([c for c in result.manifest.child_runs if c.phase == "assessment"]) == 1
    assert json.loads((harness.root / harness.run_id / "evaluation.json").read_text())["passed"]


@pytest.mark.parametrize("crash_state", ["artifacts_pending", "verified"])
def test_real_runner_recovers_renamed_artifacts_without_early_manifest_or_repeat_inference(
    tmp_path, monkeypatch, crash_state,
):
    harness = RunnerHarness(tmp_path, monkeypatch, run_id=f"artifact-{crash_state}")
    original_advance = PhaseJournal.advance
    injected = {"value": True}

    def crash_around_verified(self, state, **details):
        is_chemotype = (
            self.path.parent.name == "inference"
            and str(self.document.get("artifact_destination", "")).endswith("/published/chemotype")
        )
        if injected["value"] and is_chemotype and state == "verified":
            injected["value"] = False
            if crash_state == "artifacts_pending":
                # The atomic directory rename has happened; its hash journal has not.
                raise RuntimeError("crash after artifact rename before verified")
            original_advance(self, state, **details)
            raise RuntimeError("crash after verified before phase commit")
        return original_advance(self, state, **details)

    monkeypatch.setattr(PhaseJournal, "advance", crash_around_verified)
    with pytest.raises(Exception, match="completed barrier"):
        harness.run()
    monkeypatch.setattr(PhaseJournal, "advance", original_advance)

    journal_path = next(
        path for path in (harness.root / harness.run_id / "journals" / "inference").glob("*.json")
        if str(json.loads(path.read_text()).get("artifact_destination", "")).endswith(
            "/published/chemotype"
        )
    )
    assert json.loads(journal_path.read_text())["state"] == crash_state
    store = harness.store()
    catalog = runner._reconcile_artifact_catalog(store)
    assert "matches.jsonl" in catalog
    assert "matches.jsonl" not in store.manifest.artifacts
    with Ledger(store.root / "evidence" / "ledger.sqlite") as ledger:
        before_rows = ledger.query(include_superseded=True)
    worker_counts = dict(harness.calls)

    result = harness.run(resume=True)
    expected_counts = dict(worker_counts)
    expected_counts["assessor"] = expected_counts.get("assessor", 0) + 1
    assert dict(harness.calls) == expected_counts
    assert result.manifest.status == "completed"
    assert "matches.jsonl" in result.manifest.artifacts
    assert json.loads(journal_path.read_text())["state"] == "phase_committed"
    assert len(list((store.root / "published" / "chemotype").glob("matches.jsonl"))) == 1
    with Ledger(store.root / "evidence" / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == before_rows


def test_post_assessment_publication_crash_replays_bytes_without_second_assessment(tmp_path, monkeypatch):
    harness = RunnerHarness(tmp_path, monkeypatch)
    original = Supervisor.mark_assessment_published
    injected = {"value": True}

    def crash_before_assessment_registration(self, artifacts, **kwargs):
        if injected["value"]:
            injected["value"] = False
            raise RuntimeError("assessment artifacts copied before manifest gate")
        return original(self, artifacts, **kwargs)

    monkeypatch.setattr(Supervisor, "mark_assessment_published", crash_before_assessment_registration)
    with pytest.raises(RuntimeError, match="before manifest gate"):
        harness.run()
    monkeypatch.setattr(Supervisor, "mark_assessment_published", original)
    first_bytes = (
        (harness.root / harness.run_id / "outputs" / "hit_triage_report.csv").read_bytes(),
        (harness.root / harness.run_id / "outputs" / "hit_triage_dossier.md").read_bytes(),
    )
    result = harness.run(resume=True)
    assert result.manifest.status == "completed"
    assert len([c for c in result.manifest.child_runs if c.phase == "assessment"]) == 1
    assert first_bytes == (
        result.csv_path.read_bytes(), result.dossier_path.read_bytes(),
    )
    # A fully completed resume is also a no-op for every worker counter.
    counts = dict(harness.calls)
    again = harness.run(resume=True)
    assert dict(harness.calls) == counts
    assert again.manifest.logical_fingerprint == result.manifest.logical_fingerprint


def _feedback_setup(harness):
    from bromodomain_triage.bioactivity.store import compile_store

    a = target()
    b = target("P12346")
    # Compile one real inactive cache record for B. A remains unproven; B has a
    # legally empty, manifest-authenticated active-evidence result.
    _seed, _scope, acquired, _records = _replacement_bioactivity_setup(
        harness.root.parent / "feedback-cache-source",
    )
    inactive = dict(acquired.candidates[0])
    inactive.update({
        "target_accession": "P12346", "source_record_id": "feedback-inactive-B",
        "classification": "inactive", "ledger_status": "written",
    })
    cache = harness.root.parent / "feedback-chembl-cache"
    assert compile_store([inactive], cache) == 1
    harness.real_cached_bioactivity = True
    harness.paths = replace(harness.paths, chembl_dir=cache)
    harness.spec = replace(harness.spec, inputs={
        **harness.spec.inputs, "chembl_dir": hash_input_path(cache),
    })
    support = ChemotypeSupport(
        chemotype_id="chemotype-public-1", chemotype_version="chemotypes-v1",
        motif_library_version="motifs-v1", target_domain_id=a.target_domain_id,
        support_rows=(content_key({
            "evidence_type": "structural_pose", "provenance_kind": "pdb_id",
            "provenance_ref": "PUB1/LIG/A", "compound_id": "C",
            "target_domain_id": a.target_domain_id,
        }),),
    )
    harness.claims = (support,)


def test_feedback_executes_once_and_evidence_change_drives_versioned_rerun(
    tmp_path, monkeypatch, make_row,
):
    groups = DomainGroupMap(
        version="feedback-groups-v1", curation_ref="curated:feedback-test",
        groups={
            "A": (target().target_domain_id,),
            "B": (target("P12346").target_domain_id,),
        },
    )
    targets = TargetScope(scope_id="all-targets", targets=(target(), target("P12346")))
    harness = RunnerHarness(
        tmp_path, monkeypatch, run_id="feedback-rerun", groups=groups,
        target_scope=targets, requery_cap=1, inference_rerun_cap=1,
    )
    _feedback_setup(harness)
    requests = []

    def acquisition(request: RequeryRequest, _context):
        requests.append(request)
        return CandidateBatch(
            batch_id="targeted-test", tool="targeted-requery-acquisition",
            source=request.source, target_scope=request.target_scope,
            candidates=({"synthetic": "public-candidate"},),
            coverage=(CoverageRecord(
                coverage_id="targeted-coverage", source=request.source,
                target_scope=request.target_scope, domain_group=request.domain_group,
                status="completed", coverage_proof=None, record_count=1,
            ),),
            status="completed", retrieval_provenance={"deterministic": True},
            licences={request.source: "test-public"},
        )

    harness.driver = acquisition
    original_candidate = CurationWriteCoordinator.publish_candidate

    def append_targeted(self, batch, *, child_run_id, journal):
        if batch.tool == "targeted-requery-acquisition":
            return self.publish_rows(
                [make_row()], child_run_id=child_run_id, journal=journal, operation="append",
            )
        return original_candidate(self, batch, child_run_id=child_run_id, journal=journal)

    monkeypatch.setattr(CurationWriteCoordinator, "publish_candidate", append_targeted)
    original_rerun = FeedbackController.begin_inference_rerun
    injected = {"value": True}

    def crash_before_first_rerun(self, **kwargs):
        if injected["value"] and kwargs.get("evidence_changed"):
            injected["value"] = False
            raise RuntimeError("evidence committed before rerun reservation")
        return original_rerun(self, **kwargs)

    monkeypatch.setattr(FeedbackController, "begin_inference_rerun", crash_before_first_rerun)
    with pytest.raises(RuntimeError, match="before rerun reservation"):
        harness.run()
    monkeypatch.setattr(FeedbackController, "begin_inference_rerun", original_rerun)
    initial_counts = dict(harness.calls)
    result = harness.run(resume=True)
    assert len(requests) == 1
    assert requests[0].domain_group == "B"
    assert requests[0].target_scope.targets == (target("P12346"),)
    proven_empty = [
        record for record in result.manifest.coverage
        if record.domain_group == "B" and record.status == "completed_empty"
    ]
    assert proven_empty and all(record.coverage_proof for record in proven_empty)
    assert harness.calls["chemotype"] == initial_counts["chemotype"] + 1
    assert result.manifest.requery_used == result.manifest.inference_reruns_used == 1
    assert result.manifest.feedback_terminal
    assert result.manifest.processed_requery_keys == (requests[0].deduplication_key,)
    assert any(name.startswith("inference-rerun-1/") for name in result.manifest.artifacts)
    assert json.loads((harness.root / harness.run_id / "evaluation.json").read_text())["passed"]


def test_uncertain_targeted_driver_is_never_retried(tmp_path, monkeypatch):
    groups = DomainGroupMap(
        version="feedback-groups-v1", curation_ref="curated:feedback-test",
        groups={"A": (target().target_domain_id,), "B": (target("P12346").target_domain_id,)},
    )
    targets = TargetScope(scope_id="all-targets", targets=(target(), target("P12346")))
    harness = RunnerHarness(
        tmp_path, monkeypatch, run_id="uncertain-driver", groups=groups,
        target_scope=targets, requery_cap=1, inference_rerun_cap=1,
    )
    _feedback_setup(harness)
    calls = []

    def fail_driver(request, _context):
        calls.append(request.deduplication_key)
        raise RuntimeError("source outcome uncertain")

    harness.driver = fail_driver
    with pytest.raises(AuthorizationError):
        harness.run()
    with pytest.raises(ResumeError, match="failed acquisition child|uncertain"):
        harness.store(), harness.run(resume=True)
    assert len(calls) == 1
    assert harness.store().manifest.requery_used == 1


def test_private_feedback_is_refused_in_planning_before_driver(tmp_path, monkeypatch):
    groups = DomainGroupMap(
        version="feedback-groups-v1", curation_ref="curated:feedback-test",
        groups={"A": (target().target_domain_id,), "B": (target("P12346").target_domain_id,)},
    )
    targets = TargetScope(scope_id="all-targets", targets=(target(), target("P12346")))
    harness = RunnerHarness(
        tmp_path, monkeypatch, run_id="private-plan", groups=groups, target_scope=targets,
        query_scope=QueryScope(scope_id="private", universe_id="unpublished", public=False),
        requery_cap=1, inference_rerun_cap=1,
    )
    _feedback_setup(harness)
    harness.driver = lambda *_args: pytest.fail("private request reached acquisition")
    result = harness.run()
    assert result.manifest.requery_used == 0
    assert any(
        note.get("reason") == "nonpublic_query_scope_requires_explicit_egress_authorization"
        for note in result.manifest.feedback_notes
    )


def test_completed_assessment_cannot_be_rebound_to_another_snapshot(tmp_path, monkeypatch):
    harness = RunnerHarness(tmp_path, monkeypatch, run_id="assessment-lineage")
    completed = harness.run()
    store = harness.store()
    supervisor = SimpleNamespace(store=store, manifest=store.manifest)
    snapshot = runner._snapshot_from_sidecar(store.root / "snapshots" / "final.sqlite")
    input_paths = {
        **harness.paths.as_dict(),
        "domain_group_map": store.root / "inputs" / "domain_group_map.json",
        **runner._assessment_artifact_paths(store, iteration=0),
    }
    reconstructed = runner._resume_assessment_result(supervisor, snapshot, input_paths)
    assert reconstructed is not None
    assert reconstructed.snapshot_id == snapshot.snapshot_id
    assert completed.manifest.final_snapshot_id == snapshot.snapshot_id
    other_snapshot = replace(
        snapshot, snapshot_id="", motif_library_version="another-final-pass-v1",
    )
    with pytest.raises(ResumeError, match="different final snapshot"):
        runner._resume_assessment_result(supervisor, other_snapshot, input_paths)


def test_support_claims_come_directly_from_a_populated_match_artifact(tmp_path):
    source = Path("data/chemotypes") / f"matches_{runner.FIXTURE_UNIVERSE_ID}.jsonl"
    with source.open(encoding="utf-8") as handle:
        populated = tmp_path / "populated-matches.jsonl"
        populated.write_text(handle.readline(), encoding="utf-8")
    claims = runner._support_claims_from_matches(
        populated, motif_library_version="motifs-v1",
    )
    assert claims
    assert claims == runner._support_claims_from_matches(
        populated, motif_library_version="motifs-v1",
    )
    assert all(claim.support_rows for claim in claims)
    assert all(claim.motif_library_version == "motifs-v1" for claim in claims)
    assert all(
        {"evidence_type", "provenance_kind", "provenance_ref", "compound_id"}.issubset(row)
        for claim in claims for row in claim.support_rows
    )


def test_only_orchestration_accepts_an_empty_match_artifact(tmp_path):
    empty = tmp_path / "matches.jsonl"
    empty.write_bytes(b"")
    assert runner._load_match_rows_for_orchestration(empty) == {}
    assert runner._support_claims_from_matches(
        empty, motif_library_version="motifs-v1",
    ) == ()
    with pytest.raises(ValueError, match="match artefact is empty"):
        runner.load_match_rows(empty)


@pytest.mark.parametrize("payload", [
    "{",
    json.dumps({
        "compound_id": "C", "library_version": "2", "census_date": "2026-10-31",
        "census_fingerprint": "f", "motifs": [{"motif_id": "m"}],
        "sets": {"chembl": {"containment": {"hits": [{"associations": [{
            "target_domain_id": "P12345:1-4", "evidence_refs": [None],
        }]}]}}},
    }) + "\n",
])
def test_support_claims_reject_malformed_match_artifacts(tmp_path, payload):
    path = tmp_path / "malformed-matches.jsonl"
    path.write_text(payload)
    with pytest.raises(ValueError):
        runner._support_claims_from_matches(path, motif_library_version="motifs-v1")


@pytest.mark.parametrize("payload", ["[]", "1", '"journal"', "{"])
def test_malformed_journal_json_has_typed_resume_errors(tmp_path, payload):
    from bromodomain_triage.orchestration.publication import PhaseJournal

    path = tmp_path / "journal.json"
    path.write_text(payload)
    with pytest.raises((PublicationError, ResumeError)):
        PhaseJournal(path, phase_id="typed-journal")
    with pytest.raises(ResumeError):
        runner._journal_documents(tmp_path)


def test_completed_resume_revalidates_evaluation_artifacts_lineage_and_ledger(
    tmp_path, monkeypatch, make_row,
):
    harness = RunnerHarness(tmp_path, monkeypatch, run_id="completed-strict-resume")
    completed = harness.run()
    store = harness.store()
    worker_counts = dict(harness.calls)
    output_bytes = (completed.csv_path.read_bytes(), completed.dossier_path.read_bytes())

    evaluation_path = store.root / "evaluation.json"
    evaluation_bytes = evaluation_path.read_bytes()
    evaluation_path.write_text('{"passed":false}\n')
    with pytest.raises(ResumeError, match="evaluation differs"):
        harness.run(resume=True)
    evaluation_path.write_bytes(evaluation_bytes)

    assessment = next(
        child for child in store.manifest.child_runs if child.phase == "assessment"
    )
    staged = store.root / "workers" / "assessment" / assessment.child_run_id / "hit_triage_dossier.md"
    staged_bytes = staged.read_bytes()
    staged.write_bytes(staged_bytes + b"tampered\n")
    with pytest.raises(ResumeError, match="staged assessment output"):
        harness.run(resume=True)
    staged.write_bytes(staged_bytes)

    published = store.root / "published" / "final-report" / "hit_triage_dossier.md"
    published_bytes = published.read_bytes()
    published.write_bytes(published_bytes + b"tampered\n")
    with pytest.raises(ResumeError, match="manifest artifact.*missing or tampered"):
        harness.run(resume=True)
    published.write_bytes(published_bytes)

    store.update_manifest(final_snapshot_id="0" * 64)
    with pytest.raises(ResumeError, match="final snapshot differs"):
        harness.run(resume=True)
    harness.store().update_manifest(final_snapshot_id=completed.manifest.final_snapshot_id)

    # Another genuine snapshot ID is not interchangeable with the authenticated
    # inference sidecar, even though its syntax and identity digest are valid.
    assert completed.manifest.inference_snapshot_id != completed.manifest.final_snapshot_id
    harness.store().update_manifest(
        inference_snapshot_id=completed.manifest.final_snapshot_id,
    )
    with pytest.raises(ResumeError, match="inference snapshot differs"):
        harness.run(resume=True)
    harness.store().update_manifest(
        inference_snapshot_id=completed.manifest.inference_snapshot_id,
    )

    # A valid completed resume remains a no-op after every prior state is restored.
    resumed = harness.run(resume=True)
    assert dict(harness.calls) == worker_counts
    assert (resumed.csv_path.read_bytes(), resumed.dossier_path.read_bytes()) == output_bytes

    with Ledger(resumed.ledger_path) as ledger:
        ledger.append([make_row(provenance_ref="unexplained-post-completion-drift")])
    with pytest.raises(ResumeError, match="ledger fingerprint suffix"):
        harness.run(resume=True)
    assert dict(harness.calls) == worker_counts
    assert (resumed.csv_path.read_bytes(), resumed.dossier_path.read_bytes()) == output_bytes


def test_existing_snapshot_must_match_current_ledger_rows(tmp_path, ledger, make_row):
    ledger.append([make_row()])
    immutable = tmp_path / "seed.json"
    immutable.write_text('{"seed":"v1"}\n')
    input_paths = {"seed": immutable}
    input_versions = {"seed": "seed-v1"}
    run_spec = spec()
    database = tmp_path / "inference.sqlite"

    snapshot = runner._materialize_or_verify(
        ledger._path, database, input_paths, input_versions, run_spec,
    )
    assert runner._materialize_or_verify(
        ledger._path, database, input_paths, input_versions, run_spec,
    ) == snapshot

    # The existing database and sidecar remain intact, but a committed ledger
    # suffix makes their scientific rows stale and therefore unsafe to reuse.
    ledger.append([make_row(provenance_ref="10.1000/stale-snapshot")])
    with pytest.raises(ResumeError, match="current ledger rows"):
        runner._materialize_or_verify(
            ledger._path, database, input_paths, input_versions, run_spec,
        )
    assert runner._snapshot_from_sidecar(database) == snapshot


def test_real_bioactivity_conflict_requires_supervised_decision_then_resumes(
    tmp_path, monkeypatch,
):
    seed = make_bioactivity_seed()
    scope = target_scope_from_seed(seed, accessions={"O60885"})
    acquired = bioactivity_target_candidates(
        "chembl", "O60885", seed=seed, target_scope=scope,
        staging_dir=tmp_path / "mining", sleep=lambda _seconds: None,
        request=fake_request, retrieval_date="2026-10-31",
        retrieved_at="2026-10-31T00:00:00+00:00",
    )
    first = dict(acquired.candidates[0])
    first.update({
        "assay_description": "BRD4-BD1 curated assay", "source_record_id": "fixture-active",
        "classification": "active", "normalised_pactivity": 8.0,
        "reported_value": "10", "reported_relation": "=", "reported_units": "nM",
        "rejection_reason": None, "ledger_status": "written",
    })
    second = dict(first)
    second.update({
        "source_record_id": "fixture-inactive", "classification": "inactive",
        "normalised_pactivity": 5.0, "reported_value": "10000",
    })
    harness = RunnerHarness(tmp_path, monkeypatch, run_id="curated-conflict")
    harness.seed = seed

    def conflicting_bioactivity(source, target_scope, **_kwargs):
        assert source == "chembl"
        return replace(
            acquired, tool="cached-bioactivity-acquisition", target_scope=target_scope,
            candidates=(first, second), content_fingerprint="",
        )

    harness.custom_bioactivity = conflicting_bioactivity
    original_checkpoint = runner._checkpoint
    injected = {"value": True}

    def stop_after_curation(*args, **kwargs):
        outcome = original_checkpoint(*args, **kwargs)
        if injected["value"] and kwargs["phase"] == "acquisition_curation":
            injected["value"] = False
            raise RuntimeError("stop with acquired conflict before inference")
        return outcome

    monkeypatch.setattr(runner, "_checkpoint", stop_after_curation)
    with pytest.raises(RuntimeError, match="acquired conflict"):
        harness.run()
    monkeypatch.setattr(runner, "_checkpoint", original_checkpoint)

    store = harness.store()
    with Ledger(store.root / "evidence" / "ledger.sqlite") as evidence:
        current = evidence.query()
        history = {row["id"]: row for row in evidence.query(include_superseded=True)}
    assert len(current) == 2
    (conflict,) = store.manifest.conflict_records
    assert conflict.status == "ambiguous_context"
    assert set(conflict.participant_row_ids) == set(history)
    winner_id = conflict.participant_row_ids[0]
    decision = CuratorDecision(
        decision_id="decision-production-conflict", decision_run_id="curator-reviewed-run",
        policy_version=store.spec.conflict_policy, winner_row_id=winner_id,
        participant_row_ids=conflict.participant_row_ids,
        participant_content_keys=conflict.participant_content_keys,
        curator_identity="curator@example.test", decided_at="2026-11-12T00:00:00+00:00",
        rationale="the curated source record and common assay trace support this observation",
        experimental_context_fingerprint="production-fixture-assay-context",
    )
    coordinator = CurationWriteCoordinator(
        store.root / "evidence" / "ledger.sqlite",
        store.root / "evidence" / "compounds.sqlite",
        seed=seed, conflict_policy=store.spec.conflict_policy,
    )
    registry = ToolRegistry.load(worker_cap=store.spec.worker_cap)
    supervisor = Supervisor(
        store.spec, registry, {"curation_write": coordinator.adapter}, store=store,
    )
    outcome = supervisor.run_phase("curation", [Invocation(
        "curation-write-coordinator", {
            "kind": "decision", "decision": decision,
            "journal_path": str(store.root / "journals" / "decisions" / "production-conflict.json"),
        },
    )])
    outcome.require_success()
    with Ledger(store.root / "evidence" / "ledger.sqlite") as evidence:
        after = {row["id"]: row for row in evidence.query(include_superseded=True)}
        assert len(evidence.query()) == 1
    (new_id,) = set(after).difference(history)
    assert all(after[row_id]["superseded_by"] == new_id for row_id in history)
    decision_write = next(
        write for write in store.manifest.writes if write.row_id == new_id
    )
    assert decision_write.operation == "decision_winner"
    assert len(decision_write.supersession_lineage) == 2
    assert store.manifest.conflict_decisions == (decision.decision_id,)
    assert store.manifest.conflict_records[0].status == "resolved"

    result = harness.run(resume=True)
    assert result.manifest.status == "completed"
    assert result.manifest.conflict_decisions == (decision.decision_id,)
    assert result.manifest.conflict_records[0].status == "resolved"
    with Ledger(store.root / "snapshots" / "final.sqlite") as snapshot_ledger:
        assert len(snapshot_ledger.query()) == 1
        assert snapshot_ledger.query()[0]["id"] == new_id
    assert json.loads((store.root / "evaluation.json").read_text())["passed"]
