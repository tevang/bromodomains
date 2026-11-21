from __future__ import annotations

import json
import sqlite3
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest

from bromodomain_triage.orchestration.runner import CanonicalInputPaths
from bromodomain_triage.orchestration.persistence import ledger_state_fingerprint
from bromodomain_triage.orchestration.publication import CurationWriteCoordinator, PhaseJournal
from bromodomain_triage.ingest import BatchAlreadyIngestedError, prepare_screen_batch
from bromodomain_triage.targets import load_seed
from bromodomain_triage.triage.strength import load_disclosed_hit_batch
from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.validation import execution
from bromodomain_triage.validation.execution import (
    FIVE_R4Z_SELECTOR,
    CanonicalValidationRun,
    HoldoutError,
    _sqlite_backup,
    _safe_output_path,
    assert_holdout_leakage_free,
    execute_canonical_stage,
    failed_execution_lineage,
    prepare_holdout,
    resolve_selected_row,
)
from tests.test_orchestration_contracts import spec

SHA = "a" * 64
TOOLS = (
    "cached-structure-acquisition", "cached-bioactivity-acquisition",
    "cached-observation-acquisition", "cached-auxiliary-acquisition",
    "chemotype-inference", "homology-inference", "promiscuity-inference", "triage-assessor",
)
PHASES = ("acquisition", "curation", "inference", "feedback", "assessment")


def _fake_result(kwargs, *, worker_status="completed", final_snapshot_id=SHA):
    csv_path = Path(kwargs["csv_path"])
    dossier_path = Path(kwargs["dossier_path"])
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    csv_path.write_text("stable,csv\n", encoding="utf-8")
    dossier_path.write_text("stable dossier\n", encoding="utf-8")
    manifest = SimpleNamespace(
        status="completed",
        child_runs=tuple(SimpleNamespace(tool=tool, status=worker_status) for tool in TOOLS),
        completed_phases=PHASES,
        artifacts={},
        final_snapshot_id=final_snapshot_id,
    )
    return SimpleNamespace(
        manifest=manifest, final_snapshot_id=final_snapshot_id,
        csv_path=csv_path, dossier_path=dossier_path, report=SimpleNamespace(claim_refs={}),
        ledger_path=csv_path.parent / "ledger.sqlite", registry_path=csv_path.parent / "registry.sqlite",
    )


def test_canonical_execution_spy_pins_offline_no_feedback_policy_and_full_lineage(tmp_path, monkeypatch):
    calls = {}

    def fake_make_spec(paths, **kwargs):
        calls["paths"] = paths
        calls["make"] = kwargs
        return spec(run_id=kwargs["run_id"], **{key: value for key, value in kwargs.items() if key != "run_id"})

    def fake_runner(run_spec, paths, **kwargs):
        calls["run_spec"] = run_spec
        calls["run_paths"] = paths
        calls["run"] = kwargs
        return _fake_result(kwargs)

    monkeypatch.setattr(execution, "make_canonical_spec", fake_make_spec)
    paths = CanonicalInputPaths()
    completed = execute_canonical_stage(
        "baseline", paths, run_parent=tmp_path / "run", output_root=tmp_path / "output",
        run_id="unit-baseline", runner=fake_runner,
    )
    assert calls["paths"] is paths and calls["run_paths"] is paths
    assert calls["make"] == {
        "worker_cap": 2, "requery_cap": 0, "inference_rerun_cap": 0,
        "allow_external_egress": False, "run_id": "unit-baseline",
    }
    assert calls["run_spec"].worker_cap == 2
    assert calls["run_spec"].requery_cap == 0
    assert calls["run_spec"].inference_rerun_cap == 0
    assert calls["run_spec"].allow_external_egress is False
    assert completed.lineage.status == "completed"
    assert set(completed.lineage.completed_phases) == set(PHASES) | {"citation_resolution"}
    assert completed.lineage.artifact_hashes["validation_report.csv"]
    assert completed.lineage.artifact_hashes["validation_dossier.md"]
    assert "allow_exact_inhouse_replay" not in calls["run"]

    execute_canonical_stage(
        "holdout", paths, run_parent=tmp_path / "run", output_root=tmp_path / "holdout-output",
        run_id="unit-holdout", runner=fake_runner, allow_exact_inhouse_replay=True,
    )
    assert calls["run"]["allow_exact_inhouse_replay"] is True


def test_incomplete_worker_lineage_fails_instead_of_becoming_a_completed_stage(tmp_path):
    def fake_runner(_run_spec, _paths, **kwargs):
        return _fake_result(kwargs, worker_status="failed")

    with pytest.raises(HoldoutError, match="lacks completed canonical workers"):
        execute_canonical_stage(
            "holdout", CanonicalInputPaths(), run_parent=tmp_path / "run",
            output_root=tmp_path / "output", run_id="unit-holdout", runner=fake_runner,
        )


def test_execution_failure_records_safe_stage_reason_not_a_scientific_outcome():
    lineage = failed_execution_lineage(
        "holdout", input_hashes={"inputs.json": SHA},
        error=RuntimeError("/private/path/secret coordinates"),
    )
    assert lineage.status == "failed"
    assert lineage.failure_reason == "holdout_execution_failed:RuntimeError"
    assert "/private" not in lineage.canonical_json()


def test_output_guard_rejects_escape_and_committed_deliverable_destinations(tmp_path):
    forbidden = tmp_path / "data" / "triage" / "hit_triage_report.csv"
    with pytest.raises(HoldoutError, match="committed eight-hit deliverable"):
        _safe_output_path(forbidden, tmp_path, forbidden)
    with pytest.raises(HoldoutError, match="escapes its designated output root"):
        _safe_output_path(tmp_path.parent / "outside.csv", tmp_path, forbidden)


def test_unsupported_censor_adapter_fails_before_copying_any_inputs(tmp_path):
    baseline = CanonicalValidationRun(
        stage="baseline", result=SimpleNamespace(), lineage=SimpleNamespace(status="completed"),
        paths=CanonicalInputPaths(), run_root=tmp_path / "baseline", input_root=tmp_path,
    )
    unsupported = replace(FIVE_R4Z_SELECTOR, adapter_id="unsupported-adapter")
    with pytest.raises(HoldoutError, match="no explicit source/censor adapter"):
        prepare_holdout(baseline, private_root=tmp_path / "private", selector=unsupported)
    assert not (tmp_path / "private").exists()


def test_private_exact_inhouse_replay_is_no_write_and_conflicts_still_refuse(tmp_path):
    paths = CanonicalInputPaths()
    seed = load_seed(paths.seed)
    prepared = prepare_screen_batch(load_disclosed_hit_batch(paths.screen_extract), seed)
    coordinator = CurationWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "compounds.sqlite", seed=seed,
    )

    def publish(batch, name, *, allow_exact_replay=False):
        return coordinator.publish_prepared_inhouse(
            batch, child_run_id=f"child-{name}",
            journal=PhaseJournal(tmp_path / f"{name}.json", phase_id=name),
            allow_exact_replay=allow_exact_replay,
        )

    first = publish(prepared, "first")
    assert first.appended == len(prepared.rows) == 10
    with Ledger(coordinator.ledger_path) as ledger:
        before = ledger_state_fingerprint(ledger)
        before_count = len(ledger.query(include_superseded=True))
    replayed = publish(prepared, "replay", allow_exact_replay=True)
    assert replayed.appended == 0 and replayed.skipped == 10 and replayed.writes == ()
    assert replayed.zero_rows and replayed.phase_committed
    with Ledger(coordinator.ledger_path) as ledger:
        assert ledger_state_fingerprint(ledger) == before
        assert len(ledger.query(include_superseded=True)) == before_count

    with pytest.raises(BatchAlreadyIngestedError):
        publish(prepared, "default-refusal")
    observation, rows = prepared.observations[0]
    conflicting = replace(
        prepared,
        observations=(
            (observation, ({**rows[0], "outcome": "inactive"}, *rows[1:])),
            *prepared.observations[1:],
        ),
    )
    with pytest.raises(BatchAlreadyIngestedError):
        publish(conflicting, "conflict-refusal", allow_exact_replay=True)
    with Ledger(coordinator.ledger_path) as ledger:
        assert ledger_state_fingerprint(ledger) == before
        assert len(ledger.query(include_superseded=True)) == before_count


def test_selector_rejects_missing_and_superseded_only_matches(tmp_path, make_row):
    path = tmp_path / "selector.sqlite"
    init_db(path)
    target = "Q9Y243:981-1108"
    selector = replace(
        FIVE_R4Z_SELECTOR, evidence_type="direct_measurement",
        provenance_kind="internal_plate_well", provenance_ref="plate7:F11",
        target_domain_id=target, compound_id="BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    )
    row = make_row(
        target_domain_id=target, target_sequence="A" * 128, measured_on=target,
        compound_id=selector.compound_id,
    )
    with Ledger(path) as ledger:
        with pytest.raises(HoldoutError, match="found 0"):
            resolve_selected_row(path, selector)
        (old_id,) = ledger.append([row])
        assert len(resolve_selected_row(path, selector)) > 0
        ledger.supersede(
            old_id, make_row(
                target_domain_id=target, target_sequence="A" * 128, measured_on=target,
                compound_id="RYYVLZVUVIJVGH-UHFFFAOYSA-N",
            ), allow_key_change=True,
        )
        assert any(
            all(item.get(key) == value for key, value in selector.as_dict().items())
            for item in ledger.query(include_superseded=True)
        )
    with pytest.raises(HoldoutError, match="found 0"):
        resolve_selected_row(path, selector)


def test_selector_rejects_ambiguous_current_matches(tmp_path, make_row):
    path = tmp_path / "ambiguous.sqlite"
    init_db(path)
    target = "Q9Y243:981-1108"
    selector = replace(
        FIVE_R4Z_SELECTOR, evidence_type="direct_measurement",
        provenance_kind="internal_plate_well", provenance_ref="plate7:F11",
        target_domain_id=target, compound_id="BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    )
    row = make_row(
        target_domain_id=target, target_sequence="A" * 128, measured_on=target,
        compound_id=selector.compound_id,
    )
    with Ledger(path) as ledger:
        ledger.append([row, dict(row)])
    with pytest.raises(HoldoutError, match="found 2"):
        resolve_selected_row(path, selector)


def test_sqlite_backup_is_consistent_and_private_copy_mutation_does_not_change_source(tmp_path):
    source = tmp_path / "source.sqlite"
    connection = sqlite3.connect(source)
    connection.execute("PRAGMA journal_mode=WAL")
    connection.execute("CREATE TABLE evidence_row (id TEXT PRIMARY KEY, value TEXT)")
    connection.execute("INSERT INTO evidence_row VALUES ('stable-row', 'selected')")
    connection.commit()
    destination = tmp_path / "private" / "copy.sqlite"
    _sqlite_backup(source, destination)
    connection.close()
    with sqlite3.connect(destination) as private:
        assert private.execute("SELECT * FROM evidence_row").fetchall() == [("stable-row", "selected")]
        private.execute("DELETE FROM evidence_row WHERE id = 'stable-row'")
        private.commit()
    with sqlite3.connect(source) as original:
        assert original.execute("SELECT * FROM evidence_row").fetchall() == [("stable-row", "selected")]


def test_stale_selected_row_in_regenerated_artifact_fails_leakage_gate(tmp_path, monkeypatch):
    run_root = tmp_path / "run" / "holdout"
    snapshots = run_root / "snapshots"
    published = run_root / "published" / "chemotype"
    snapshots.mkdir(parents=True)
    published.mkdir(parents=True)
    (snapshots / "final.sqlite").write_bytes(b"private-test-snapshot")
    match_path = published / "matches.jsonl"
    match_path.write_text("{}\n", encoding="utf-8")
    result = SimpleNamespace(report=SimpleNamespace(claim_refs={}))
    lineage = SimpleNamespace(status="completed")
    completed = CanonicalValidationRun(
        stage="holdout", result=result, lineage=lineage,
        paths=CanonicalInputPaths(), run_root=run_root, input_root=tmp_path,
    )
    preparation = SimpleNamespace(selector=FIVE_R4Z_SELECTOR, ledger_path=tmp_path / "holdout.sqlite")
    monkeypatch.setattr(execution, "assert_source_closure_censored", lambda _preparation: None)
    checked = []
    monkeypatch.setattr(execution, "assert_selected_absent", lambda _preparation, paths: checked.append(paths))
    assert_holdout_leakage_free(completed, preparation)
    assert checked and snapshots / "final.sqlite" in checked[0]

    match_path.write_text(json.dumps(FIVE_R4Z_SELECTOR.as_dict()) + "\n", encoding="utf-8")
    with pytest.raises(HoldoutError, match="selected evidence survived in regenerated artifact"):
        assert_holdout_leakage_free(completed, preparation)
