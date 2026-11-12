"""Real snapshot-bound inference adapters and post-barrier publication."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemotypes import census as census_module
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, load_library
from bromodomain_triage.chemotypes.matches import FIXTURE_UNIVERSE_ID, replay_stores_into_ledger
from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.orchestration.errors import PublicationError, ResumeError, SnapshotError
from bromodomain_triage.orchestration.inference import (
    chemotype_inference,
    homology_inference,
    promiscuity_inference,
)
from bromodomain_triage.orchestration.publication import (
    CurationWriteCoordinator,
    PhaseJournal,
    atomic_artifact_writer,
)
from bromodomain_triage.orchestration.snapshot import materialize_snapshot
from bromodomain_triage.orchestration.persistence import RunStore
from bromodomain_triage.orchestration.registry import ToolRegistry
from bromodomain_triage.orchestration.runner import (
    _resume_inference_results, _verify_snapshot_ledger_suffix,
)
from bromodomain_triage.orchestration.supervisor import Invocation, Supervisor, WorkerContext
from bromodomain_triage.promiscuity.observations import (
    DEFAULT_EXACT_LOOKUP_PATH,
    DEFAULT_OBSERVATION_PATH,
)
from bromodomain_triage.targets import load_seed
from tests.test_chemotypes_matches import (
    _write_fixture_chembl,
    _write_fixture_csv,
    _write_fixture_structures,
)


def _context(root: Path, name: str, payload):
    staging = root / name
    staging.mkdir(parents=True)
    return WorkerContext(
        run_id="inference-fixture", child_run_id=name, phase="inference",
        attempt=1, staging_dir=staging, snapshot_input=payload,
    )


def _snapshot(ledger_path: Path, destination: Path, inputs: dict[str, Path]):
    return materialize_snapshot(
        ledger_path, destination, input_paths=inputs,
        input_versions={name: f"{name}-v1" for name in inputs},
        motif_library_version=load_library(LIBRARY_PATH).version,
    )


def test_real_inference_workers_share_snapshot_and_refuse_cross_pass_inputs(tmp_path):
    structure_store = _write_fixture_structures(tmp_path)
    chembl_dir = _write_fixture_chembl(tmp_path)
    query_structures = _write_fixture_csv(tmp_path)
    ledger_path = tmp_path / "ledger.sqlite"
    registry_path = tmp_path / "registry.sqlite"
    init_db(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        replay_stores_into_ledger(
            ledger, registry, structure_store_path=structure_store,
            chembl_dir=chembl_dir, seed_path=census_module.DEFAULT_SEED_PATH,
        )
        evidence_before = ledger.query(include_superseded=True)

    homology_dir = tmp_path / "committed-homology"
    shutil.copytree("data/homology", homology_dir)
    inputs = {
        "structure_store": structure_store,
        "chembl_dir": chembl_dir,
        "seed": census_module.DEFAULT_SEED_PATH,
        "library": LIBRARY_PATH,
        "census": census_module.CENSUS_PATH,
        "query_structures": query_structures,
        "observations": DEFAULT_OBSERVATION_PATH,
        "exact_lookup": DEFAULT_EXACT_LOOKUP_PATH,
        "homology_dir": homology_dir,
    }
    snapshot = _snapshot(ledger_path, tmp_path / "snapshot.sqlite", inputs)
    payload = {
        "snapshot": snapshot, "snapshot_id": snapshot.snapshot_id,
        "input_paths": inputs, "universe_id": "mini-inference-v1",
    }
    contexts = {name: _context(tmp_path, name, payload) for name in (
        "chemotype", "homology", "promiscuity",
    )}
    chemotype = chemotype_inference(payload, contexts["chemotype"])
    homology = homology_inference(payload, contexts["homology"])
    promiscuity = promiscuity_inference(payload, contexts["promiscuity"])

    assert {result.snapshot_id for result in (chemotype, homology, promiscuity)} == {
        snapshot.snapshot_id,
    }
    assert chemotype.status == homology.status == promiscuity.status == "completed"
    match_path = Path(chemotype.artifacts["public"][0])
    assert len(match_path.read_text().splitlines()) == 2
    assert json.loads(Path(promiscuity.artifacts["public"][0]).read_text())["snapshot_id"] == snapshot.snapshot_id
    with Ledger(ledger_path) as ledger:
        assert ledger.query(include_superseded=True) == evidence_before

    wrong_payload = {**payload, "snapshot_id": "0" * 64}
    with pytest.raises(SnapshotError, match="contradicts"):
        chemotype_inference(wrong_payload, _context(tmp_path, "wrong-snapshot", wrong_payload))

    staged_inputs = dict(inputs)
    staged_homology = tmp_path / "staging" / "homology"
    shutil.copytree(homology_dir, staged_homology)
    staged_inputs["homology_dir"] = staged_homology
    staged_payload = {**payload, "input_paths": staged_inputs}
    with pytest.raises(SnapshotError, match="same-pass staged output"):
        homology_inference(staged_payload, _context(tmp_path, "staged-input", staged_payload))


def test_homology_measurement_inference_and_artifact_failure_resume(tmp_path, make_row):
    from bromodomain_triage.homology.artefacts import read_jsonl, validate_transfer_record

    transfer = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    source_target = transfer["source_target"]
    ledger_path = tmp_path / "ledger.sqlite"
    init_db(ledger_path)
    with Ledger(ledger_path) as ledger:
        (source_id,) = ledger.append([make_row(
            target_domain_id=source_target["target_domain_id"],
            target_sequence=source_target["domain_sequence"],
            measured_on=source_target["target_domain_id"],
            provenance_ref="public-homology-source-1",
        )])
        direct_before = ledger.query({"id": source_id})[0]

    inputs = {"homology_dir": Path("data/homology").resolve()}
    snapshot = _snapshot(ledger_path, tmp_path / "snapshot.sqlite", inputs)
    payload = {
        "snapshot": snapshot, "snapshot_id": snapshot.snapshot_id,
        "input_paths": inputs,
    }
    result = homology_inference(payload, _context(tmp_path, "homology-real", payload))
    assert result.status == "completed"
    assert len(result.rows) == 1
    assert {row["evidence_type"] for row in result.rows} == {"inferred_by_homology"}

    coordinator = CurationWriteCoordinator(
        ledger_path, tmp_path / "registry.sqlite", seed=load_seed(),
    )
    journal_root = tmp_path / "journals"
    journal = PhaseJournal(journal_root / "homology-journal.json", phase_id="homology-publication")
    blocked = tmp_path / "published-homology"
    blocked.write_text("destination is not a directory")
    with pytest.raises(PublicationError):
        coordinator.publish_homology(
            result, child_run_id="homology-publication-child",
            journal=journal, artifact_destination=blocked,
        )
    assert journal.state == "artifacts_pending"
    assert journal.committed is False
    with Ledger(ledger_path) as ledger:
        assert ledger.query({"id": source_id})[0] == direct_before
        assert len(ledger.query({"evidence_type": "direct_measurement"})) == 1
        assert len(ledger.query({"evidence_type": "inferred_by_homology"})) == 1

    blocked.unlink()
    resumed = coordinator.resume(
        journal, artifact_writer=atomic_artifact_writer(result, blocked),
    )
    assert resumed.phase_committed is True
    assert len(resumed.writes) == 1
    with Ledger(ledger_path) as ledger:
        inferred = ledger.query({"evidence_type": "inferred_by_homology"})
        assert len(inferred) == 1
        assert inferred[0]["evidence_type"] != direct_before["evidence_type"]
        assert inferred[0]["measured_on"] == source_target["target_domain_id"]
        assert inferred[0]["target_domain_id"] == transfer["claimed_target"]["target_domain_id"]

    # This is the one authenticated ledger suffix that may follow an existing
    # snapshot: the real homology result, full before/after digests and exact
    # journal writes are all bound to this snapshot and its source row.
    _verify_snapshot_ledger_suffix(snapshot, ledger_path, journal_root)
    with pytest.raises(ResumeError, match="current ledger rows"):
        _verify_snapshot_ledger_suffix(snapshot, ledger_path, None)
    with Ledger(ledger_path) as ledger:
        ledger.append([make_row(provenance_ref="unrelated-snapshot-drift")])
    with pytest.raises(ResumeError, match="stale ledger suffix digest"):
        _verify_snapshot_ledger_suffix(snapshot, ledger_path, journal_root)


def test_nonempty_homology_prepared_crash_recovers_without_a_second_writer(
    tmp_path, make_row, monkeypatch,
):
    from bromodomain_triage.homology.artefacts import read_jsonl, validate_transfer_record

    transfer = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    source_target = transfer["source_target"]
    ledger_path = tmp_path / "ledger.sqlite"
    init_db(ledger_path)
    with Ledger(ledger_path) as ledger:
        ledger.append([make_row(
            target_domain_id=source_target["target_domain_id"],
            target_sequence=source_target["domain_sequence"],
            measured_on=source_target["target_domain_id"],
            provenance_ref="public-homology-prepared-source",
        )])
    snapshot = _snapshot(ledger_path, tmp_path / "snapshot.sqlite", {
        "homology_dir": Path("data/homology").resolve(),
    })
    payload = {
        "snapshot": snapshot, "snapshot_id": snapshot.snapshot_id,
        "input_paths": {"homology_dir": Path("data/homology").resolve()},
    }
    result = homology_inference(payload, _context(tmp_path, "homology-prepared", payload))
    coordinator = CurationWriteCoordinator(
        ledger_path, tmp_path / "registry.sqlite", seed=load_seed(),
    )
    journal_root = tmp_path / "journals"
    journal = PhaseJournal(journal_root / "homology.json", phase_id="homology-prepared")
    original_advance = PhaseJournal.advance

    def crash_after_append(self, state, **details):
        if self is journal and state == "ledger_committed":
            raise RuntimeError("nonempty homology appended before its journal state")
        return original_advance(self, state, **details)

    monkeypatch.setattr(PhaseJournal, "advance", crash_after_append)
    with pytest.raises(RuntimeError, match="nonempty homology appended"):
        coordinator.publish_homology(
            result, child_run_id="homology-prepared-child", journal=journal,
            artifact_destination=tmp_path / "published" / "homology",
        )
    assert journal.state == "prepared"
    with Ledger(ledger_path) as ledger:
        assert len(ledger.query({"evidence_type": "inferred_by_homology"})) == 1
    monkeypatch.setattr(PhaseJournal, "advance", original_advance)

    # The prepared journal itself authenticates the snapshot-to-current suffix.
    _verify_snapshot_ledger_suffix(snapshot, ledger_path, journal_root)

    def no_repeat(*_args, **_kwargs):
        pytest.fail("prepared homology recovery invoked its legacy writer again")

    monkeypatch.setattr(
        "bromodomain_triage.orchestration.publication.write_homology_inferences", no_repeat,
    )
    resumed = coordinator.resume(
        journal,
        artifact_writer=atomic_artifact_writer(result, tmp_path / "published" / "homology"),
    )
    assert resumed.appended == 1
    assert journal.committed is True
    with Ledger(ledger_path) as ledger:
        assert len(ledger.query({"evidence_type": "inferred_by_homology"})) == 1
    _verify_snapshot_ledger_suffix(snapshot, ledger_path, journal_root)


def test_homology_typed_citations_reconstruct_from_trace_and_staging(tmp_path, make_row):
    from bromodomain_triage.homology.artefacts import read_jsonl, validate_transfer_record
    from tests.test_orchestration_contracts import spec

    transfer = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    source_target = transfer["source_target"]
    ledger_path = tmp_path / "ledger.sqlite"
    init_db(ledger_path)
    with Ledger(ledger_path) as ledger:
        ledger.append([make_row(
            target_domain_id=source_target["target_domain_id"],
            target_sequence=source_target["domain_sequence"],
            measured_on=source_target["target_domain_id"],
            provenance_ref="public-homology-reconstruction-source",
        )])
    inputs = {"homology_dir": Path("data/homology").resolve()}
    snapshot = _snapshot(ledger_path, tmp_path / "snapshot.sqlite", inputs)
    payload = {
        "snapshot": snapshot, "snapshot_id": snapshot.snapshot_id,
        "input_paths": inputs, "universe_id": FIXTURE_UNIVERSE_ID,
    }
    run_spec = spec(run_id="homology-reconstruction")
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    store = RunStore.create(
        run_spec, root=tmp_path / "runs", registry_fingerprint=registry.fingerprint,
    )
    supervisor = Supervisor(
        run_spec, registry, {"homology_inference": homology_inference}, store=store,
    )
    outcome = supervisor.run_phase("inference", [
        Invocation("homology-inference", payload),
    ])
    outcome.require_success()
    original = outcome.results[0]
    assert len(original.rows) == 1
    reconstructed = _resume_inference_results(supervisor, snapshot, inputs)
    assert reconstructed == {"homology-inference": original}
