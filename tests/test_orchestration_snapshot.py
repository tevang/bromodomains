"""Immutable snapshot and batch supersession tests."""
from __future__ import annotations

import os
import sqlite3

import pytest

from bromodomain_triage.ledger import Ledger, LedgerError, init_db
from bromodomain_triage.orchestration.authority import ReadOnlyLedger
from bromodomain_triage.orchestration.errors import AuthorizationError, SnapshotError
from bromodomain_triage.orchestration.persistence import ledger_state_fingerprint
from bromodomain_triage.orchestration.snapshot import (
    materialize_snapshot,
    verify_snapshot,
    worker_input_manifest,
)

from conftest import ATAD2_BD, CABDF1_BD2, CABDF1_BD2_SEQ
from test_orchestration_contracts import coverage


def _snapshot(tmp_path, ledger, make_row):
    ledger.append([make_row()])
    immutable = tmp_path / "immutable.json"
    immutable.write_text('{"seed":"v1"}\n')
    snapshot = materialize_snapshot(
        ledger._path,
        tmp_path / "snapshot.sqlite",
        input_paths={"target_seed": immutable},
        input_versions={"target_seed": "seed-v1"},
        motif_library_version="motifs-v1",
        coverage=(coverage(),),
        required_inputs=("target_seed",),
        expected_input_hashes={"target_seed": __import__("bromodomain_triage.orchestration.persistence", fromlist=["sha256_file"]).sha256_file(immutable)},
    )
    return snapshot, immutable


def test_snapshot_and_history_fingerprints_normalize_homology_source_ids(tmp_path, make_row):
    immutable = tmp_path / "immutable.json"
    immutable.write_text('{"seed":"v1"}\n')
    snapshots = []
    history_digests = []
    source_ids = []
    for index in range(2):
        ledger_path = tmp_path / f"ledger-{index}.sqlite"
        init_db(ledger_path)
        with Ledger(ledger_path) as ledger:
            source_id = ledger.append([make_row()])[0]
            inferred = make_row(
                target_domain_id=CABDF1_BD2,
                target_sequence=CABDF1_BD2_SEQ,
                measured_on=ATAD2_BD,
                evidence_type="inferred_by_homology",
                transfer_distance="0.5",
                infra_note=f"transfer_record={'a' * 64} source_row_id={source_id}",
            )
            ledger.append([inferred])
            history_digests.append(ledger_state_fingerprint(ledger))
            source_ids.append(source_id)
        snapshots.append(materialize_snapshot(
            ledger_path,
            tmp_path / f"snapshot-{index}.sqlite",
            input_paths={"target_seed": immutable},
            input_versions={"target_seed": "seed-v1"},
            motif_library_version="motifs-v1",
            coverage=(coverage(),),
        ))
    assert len(set(source_ids)) == 2
    assert history_digests[0] == history_digests[1]
    assert snapshots[0].row_digest == snapshots[1].row_digest
    assert snapshots[0].snapshot_id == snapshots[1].snapshot_id


def test_snapshot_independent_read_handles_writes_and_worker_binding(tmp_path, ledger, make_row):
    snapshot, immutable = _snapshot(tmp_path, ledger, make_row)
    verify_snapshot(snapshot, input_paths={"target_seed": immutable})
    manifest = worker_input_manifest(snapshot, expected_snapshot_id=snapshot.snapshot_id)
    assert manifest["snapshot_id"] == snapshot.snapshot_id
    assert not any("output" in item["name"] for item in manifest["inputs"])
    with ReadOnlyLedger(snapshot.database_path) as first, ReadOnlyLedger(snapshot.database_path) as second:
        assert first.query() == second.query() == ledger.query()
        for handle in (first, second):
            with pytest.raises(AuthorizationError):
                handle.append([])
            with pytest.raises(AuthorizationError):
                handle.supersede("id", {})
    with pytest.raises(SnapshotError, match="another inference pass"):
        worker_input_manifest(snapshot, expected_snapshot_id="0" * 64)


def test_snapshot_missing_hash_and_tampering_fail_closed(tmp_path, ledger, make_row):
    snapshot, immutable = _snapshot(tmp_path, ledger, make_row)
    immutable.write_text('{"seed":"tampered"}\n')
    with pytest.raises(SnapshotError, match="tampered"):
        verify_snapshot(snapshot, input_paths={"target_seed": immutable})
    # Restore the file, then alter database content outside the authority facade.
    immutable.write_text('{"seed":"v1"}\n')
    from pathlib import Path
    for suffix in ("", "-shm", "-wal"):
        sidecar = Path(snapshot.database_path + suffix)
        if sidecar.exists():
            os.chmod(sidecar, 0o600)
    connection = sqlite3.connect(snapshot.database_path)
    connection.execute("UPDATE evidence_row SET outcome='inactive'")
    connection.commit()
    connection.close()
    with pytest.raises(SnapshotError, match="row digest"):
        verify_snapshot(snapshot, input_paths={"target_seed": immutable})
    with pytest.raises(SnapshotError, match="required immutable"):
        materialize_snapshot(
            ledger._path, tmp_path / "missing.sqlite", input_paths={}, input_versions={},
            motif_library_version="v1", required_inputs=("motif_library",),
        )


def test_supersede_many_is_atomic_history_preserving_and_replay_safe(ledger, make_row):
    winner = make_row(outcome="active", run_id="decision-old")
    loser = make_row(outcome="inactive", value=0.001, provenance_ref="10.1000/independent", run_id="decision-old")
    winner_id, loser_id = ledger.append([winner, loser])
    replacement = make_row(
        outcome="active", run_id="decision-new", agent="curator",
        provenance_ref=winner["provenance_ref"],
        infra_note="experimental_context=ctx1 decision_id=decision-1",
    )
    bad = make_row(outcome="active", run_id="decision-bad", assay_method="ITC")
    with pytest.raises(LedgerError, match="same compound and target domain"):
        ledger.supersede_many([winner_id, loser_id], bad)
    assert len(ledger.query()) == 2

    new_id = ledger.supersede_many([winner_id, loser_id], replacement)
    assert ledger.supersede_many([winner_id, loser_id], replacement) == new_id
    assert [row["id"] for row in ledger.query()] == [new_id]
    history = {row["id"]: row for row in ledger.query(include_superseded=True)}
    assert history[winner_id]["superseded_by"] == new_id
    assert history[loser_id]["superseded_by"] == new_id
    assert len(history) == 3
    with pytest.raises(LedgerError, match="already superseded|different winner"):
        ledger.supersede_many([winner_id], make_row(run_id="unrelated"))
