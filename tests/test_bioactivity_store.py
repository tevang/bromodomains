"""Committed-store layout tests (review round 1, F10): ``read_records``
re-verifies the COMMITTED per-target layout against its manifest — a
stale extra shard can no longer pass on a coincident global census,
and per-target record-count drift is named exactly."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from bromodomain_triage.bioactivity import miner
from bromodomain_triage.bioactivity.errors import StoreValidationError
from bromodomain_triage.bioactivity.store import (
    MANIFEST_NAME,
    compile_store,
    read_records,
)

from tests.bioactivity_helpers import read_fixture


def _records(accession: str = "O60885", id_suffix: str = "") -> list[dict]:
    """Three valid store records of the ChEMBL fixture page."""
    rows = read_fixture("chembl_activities_page.json")["activities"]
    query = miner._Query(
        retrieval_date="2026-10-31", retrieved_at="2026-10-31T00:00:00+00:00"
    )
    records, _ = miner.build_chembl_records(rows, accession, query)
    # Factual stand-in statuses (the store contract requires every
    # record's ledger_status to be set).
    for record in records:
        record["ledger_status"] = (
            "written"
            if record["normalised_pactivity"] is not None
            else f"rejected:{record['rejection_reason']}"
        )
        if id_suffix:
            record["source_record_id"] = f"{record['source_record_id']}{id_suffix}"
    return records


def _manifest(store_dir: Path) -> dict:
    return json.loads((store_dir / MANIFEST_NAME).read_text(encoding="utf-8"))


def _rewrite_manifest(store_dir: Path, manifest: dict) -> None:
    (store_dir / MANIFEST_NAME).write_text(
        json.dumps(manifest, indent=1, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def test_compile_round_trips_through_read_records(tmp_path):
    store_dir = tmp_path / "chembl"
    n = compile_store(_records(), store_dir)
    assert n == 3
    assert len(read_records(store_dir)) == 3
    manifest = _manifest(store_dir)
    assert manifest["n_records"] == 3
    assert manifest["targets"]["O60885"]["files"] == ["O60885.jsonl"]
    assert manifest["targets"]["O60885"]["n_records"] == 3


def test_stale_extra_shard_fails_manifest_verification(tmp_path):
    """F10: a stale shard whose records keep the GLOBAL census
    coincidentally right must still fail — the manifest's target set
    and per-target file lists are authoritative, not the total."""
    store_dir = tmp_path / "chembl"
    compile_store(_records(), store_dir)
    # A stale leftover shard from an older compile (accession no longer
    # mined): bump the manifest's global census so ONLY the per-target
    # verification can catch it.
    stale = _records("P99999", id_suffix="-stale")[:1]
    (store_dir / "P99999.jsonl").write_text(
        "".join(json.dumps(record, sort_keys=True) + "\n" for record in stale),
        encoding="utf-8",
    )
    manifest = _manifest(store_dir)
    manifest["n_records"] = 4  # the old global-census check now passes
    _rewrite_manifest(store_dir, manifest)
    with pytest.raises(
        StoreValidationError,
        match="stale shard file.*P99999.jsonl",
    ):
        read_records(store_dir)


def test_per_target_count_drift_fails_manifest_verification(tmp_path):
    """F10: a manifest whose PER-TARGET n_records drifts from the shard
    content is named exactly (never hidden by a right-looking total)."""
    store_dir = tmp_path / "chembl"
    compile_store(_records(), store_dir)
    manifest = _manifest(store_dir)
    manifest["targets"]["O60885"]["n_records"] = 2  # shards still hold 3
    _rewrite_manifest(store_dir, manifest)
    with pytest.raises(
        StoreValidationError,
        match=r"O60885: declared n_records 2 != 3",
    ):
        read_records(store_dir)


def test_missing_shard_fails_manifest_verification(tmp_path):
    """F10: a manifest-listed shard deleted from disk is caught by the
    per-target verification (with the global census kept 'consistent'
    so only the new checks can fire)."""
    store_dir = tmp_path / "chembl"
    compile_store(_records() + _records("Q5A4W8", id_suffix="-q5a4w8"), store_dir)
    (store_dir / "Q5A4W8.jsonl").unlink()
    manifest = _manifest(store_dir)
    manifest["n_records"] = 3  # the old global-census check now passes
    _rewrite_manifest(store_dir, manifest)
    with pytest.raises(
        StoreValidationError,
        match="shard file.*missing on disk.*Q5A4W8.jsonl",
    ):
        read_records(store_dir)
