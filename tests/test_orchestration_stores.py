"""Targeted re-query store merges preserve unaffected scopes and anchors."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from bromodomain_triage.bioactivity.errors import StoreValidationError as BioactivityStoreError
from bromodomain_triage.bioactivity.store import compile_store as compile_bioactivity
from bromodomain_triage.bioactivity.store import read_records as read_bioactivity
from bromodomain_triage.orchestration.errors import PublicationError
from bromodomain_triage.orchestration.stores import (
    merge_targeted_bioactivity_store,
    merge_targeted_structure_store,
)
from bromodomain_triage.structures.errors import StoreValidationError as StructureStoreError
from bromodomain_triage.structures.store import DEFAULT_STORE_PATH
from bromodomain_triage.structures.store import compile_store as compile_structures
from bromodomain_triage.structures.store import read_records as read_structures

from tests.test_bioactivity_store import _records
from tests.test_structures_store import _mini_records


def test_bioactivity_scope_a_then_b_retains_all_shards_and_anchors(tmp_path):
    canonical = tmp_path / "canonical"
    scoped_b = tmp_path / "scope-b"
    scoped_a = tmp_path / "scope-a-refresh"
    compile_bioactivity(_records("O60885", "-old-a"), canonical)
    compile_bioactivity(_records("Q5A4W8", "-b"), scoped_b)
    first = tmp_path / "merged-1"
    assert merge_targeted_bioactivity_store(
        canonical, scoped_b, first, target_accessions={"Q5A4W8"}
    ) == 6
    compile_bioactivity(_records("O60885", "-new-a"), scoped_a)
    second = tmp_path / "merged-2"
    assert merge_targeted_bioactivity_store(
        first, scoped_a, second, target_accessions={"O60885"}
    ) == 6
    merged = read_bioactivity(second)
    by_accession = {
        accession: [row for row in merged if row["target_accession"] == accession]
        for accession in ("O60885", "Q5A4W8")
    }
    assert all(row["source_record_id"].endswith("-new-a") for row in by_accession["O60885"])
    assert all(row["source_record_id"].endswith("-b") for row in by_accession["Q5A4W8"])
    assert {row["doc_ref"] for row in by_accession["O60885"] if row["doc_ref"]}
    manifest = json.loads((second / "manifest.json").read_text(encoding="utf-8"))
    assert set(manifest["targets"]) == {"O60885", "Q5A4W8"}


def test_failed_or_stale_scope_cannot_replace_prior_bioactivity_store(tmp_path):
    canonical = tmp_path / "canonical"
    scoped = tmp_path / "scoped"
    compile_bioactivity(_records("O60885", "-a"), canonical)
    compile_bioactivity(_records("Q5A4W8", "-b"), scoped)
    merged = tmp_path / "merged"
    merge_targeted_bioactivity_store(canonical, scoped, merged, target_accessions={"Q5A4W8"})
    before_files = {path.name: path.read_bytes() for path in merged.glob("*") if path.is_file()}
    scoped_before = {path.name: path.read_bytes() for path in scoped.glob("*") if path.is_file()}
    bad = _records("P99999", "-outside")
    compile_bioactivity(bad, tmp_path / "bad-scope")
    with pytest.raises(PublicationError, match="out-of-scope"):
        merge_targeted_bioactivity_store(
            canonical, tmp_path / "bad-scope", tmp_path / "failed-merge",
            target_accessions={"Q5A4W8"},
        )
    with pytest.raises(PublicationError, match="already exists"):
        merge_targeted_bioactivity_store(
            canonical, scoped, merged, target_accessions={"Q5A4W8"}
        )
    # Tamper a scoped manifest behind its previously valid fingerprint: reads
    # fail before any new output or existing-store replacement is possible.
    manifest_path = scoped / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["n_records"] = 999
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(BioactivityStoreError):
        merge_targeted_bioactivity_store(
            canonical, scoped, tmp_path / "stale-merge", target_accessions={"Q5A4W8"}
        )
    assert not (tmp_path / "failed-merge").exists()
    assert not (tmp_path / "stale-merge").exists()
    assert {path.name: path.read_bytes() for path in merged.glob("*") if path.is_file()} == before_files
    assert scoped is not None and before_files  # scoped was valid before deliberate tampering
    assert (canonical / "manifest.json").is_file()
    # The failed merges never write into the scoped store; only this test's
    # explicit manifest tamper differs from its pre-failure bytes.
    assert (scoped / "Q5A4W8.jsonl").read_bytes() == scoped_before["Q5A4W8.jsonl"]


def test_structure_merge_preserves_5r4z_gwa_a_and_rejects_stale_input(tmp_path):
    anchor = next(
        row for row in read_structures(DEFAULT_STORE_PATH)
        if row["pdb_id"] == "5R4Z" and row["ccd"] == "GWA" and row["domain_chain"] == "A"
    )
    scoped_a = _mini_records()
    scoped_b = [dict(row, pdb_id="9ZZA") for row in scoped_a]
    canonical = tmp_path / "canonical.jsonl"
    a_path = tmp_path / "a.jsonl"
    b_path = tmp_path / "b.jsonl"
    compile_structures([anchor, *scoped_a], canonical)
    compile_structures(scoped_a, a_path)
    compile_structures(scoped_b, b_path)
    first = tmp_path / "first.jsonl"
    merge_targeted_structure_store(canonical, b_path, first, pdb_ids={"9ZZA"})
    second = tmp_path / "second.jsonl"
    merge_targeted_structure_store(first, a_path, second, pdb_ids={"9ZZZ"})
    rows = read_structures(second)
    assert {row["pdb_id"] for row in rows} == {"5R4Z", "9ZZZ", "9ZZA"}
    preserved = next(row for row in rows if row["pdb_id"] == "5R4Z")
    assert (preserved["ccd"], preserved["domain_chain"], preserved["contact_count"]) == ("GWA", "A", 9)
    assert preserved["contacts_kac_asn"] is True

    before = second.read_bytes()
    stale = tmp_path / "stale.jsonl"
    compile_structures(scoped_b, stale)
    broken = dict(read_structures(stale)[0])
    broken["contact_count"] = 999
    stale.write_text(json.dumps(broken) + "\n", encoding="utf-8")
    with pytest.raises(StructureStoreError):
        merge_targeted_structure_store(second, stale, tmp_path / "bad.jsonl", pdb_ids={"9ZZA"})
    assert second.read_bytes() == before
    assert not (tmp_path / "bad.jsonl").exists()
