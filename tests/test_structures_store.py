"""Unit tests for the mined-evidence store and exact-lookup cache (task 1.3):

idempotent per-entry replace semantics, atomic writes, JSONL schema
validation on write, exclusion records preserved (design decisions 2, 9).
"""

from __future__ import annotations

import json
import os
import stat

import pytest

from bromodomain_triage.structures.errors import StoreValidationError
from bromodomain_triage.structures.miner import mine_entry
from bromodomain_triage.structures.store import (
    compile_store,
    load_cache,
    read_exact_lookup,
    read_records,
    update_cache,
    validate_lookup,
    validate_record,
)
from tests.structures_helpers import make_seed, read_fixture


def _mini_records():
    return mine_entry(
        "9ZZZ",
        seed=make_seed(),
        fetch_mmcif=lambda pdb_id: read_fixture("mini_9ZZZ.cif"),
        fetch_ccd_smiles=lambda comp_id: "CCO",
        retrieval_date="2026-10-31",
        retrieved_at="2026-10-31T00:00:00+00:00",
    )


def _lookup(compound_id: str, entries) -> dict:
    return {
        "compound_id": compound_id,
        "smiles": "CCO",
        "query": {"service": "chemical", "match_type": "graph-exact"},
        "entries": entries,
        "label_basis": "pfam_membership",
        "pfam_entries_source": "test",
        "pfam_entries_count": 2,
        "egress": "explicit, allow_external_egress=true, refresh 2026-10-31T00:00:00+00:00",
        "compounds_refused": None,
        "retrieval_date": "2026-10-31",
        "refreshed_at": "2026-10-31T00:00:00+00:00",
    }


ASPIRIN = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
CAFFEINE = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"


def test_compile_and_read_roundtrip(tmp_path):
    store = tmp_path / "evidence.jsonl"
    records = _mini_records()
    assert compile_store(records, store) == len(records) == 9
    loaded = read_records(store)
    assert [r["ligand_instance"] for r in loaded] == sorted(
        r["ligand_instance"] for r in records
    )
    # Exclusion records are preserved with their reasons (decision 2).
    excluded = {r["ccd"]: r["exclusion_reason"] for r in loaded if not r["retained"]}
    assert excluded == {
        "GOL": "list:GOL",
        "NA": "list:NA",
        "UNK": "heavy_atom_floor:3",
        "FAD": "cofactor:FAD",
    }


def test_compile_rejects_mixed_duplicate_instances(tmp_path):
    store = tmp_path / "evidence.jsonl"
    records = _mini_records()
    records.append(dict(records[0]))
    with pytest.raises(StoreValidationError, match="duplicate"):
        compile_store(records, store)
    assert not store.exists()


def test_idempotent_per_entry_replace(tmp_path):
    store = tmp_path / "evidence.jsonl"
    records = _mini_records()
    compile_store(records, store)
    # Re-mining an entry replaces EXACTLY that entry's records (decision 9):
    # simulate by dropping the old shard content and compiling the union of
    # the other entries with the new shard.
    other = [dict(r, pdb_id="9ZZA") for r in records]
    compile_store(records + other, store)
    assert len(read_records(store)) == 18
    replacement = [r for r in other if r["ccd"] == "LGD"]
    fresh = records + replacement
    compile_store(fresh, store)
    loaded = read_records(store)
    assert len([r for r in loaded if r["pdb_id"] == "9ZZA"]) == 1
    assert len([r for r in loaded if r["pdb_id"] == "9ZZZ"]) == 9


def test_write_failure_leaves_committed_store_intact(tmp_path):
    store = tmp_path / "evidence.jsonl"
    records = _mini_records()
    compile_store(records, store)
    before = store.read_bytes()
    bad = [dict(records[0], contact_count=999)]  # count/len mismatch
    with pytest.raises(StoreValidationError):
        compile_store(bad, store)
    assert store.read_bytes() == before
    # And no temporary file is left behind (archived H1/J2 discipline).
    leftovers = [f for f in os.listdir(tmp_path) if ".tmp" in f]
    assert leftovers == []
    assert stat.S_IMODE(store.stat().st_mode) == 0o644


@pytest.mark.parametrize(
    "patch, message",
    [
        ({"schema_version": 2}, "schema_version"),
        ({"pdb_id": "ZZZZ"}, "pdb_id"),
        ({"retained": True, "exclusion_reason": "list:GOL"}, "retained"),
        ({"contacts_kac_asn": "yes"}, "contacts_kac_asn"),
        ({"skip_reason": "wasnt_me"}, "skip_reason"),
        # Isoform-qualified accessions (unseeded_uniprot:<ACC[-N]>) — a
        # canonical accession is fine, a malformed one is not.
        ({"skip_reason": "unseeded_uniprot:P51532-X"}, "skip_reason"),
        ({"contact_residues": [9, 3], "contact_count": 2}, "contact_residues"),
    ],
)
def test_record_validation_rejects_bad_shape(patch, message):
    record = [r for r in _mini_records() if r["retained"] and r["contact_count"]][0]
    record.update(patch)
    assert any(message in v for v in validate_record(record))


def test_record_validation_accepts_isoform_qualified_unseeded():
    """struct_ref_seq isoform accessions (P51532-4) are recorded verbatim
    in the skip reason — never collapsed to the canonical accession."""
    record = [r for r in _mini_records() if r["skip_reason"] is not None][0]
    record["skip_reason"] = "unseeded_uniprot:P51532-4"
    assert validate_record(record) == []


def test_cache_roundtrip_and_read_api(tmp_path):
    cache = tmp_path / "cache.json"
    lookups = {
        ASPIRIN: _lookup(
            ASPIRIN,
            [{"pdb_id": "5R4Z", "label": "bromodomain", "label_basis": "pfam_membership"}],
        )
    }
    update_cache(lookups, cache)
    found = read_exact_lookup(ASPIRIN, cache)
    assert found["entries"][0]["label"] == "bromodomain"
    # Per-compound idempotent merge (decision 9): other entries preserved,
    # the refreshed compound's entry replaced.
    lookups2 = {
        CAFFEINE: _lookup(CAFFEINE, []),
    }
    update_cache(lookups2, cache)
    assert read_exact_lookup(CAFFEINE, cache)["entries"] == []
    assert read_exact_lookup(ASPIRIN, cache)["entries"]
    assert read_exact_lookup("ZZZZZZZZZZZZZZ-ZZZZZZZZZZ-Z", cache) is None
    load_cache(cache)  # whole-document validation on read


def test_cache_validation_rejects_bad_label(tmp_path):
    cache = tmp_path / "cache.json"
    bad = _lookup(
        ASPIRIN, [{"pdb_id": "5R4Z", "label": "maybe", "label_basis": "pfam_membership"}]
    )
    with pytest.raises(StoreValidationError, match="label"):
        update_cache({ASPIRIN: bad}, cache)
    assert not cache.exists()  # rejected writes leave nothing behind
    assert validate_lookup(ASPIRIN, bad)


def test_read_exact_lookup_missing_file(tmp_path):
    assert read_exact_lookup(ASPIRIN, tmp_path / "nope.json") is None
