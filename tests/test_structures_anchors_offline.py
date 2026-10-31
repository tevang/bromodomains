"""Offline anchor tests asserting the COMMITTED mined store and exact
 lookup cache (task 6.3): the spec scenario anchors must be replayable
 offline from the committed artefacts, exactly like the target-curation
 seed assertions.
"""

from __future__ import annotations

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.structures.miner import (
    ANCHOR_CCD,
    ANCHOR_EXPECTED_CONTACTS,
    ANCHOR_PDB_ID,
    verify_5r4z_anchor,
)
import pytest

from bromodomain_triage.structures.store import (
    DEFAULT_CACHE_PATH,
    DEFAULT_STORE_PATH,
    read_exact_lookup,
    read_records,
)

pytestmark = pytest.mark.skipif(
    not (DEFAULT_STORE_PATH.exists() and DEFAULT_CACHE_PATH.exists()),
    reason=(
        "committed mined store/cache absent — produced by tasks 6.1/6.2"
        " (live runs); offline anchors replay once they are committed"
    ),
)

B5_SMILES = "COCC(=O)NC1=CC=CC(NC(C)=O)=C1"
NEGATIVE_ENTRIES = ("5QIA", "5QRT", "5RB0", "7H2R")


def test_committed_store_contains_5r4z_gwa_anchor():
    records = read_records(DEFAULT_STORE_PATH)
    entry_records = [r for r in records if r["pdb_id"] == ANCHOR_PDB_ID]
    assert entry_records, "committed store has no 5R4Z records"
    verify_5r4z_anchor(records, "committed-store")
    gwa = [r for r in entry_records if r["ccd"] == ANCHOR_CCD and r["retained"]]
    (anchor,) = gwa
    assert anchor["contact_count"] == ANCHOR_EXPECTED_CONTACTS
    assert anchor["contacts_kac_asn"] is True
    assert anchor["target_domain_id"] == "Q6PL18:980-1094"
    assert anchor["kac_asn_position"] == 1064
    assert anchor["campaign"] is not None  # campaign identity recorded


def test_committed_store_has_exclusion_audit_and_campaigns():
    records = read_records(DEFAULT_STORE_PATH)
    excluded = [r for r in records if not r["retained"]]
    assert excluded, "no exclusion records in committed store"
    assert all(r["exclusion_reason"] for r in excluded)
    by_reason = {r["exclusion_reason"].split(":")[0] for r in excluded}
    assert "list" in by_reason or "heavy_atom_floor" in by_reason
    campaigns = {r["campaign"] for r in records if r["campaign"]}
    assert campaigns, "no fragment-campaign identities recorded"


def test_committed_cache_b5_anchor_labels():
    compound_id = standardise_structure(B5_SMILES).inchikey
    lookup = read_exact_lookup(compound_id, DEFAULT_CACHE_PATH)
    assert lookup is not None, "B5 not in committed exact-lookup cache"
    labels = {e["pdb_id"]: e["label"] for e in lookup["entries"]}
    assert labels.get(ANCHOR_PDB_ID) == "bromodomain"
    for entry in NEGATIVE_ENTRIES:
        assert labels.get(entry) == "non-bromodomain", labels
    assert "allow_external_egress=true" in lookup["egress"]
