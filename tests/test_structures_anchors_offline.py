"""Offline anchor tests asserting the COMMITTED mined store and exact
 lookup cache (task 6.3): the spec scenario anchors must be replayable
 offline from the committed artefacts, exactly like the target-curation
 seed assertions.
"""

from __future__ import annotations

from pathlib import Path

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.structures.miner import (
    ANCHOR_CCD,
    ANCHOR_EXPECTED_CONTACTS,
    ANCHOR_PDB_ID,
    verify_5r4z_anchor,
)
from bromodomain_triage.structures.store import (
    DEFAULT_CACHE_PATH,
    DEFAULT_STORE_PATH,
    read_exact_lookup,
    read_records,
)

#: Anchor paths are resolved against the repo root from THIS file —
#: running pytest outside the worktree must not silently skip the anchor
#: replays (review round 1, F10): they FAIL when the committed artefacts
#: are absent instead.
REPO_ROOT = Path(__file__).resolve().parents[1]
STORE = REPO_ROOT / DEFAULT_STORE_PATH
CACHE = REPO_ROOT / DEFAULT_CACHE_PATH

assert STORE.exists(), (
    f"committed mined store missing at {STORE} — regenerate it"
    " (task 6.1 refresh run, decision 9) before running the anchor tests"
)
assert CACHE.exists(), (
    f"committed exact-lookup cache missing at {CACHE} — regenerate it"
    " (task 6.2 refresh run) before running the anchor tests"
)

B5_SMILES = "COCC(=O)NC1=CC=CC(NC(C)=O)=C1"
NEGATIVE_ENTRIES = ("5QIA", "5QRT", "5RB0", "7H2R")


def test_committed_store_contains_5r4z_gwa_anchor():
    records = read_records(STORE)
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
    records = read_records(STORE)
    excluded = [r for r in records if not r["retained"]]
    assert excluded, "no exclusion records in committed store"
    assert all(r["exclusion_reason"] for r in excluded)
    by_reason = {r["exclusion_reason"].split(":")[0] for r in excluded}
    assert "list" in by_reason or "heavy_atom_floor" in by_reason
    campaigns = {r["campaign"] for r in records if r["campaign"]}
    assert campaigns, "no fragment-campaign identities recorded"


def test_committed_cache_b5_anchor_labels():
    compound_id = standardise_structure(B5_SMILES).inchikey
    lookup = read_exact_lookup(compound_id, CACHE)
    assert lookup is not None, "B5 not in committed exact-lookup cache"
    labels = {e["pdb_id"]: e["label"] for e in lookup["entries"]}
    assert labels.get(ANCHOR_PDB_ID) == "bromodomain"
    for entry in NEGATIVE_ENTRIES:
        assert labels.get(entry) == "non-bromodomain", labels
    assert "allow_external_egress=true" in lookup["egress"]


# --- no_domain_contact mechanism regressions (review round 3, G1) ---------
#
# Diagnosed 2026-10-31 against LIVE RCSB mmCIFs (see design.md decision 4):
#  - 5IGM entity-1 chains A/B carry struct_ref_seq segments mapping label
#    3-123 onto Q9H8M2 UNIPROT 14-134 — the mapped span ENDS exactly at the
#    seeded BRD9 bromodomain start (Q9H8M2:134-242; overlap 1 residue), and
#    every bromosporine (BMF) contact lands at UniProt 43-106, i.e. OUTSIDE
#    the seeded span -> no_domain_contact. Sibling BRD9 entry 4UIV (db
#    134-238) resolves normally, so this is the deposit's own numbering,
#    not an accession-resolution failure.
#  - 4CUP chain A maps onto Q9UIF8 UNIPROT 1858-1972 — zero overlap with
#    the seeded BAZ2B bromodomain (2058-2166); the ZYB contacts (UniProt
#    1893-1950) sit N-terminal of the bromodomain as deposited ->
#    no_domain_contact. Sibling BAZ2B entries (e.g. 5CQ5, db 1954-2068)
#    resolve normally.
# These are the documented "never guess the mapping" fallbacks: records
# retained, contacts emptied, skip_reason recorded — assertions below lock
# the mechanism so any FUTURE engine change that re-maps or fabricates
# these contacts trips the anchor suite.


def test_5igm_bromosporine_contacts_stay_outside_seeded_domain():
    records = read_records(STORE)
    bmf = [
        r for r in records
        if r["pdb_id"] == "5IGM" and r["ccd"] == "BMF" and r["retained"]
    ]
    assert len(bmf) == 2, "both 5IGM bromosporine instances stay in the store"
    for r in bmf:
        assert r["skip_reason"] == "no_domain_contact"
        assert r["contact_count"] == 0
        assert r["domain_chain"] is None
        assert r["uniprot_accession"] is None


def test_4cup_zyb_contacts_stay_outside_seeded_domain():
    records = read_records(STORE)
    zyb = [
        r for r in records
        if r["pdb_id"] == "4CUP" and r["ccd"] == "ZYB" and r["retained"]
    ]
    assert len(zyb) == 1, "the 4CUP ZYB instance stays in the store"
    r = zyb[0]
    assert r["skip_reason"] == "no_domain_contact"
    assert r["contact_count"] == 0
    assert r["domain_chain"] is None
    assert r["uniprot_accession"] is None
