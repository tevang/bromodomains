"""Online tests for the structure-evidence-mining capability.

These call the live public RCSB services and are EXCLUDED from the offline
check via the ``online`` marker (same precedent as
``test_seed_builder_online.py``). They verify endpoint reachability (task
2.2), the spec scenario anchors against LIVE RCSB (task 6.3): the
5R4Z/GWA contact anchor (nine contacting domain residues,
contacts_kac_asn=true) and the Plate 4 B5 exact-lookup anchor (5R4Z
bromodomain; 5QIA/5QRT/5RB0/7H2R non-bromodomain) with explicit
``allow_external_egress=True``, the sanctioned path of design decision 8.
"""

from __future__ import annotations

import pytest

pytestmark = pytest.mark.online

from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.ingest import EgressRefused
from bromodomain_triage.structures import rcsb
from bromodomain_triage.structures.lookup import refresh_exact_lookup
from bromodomain_triage.structures.miner import (
    ANCHOR_CCD,
    ANCHOR_EXPECTED_CONTACTS,
    ANCHOR_PDB_ID,
    mine_entry,
    verify_5r4z_anchor,
)
from bromodomain_triage.targets.seed import load_seed

B5_SMILES = "COCC(=O)NC1=CC=CC(NC(C)=O)=C1"
NEGATIVE_ENTRIES = ("5QIA", "5QRT", "5RB0", "7H2R")


def test_live_search_endpoints_reachable():
    pfam = rcsb.search_pfam_entries()
    assert ANCHOR_PDB_ID in pfam
    assert len(pfam) > 500  # PF00439 is a large family
    hits = rcsb.search_exact_structure(B5_SMILES)
    assert set(hits) >= {ANCHOR_PDB_ID, *NEGATIVE_ENTRIES}


def test_live_5r4z_gwa_anchor():
    """Scenario anchor: 5R4Z GWA retained, nine contacts, kac_asn=true."""
    records = mine_entry(ANCHOR_PDB_ID, seed=load_seed())
    assert verify_5r4z_anchor(records, "live-run") is None
    gwa = [r for r in records if r["ccd"] == ANCHOR_CCD and r["retained"]]
    assert len(gwa) == 1
    assert gwa[0]["contact_count"] == ANCHOR_EXPECTED_CONTACTS
    assert gwa[0]["contacts_kac_asn"] is True
    assert gwa[0]["target_domain_id"] == "Q6PL18:980-1094"
    # The exclusion audit trail ships in the same entry (spec scenario).
    excluded = {r["ccd"] for r in records if not r["retained"]}
    assert {"SO4", "EDO"} <= excluded


def test_live_b5_exact_lookup_anchor(tmp_path):
    """Scenario anchor: the validating case with explicit egress."""
    path = tmp_path / "compounds.sqlite"
    init_registry(path)
    with CompoundRegistry(path) as registry:
        registry.curate(
            B5_SMILES,
            source_kind="in_house",
            library_or_catalogue="DSI-poised library",
            plate="Plate 4",
            well="B5",
        )
        with pytest.raises(EgressRefused):  # default-deny without the flag
            refresh_exact_lookup(
                [{"structure": B5_SMILES, "name": "Plate 4 B5"}],
                registry,
                cache_path=tmp_path / "cache.json",
            )
        lookups = refresh_exact_lookup(
            [{"structure": B5_SMILES, "name": "Plate 4 B5"}],
            registry,
            allow_external_egress=True,
            cache_path=tmp_path / "cache.json",
        )
    (lookup,) = lookups.values()
    labels = {e["pdb_id"]: e["label"] for e in lookup["entries"]}
    assert labels.get(ANCHOR_PDB_ID) == "bromodomain"
    for entry in NEGATIVE_ENTRIES:
        assert labels.get(entry) == "non-bromodomain", labels
