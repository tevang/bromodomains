"""Online anchor tests for the bioactivity-mining capability (task 6.2).

These call the live public ChEMBL / PubChem / BindingDB services and are
EXCLUDED from the offline check via the ``online`` marker (same
precedent as ``test_structures_online.py``). They verify the normative
mapping-census anchor of design decision 10 against LIVE sources, plus
endpoint reachability for every source and the SOFT BRD4/O60885
pChEMBL spot check. The normative inactive-retention and unresolvable-
unit anchors are replayed offline from the committed artefacts
(``test_bioactivity_anchors_offline.py`` / ``test_bioactivity_pactivity.py``
— the F10 lesson).
"""

from __future__ import annotations

import time

import pytest

pytestmark = pytest.mark.online

from bromodomain_triage.bioactivity import bindingdb, chembl, pubchem
from bromodomain_triage.targets.seed import load_seed

ANCHOR_CHEMBL_HUMAN_MIN = 33  # decision 10(a): ≥ 33 of 43 human targets
BRD4_ACCESSION = "O60885"

#: Module-scoped politely-paced accessions (one live pass per test run).
_ACCESSION_PAUSE_S = 0.4


def _human_accessions() -> list[str]:
    seen: dict[str, None] = {}
    for record in load_seed().records:
        if record.organism == "Homo sapiens":
            seen.setdefault(record.accession)
    return sorted(seen)


def test_live_source_endpoints_reachable():
    """Every source answers a known-mapped human accession (BRD2)."""
    chembl_id = chembl.lookup_single_protein_target("P25440")
    assert chembl_id and chembl_id.startswith("CHEMBL")
    time.sleep(_ACCESSION_PAUSE_S)
    aids = pubchem.list_target_aids("P25440")
    assert aids  # BRD2 has screened assays in PubChem
    time.sleep(_ACCESSION_PAUSE_S)
    affinities = bindingdb.fetch_affinities(BRD4_ACCESSION)
    assert affinities  # BRD4 is heavily liganded in BindingDB


def test_live_chembl_human_target_census():
    """NORMATIVE anchor (a) against LIVE ChEMBL: ≥ 33 of the 43 curated
    human bromodomain proteins map to a SINGLE PROTEIN ChEMBL target.

    Politely paced serial lookups (one request per accession).
    """
    mapped: dict[str, str] = {}
    failed: dict[str, str] = {}
    for accession in _human_accessions():
        time.sleep(_ACCESSION_PAUSE_S)
        try:
            chembl_id = chembl.lookup_single_protein_target(accession)
        except chembl.SourceError as exc:  # noqa: BLE001 - census audit, not crash
            failed[accession] = str(exc)
            continue
        if chembl_id is not None:
            mapped[accession] = chembl_id
    assert len(mapped) + len(failed) <= 43
    assert len(mapped) >= ANCHOR_CHEMBL_HUMAN_MIN, (
        f"live ChEMBL human-target census {len(mapped)}/43 falls below "
        f"the normative anchor {ANCHOR_CHEMBL_HUMAN_MIN}/43 (decision "
        f"10a); failed lookups: {failed}"
    )


def test_live_brd4_o60885_pchembl_soft_anchor():
    """SOFT anchor (decision 10, report-only contract): BRD4 (O60885)
    carries ≥ 1 pChEMBL-valued activity in live ChEMBL."""
    chembl_id = chembl.lookup_single_protein_target(BRD4_ACCESSION)
    assert chembl_id is not None
    time.sleep(_ACCESSION_PAUSE_S)
    first_page_url = (
        f"{chembl.BASE}/activity.json?target_chembl_id={chembl_id}&limit=1000"
    )
    records, _next_url, total = chembl.parse_activity_page(
        chembl._request(first_page_url), url=first_page_url
    )
    assert total > 0 and records
    assert any(r["pchembl_value"] is not None for r in records), (
        f"no pChEMBL value among the first {len(records)} live BRD4 "
        "activities (soft anchor, decision 10)"
    )
