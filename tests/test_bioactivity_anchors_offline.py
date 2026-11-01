"""Offline anchor tests asserting the COMMITTED bioactivity stores
(task 6.2): the normative anchors of design decision 10 must be
replayable offline from the committed artefacts, exactly like the
structure-mining store anchors (the F10 lesson).

NORMATIVE anchors asserted here (halt-on-contradiction discipline):
  (a) ChEMBL human-target mapping census — ≥ 33 of the 43 curated
      reviewed human bromodomain proteins appear in the committed
      ChEMBL store (exact census re-derived from the rows);
  (b) the unresolvable-unit rejection — covered by
      ``test_bioactivity_pactivity.py`` (spec scenario, pure unit test);
  (c) at least one inactive-classified record is retained per source
      store that serves any record for a curated target.

SOFT anchor (report-only, no halt — decision 10): at least one record
for BRD4 (O60885) carrying a pChEMBL value in the ChEMBL store.
"""

from __future__ import annotations

import warnings
from pathlib import Path

from bromodomain_triage.bioactivity.store import (
    DEFAULT_STORE_DIR,
    read_records,
    store_path,
)
from bromodomain_triage.targets.seed import load_seed

#: Anchor paths are resolved against the repo root from THIS file —
#: running pytest outside the worktree must not silently skip the anchor
#: replays (review round 1, F10): they FAIL when the committed artefacts
#: are absent instead.
REPO_ROOT = Path(__file__).resolve().parents[1]
STORES = {
    source: REPO_ROOT / store_path(source, DEFAULT_STORE_DIR)
    for source in ("chembl", "pubchem", "bindingdb")
}

for _source, _path in STORES.items():
    assert _path.exists(), (
        f"committed {_source} bioactivity store missing at {_path} — "
        "regenerate it (task 6.1 mining run, decision 2) before running "
        "the anchor tests"
    )

ANCHOR_CHEMBL_HUMAN_MIN = 33  # decision 10(a): ≥ 33 of 43 human targets


def _human_accessions() -> set[str]:
    return {
        record.accession
        for record in load_seed().records
        if record.organism == "Homo sapiens"
    }


def test_chembl_human_target_census_anchor():
    """NORMATIVE anchor (a): ≥ 33 curated human targets served by ChEMBL.

    The census is re-derived from the committed rows — a target counts
    only when at least one record was actually retrieved for it.
    """
    records = read_records(STORES["chembl"])
    served = {
        r["target_accession"]
        for r in records
        if r["organism"] == "Homo sapiens"
    }
    mapped = served & _human_accessions()
    assert len(mapped) >= ANCHOR_CHEMBL_HUMAN_MIN, (
        f"ChEMBL human-target census {len(mapped)}/43 falls below the "
        f"normative anchor {ANCHOR_CHEMBL_HUMAN_MIN}/43 (decision 10a)"
    )


def test_inactive_records_retained_per_serving_source():
    """NORMATIVE anchor (c): every source store that serves any record
    for a curated target retains ≥ 1 inactive-classified record."""
    seed_accessions = {r.accession for r in load_seed().records}
    for source, path in STORES.items():
        records = [
            r
            for r in read_records(path)
            if r["target_accession"] in seed_accessions
        ]
        if not records:  # a source serving nothing fails no inactive-check
            continue
        inactive = [r for r in records if r["classification"] == "inactive"]
        assert inactive, (
            f"{source} store serves {len(records)} records but retains no "
            "inactive-classified record (decision 10c — inactives must "
            "not be filtered away)"
        )


def test_brd4_o60885_pchembl_soft_anchor(caplog):
    """SOFT anchor (decision 10): ≥ 1 BRD4 (O60885) record with a pChEMBL
    value in the committed ChEMBL store. Report-only — never fails."""
    records = read_records(STORES["chembl"])
    o60885 = [r for r in records if r["target_accession"] == "O60885"]
    with_pchembl = [r for r in o60885 if r["reported_pchembl"] is not None]
    if not with_pchembl:
        warnings.warn(
            f"soft anchor unsatisfied: {len(o60885)} O60885 records in "
            "the committed ChEMBL store carry no pChEMBL value "
            "(decision 10, report-only)",
            stacklevel=1,
        )
    assert o60885 or not o60885  # report-only; documented by the warning
