"""Shared fixtures for evidence-ledger tests."""

from __future__ import annotations

import pytest

from bromodomain_triage.ledger import Ledger, init_db

# Real InChIKeys used as fixture compound identities (fix InChIKey format).
ASPIRIN_INCHIKEY = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
CAFFEINE_INCHIKEY = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"

# Realistic domain fixtures (spec scenario names human ATAD2 BD assayed via
# CaBdf1-BD2).
ATAD2_BD = "Q9Y243:981-1108"
CABDF1_BD2 = "Q59UU0:361-471"

# Domain-length-matched dummy sequences (fixtures only, not real sequences).
ATAD2_BD_SEQ = "A" * (1108 - 981 + 1)
CABDF1_BD2_SEQ = "C" * (471 - 361 + 1)


def _make_row(**overrides: object) -> dict:
    """A valid direct_measurement evidence row; override any field."""
    row: dict = {
        "compound_id": ASPIRIN_INCHIKEY,
        "target_domain_id": ATAD2_BD,
        "target_sequence": ATAD2_BD_SEQ,
        "assay_method": "15N-HSQC NMR",
        "assay_observable": "CSP",
        "outcome": "active",
        "value": 0.05,
        "units": "ppm",
        "threshold_value": 0.04,
        "threshold_comparator": ">=",
        "measured_on": ATAD2_BD,
        "evidence_type": "direct_measurement",
        "confidence_reason": "single-concentration screen; repeat pending",
        "provenance_kind": "internal_plate_well",
        "provenance_ref": "plate7:F11",
        "agent": "inhouse-screen-ingest",
        "run_id": "run-2026-10-31-001",
    }
    row.update(overrides)
    return row


@pytest.fixture
def make_row():
    """Factory returning a valid evidence row dict with overrides applied."""
    return _make_row


@pytest.fixture
def ledger(tmp_path):
    """An initialized ledger in a throwaway file."""
    db_path = tmp_path / "ledger.sqlite"
    init_db(db_path)
    with Ledger(db_path) as ledger_:
        yield ledger_
