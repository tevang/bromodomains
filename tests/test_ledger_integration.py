"""End-to-end ledger flow (task 4.1).

init -> append mixed direct/inferred rows -> query filters -> supersede ->
verify history retained and current-best view.
"""

from bromodomain_triage.ledger import Ledger, init_db
from conftest import (
    ASPIRIN_INCHIKEY,
    ATAD2_BD,
    CABDF1_BD2,
    CAFFEINE_INCHIKEY,
)


def test_end_to_end_ledger_flow(tmp_path, make_row):
    db_path = tmp_path / "data" / "ledger.sqlite"
    init_db(db_path)

    with Ledger(db_path) as ledger:
        # Append a mixed batch: a direct NMR measurement on ATAD2 BD, an
        # inactive direct measurement for another fragment, and an
        # ATAD2-BD activity inferred from a CaBdf1-BD2 measurement.
        direct_id, inactive_id, inferred_id = ledger.append(
            [
                make_row(
                    compound_id=ASPIRIN_INCHIKEY,
                    outcome="active",
                    value=0.05,
                    threshold_value=0.04,
                    threshold_comparator=">=",
                    run_id="ingest-run-1",
                ),
                make_row(
                    compound_id=CAFFEINE_INCHIKEY,
                    outcome="inactive",
                    value=0.01,
                    threshold_value=0.04,
                    threshold_comparator=">=",
                    run_id="ingest-run-1",
                ),
                make_row(
                    compound_id=CAFFEINE_INCHIKEY,
                    outcome="active",
                    measured_on=CABDF1_BD2,
                    evidence_type="inferred_by_homology",
                    transfer_distance="62% sequence identity over the BD fold",
                    confidence_reason="homology transfer from CaBdf1-BD2 hit",
                    provenance_kind="doi",
                    provenance_ref="10.1000/example.doi",
                    agent="pocket-homology-transfer",
                    run_id="homology-run-7",
                ),
            ]
        )

        # Query filters: per compound+domain, per evidence_type, and a
        # re-threshold on the stored continuous observable.
        aspirin_rows = ledger.query(
            {"compound_id": ASPIRIN_INCHIKEY, "target_domain_id": ATAD2_BD}
        )
        assert [r["id"] for r in aspirin_rows] == [direct_id]

        assert {r["id"] for r in ledger.query({"evidence_type": "direct_measurement"})} == {
            direct_id,
            inactive_id,
        }
        assert {r["id"] for r in ledger.query({"outcome": "active"})} == {
            direct_id,
            inferred_id,
        }
        assert {r["id"] for r in ledger.query({"value_gte": 0.04, "units": "ppm"})} == {
            direct_id,
            inferred_id,
        }

        # Inactive aggregate keeps measured and library-implied inactives apart.
        assert ledger.outcome_counts() == {
            "direct_measurement": {"active": 1, "inactive": 1},
            "inferred_by_homology": {"active": 1},
        }

        # A better measurement contradicts the caffeine inference.
        revised_id = ledger.supersede(
            inferred_id,
            make_row(
                compound_id=CAFFEINE_INCHIKEY,
                outcome="inactive",
                value=0.005,
                confidence_reason="in-house ATAD2-BD HSQC retest: no binding",
                run_id="ingest-run-2",
            ),
        )

        # Current-best view: caffeine is now measured-inactive; history keeps
        # the old inferred row, marked and pointing at its replacement.
        assert {r["id"] for r in ledger.query()} == {
            direct_id,
            inactive_id,
            revised_id,
        }
        history = ledger.query(include_superseded=True)
        assert {r["id"] for r in history} == {
            direct_id,
            inactive_id,
            inferred_id,
            revised_id,
        }
        superseded = next(r for r in history if r["id"] == inferred_id)
        assert superseded["superseded_by"] == revised_id
        assert superseded["outcome"] == "active"

        assert ledger.outcome_counts() == {
            "direct_measurement": {"active": 1, "inactive": 2},
        }

    # Durability: a fresh handle on the same file sees everything we wrote.
    with Ledger(db_path) as reopened:
        assert len(reopened.query(include_superseded=True)) == 4
        assert len(reopened.query()) == 3
