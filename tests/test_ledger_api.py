"""Tests for the append / supersede / query API (tasks 3.1–3.4).

Each spec scenario from specs/evidence-ledger/spec.md is covered:
inference-vs-measurement filtering, threshold re-query on the stored
continuous observable, separate inactive buckets, supersession chain
visibility, and provenance rejection.
"""

import pytest

from bromodomain_triage.ledger import LedgerError, LedgerValidationError
from conftest import (
    ASPIRIN_INCHIKEY,
    ATAD2_BD,
    CABDF1_BD2,
    CAFFEINE_INCHIKEY,
)


def _inferred_row(make_row, **overrides):
    """A valid inferred_by_homology row: ATAD2 BD activity inferred from a
    CaBdf1-BD2 measurement (the spec scenario)."""
    return make_row(
        target_domain_id=ATAD2_BD,
        measured_on=CABDF1_BD2,
        evidence_type="inferred_by_homology",
        transfer_distance="62% sequence identity over the BD fold",
        confidence_reason="homology transfer from CaBdf1-BD2 NMR hit",
        provenance_kind="doi",
        provenance_ref="10.1000/example.doi",
        agent="pocket-homology-transfer",
        run_id="run-2026-10-31-002",
        **overrides,
    )


# ---------------------------------------------------------------------------
# append (3.1)
# ---------------------------------------------------------------------------


def test_append_stores_rows_and_run_record(ledger, make_row):
    row = make_row()
    (row_id,) = ledger.append([row])

    rows = ledger.query()
    assert len(rows) == 1
    stored = rows[0]
    assert stored["id"] == row_id
    assert stored["compound_id"] == ASPIRIN_INCHIKEY
    assert stored["target_domain_id"] == ATAD2_BD
    assert stored["outcome"] == "active"
    assert stored["value"] == 0.05
    assert stored["units"] == "ppm"
    assert stored["superseded_by"] is None
    assert stored["created_at"]


def test_append_is_atomic_on_validation_failure(ledger, make_row):
    bad = make_row()
    del bad["provenance_ref"]
    with pytest.raises(LedgerValidationError) as excinfo:
        ledger.append([make_row(), bad])
    assert "provenance_ref" in str(excinfo.value)
    assert ledger.query() == []  # nothing stored from the batch


def test_append_rejects_run_record_agent_conflict(ledger, make_row):
    ledger.append([make_row(run_id="run-X", agent="agent-a")])
    with pytest.raises(LedgerValidationError, match="agent"):
        ledger.append([make_row(run_id="run-X", agent="agent-b")])
    assert len(ledger.query()) == 1


def test_append_to_existing_run_by_same_agent_is_allowed(ledger, make_row):
    ledger.append([make_row(run_id="run-X", agent="agent-a")])
    ledger.append([make_row(run_id="run-X", agent="agent-a")])
    assert len(ledger.query()) == 2


# ---------------------------------------------------------------------------
# Scenario: inference is distinguishable from measurement
# ---------------------------------------------------------------------------


def test_direct_measurement_query_excludes_inferred_rows(ledger, make_row):
    (direct_id,) = ledger.append([make_row(outcome="active")])
    (inferred_id,) = ledger.append([_inferred_row(make_row, outcome="active")])

    assert inferred_id != direct_id

    direct_only = ledger.query({"evidence_type": "direct_measurement"})
    assert {r["id"] for r in direct_only} == {direct_id}

    all_rows = ledger.query()
    assert {r["id"] for r in all_rows} == {direct_id, inferred_id}

    inferred = ledger.query({"evidence_type": "inferred_by_homology"})[0]
    assert inferred["measured_on"] == CABDF1_BD2
    assert inferred["transfer_distance"]


# ---------------------------------------------------------------------------
# Scenario: threshold is re-applied after the fact
# ---------------------------------------------------------------------------


def test_threshold_requery_uses_stored_continuous_observable(ledger, make_row):
    """Fragments scored by CSP at a 0.04 ppm cutoff, re-queried at 0.03 ppm."""
    # Called "active" at the 0.04 ppm threshold in force.
    (hit_id,) = ledger.append([make_row(compound_id=ASPIRIN_INCHIKEY, value=0.045)])
    # Called "inactive" at 0.04 ppm, but its stored CSP passes a 0.03 ppm cutoff.
    (borderline_id,) = ledger.append(
        [
            make_row(
                compound_id=CAFFEINE_INCHIKEY,
                outcome="inactive",
                value=0.035,
            )
        ]
    )

    stored = {r["compound_id"]: r for r in ledger.query()}
    assert stored[ASPIRIN_INCHIKEY]["threshold_value"] == 0.04
    assert stored[ASPIRIN_INCHIKEY]["threshold_comparator"] == ">="
    assert stored[CAFFEINE_INCHIKEY]["outcome"] == "inactive"

    # The recorded call at the threshold in force:
    assert {r["compound_id"] for r in ledger.query({"outcome": "active"})} == {
        ASPIRIN_INCHIKEY
    }

    # Re-applying a 0.03 ppm cutoff to the stored observables — no re-ingest.
    revised = ledger.query(
        {"assay_observable": "CSP", "units": "ppm", "value_gte": 0.03}
    )
    assert {r["compound_id"] for r in revised} == {
        ASPIRIN_INCHIKEY,
        CAFFEINE_INCHIKEY,
    }
    assert {r["id"] for r in revised} == {hit_id, borderline_id}


# ---------------------------------------------------------------------------
# Scenario: library-implied inactives are never pooled with measured inactives
# ---------------------------------------------------------------------------


def test_inactive_aggregate_buckets_never_pool_evidence_types(ledger, make_row):
    ledger.append(
        [
            make_row(outcome="inactive", value=0.005),  # measured inactive
            make_row(
                evidence_type="library_implied_inactive",
                outcome="inactive",
                value=None,
                units=None,
                threshold_value=None,
                threshold_comparator=None,
                assay_method="vendor catalogue",
                assay_observable="not tested in library",
                provenance_kind="doi",
                provenance_ref="10.1000/vendor.catalogue",
            ),
        ]
    )

    counts = ledger.outcome_counts({"compound_id": ASPIRIN_INCHIKEY})
    assert counts == {
        "direct_measurement": {"inactive": 1},
        "library_implied_inactive": {"inactive": 1},
    }
    # The two classes are separate buckets — there is no pooled "inactive" figure.
    assert counts["direct_measurement"]["inactive"] == 1
    assert counts["library_implied_inactive"]["inactive"] == 1
    assert set(counts) == {"direct_measurement", "library_implied_inactive"}


# ---------------------------------------------------------------------------
# Scenario: superseded rows remain visible as history
# ---------------------------------------------------------------------------


def test_supersession_marks_history_and_shifts_current_best(ledger, make_row):
    (old_id,) = ledger.append(
        [
            make_row(
                outcome="active",
                value=0.045,
                confidence_reason="single-concentration screen hit",
            )
        ]
    )
    # A higher-quality follow-up contradicts the call.
    new_id = ledger.supersede(
        old_id,
        make_row(
            outcome="inactive",
            value=0.01,
            confidence_reason="dose-response retest: no binding",
            run_id="run-2026-10-31-003",
        ),
    )

    assert new_id != old_id

    # Default queries show only the current-best evidence.
    current = ledger.query()
    assert [r["id"] for r in current] == [new_id]
    assert current[0]["outcome"] == "inactive"

    # The superseded row is still retrievable and points to the newer row.
    history = ledger.query(include_superseded=True)
    assert {r["id"] for r in history} == {old_id, new_id}
    old = next(r for r in history if r["id"] == old_id)
    assert old["superseded_by"] == new_id
    assert old["outcome"] == "active"  # history is not rewritten

    old_direct = ledger.query({"id": old_id}, include_superseded=True)
    assert old_direct[0]["superseded_by"] == new_id

    # Aggregates follow the current-best view by default.
    assert ledger.outcome_counts() == {"direct_measurement": {"inactive": 1}}


def test_supersede_rejects_already_superseded_row(ledger, make_row):
    (old_id,) = ledger.append([make_row()])
    ledger.supersede(old_id, make_row(run_id="run-2"))
    with pytest.raises(LedgerError, match="already superseded"):
        ledger.supersede(old_id, make_row(run_id="run-3"))


def test_supersede_rejects_missing_row(ledger, make_row):
    with pytest.raises(LedgerError, match="row not found"):
        ledger.supersede("no-such-id", make_row())


def test_supersede_validates_new_row_atomically(ledger, make_row):
    (old_id,) = ledger.append([make_row()])
    bad = make_row()
    del bad["agent"]
    with pytest.raises(LedgerValidationError, match="agent"):
        ledger.supersede(old_id, bad)
    # Nothing changed: old row is neither replaced nor marked superseded.
    assert ledger.query() == [ledger.query(include_superseded=True)[0]]
    assert ledger.query()[0]["superseded_by"] is None


# ---------------------------------------------------------------------------
# Scenario: rows without provenance are rejected
# ---------------------------------------------------------------------------


def test_append_rejects_row_without_provenance_and_stores_nothing(ledger, make_row):
    bad = make_row()
    del bad["provenance_kind"]
    del bad["provenance_ref"]
    with pytest.raises(LedgerValidationError) as excinfo:
        ledger.append([bad])
    message = str(excinfo.value)
    assert "provenance_kind" in message
    assert "provenance_ref" in message
    assert ledger.query() == []


def test_append_rejects_row_without_writing_agent_and_stores_nothing(ledger, make_row):
    bad = make_row()
    del bad["agent"]
    with pytest.raises(LedgerValidationError, match="agent"):
        ledger.append([bad])
    assert ledger.query() == []

    bad = make_row()
    del bad["run_id"]
    with pytest.raises(LedgerValidationError, match="run_id"):
        ledger.append([bad])
    assert ledger.query() == []


# ---------------------------------------------------------------------------
# query filter semantics
# ---------------------------------------------------------------------------


def test_unknown_filter_is_rejected(ledger):
    with pytest.raises(LedgerError, match="unknown filter"):
        ledger.query({"mol_weight": 300})


def test_list_filter_matches_any_value(ledger, make_row):
    ledger.append(
        [
            make_row(compound_id=ASPIRIN_INCHIKEY),
            make_row(compound_id=CAFFEINE_INCHIKEY, outcome="inactive", value=0.01),
        ]
    )
    rows = ledger.query({"compound_id": [ASPIRIN_INCHIKEY, CAFFEINE_INCHIKEY]})
    assert len(rows) == 2
    rows = ledger.query({"compound_id": []})
    assert rows == []
