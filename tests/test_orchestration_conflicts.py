"""Exact experimental-key review, correction and decision tests."""
from __future__ import annotations

from dataclasses import replace

import pytest

from bromodomain_triage.orchestration.conflicts import apply_correction, apply_decision, detect_conflicts
from bromodomain_triage.orchestration.errors import ConflictError
from bromodomain_triage.orchestration.models import (
    POLICY_MANUAL_ONLY,
    Correction,
    CuratorDecision,
    content_key,
)


def _context(row):
    row = dict(row)
    row["infra_note"] = (row.get("infra_note", "") + " experimental_context=ctx1").strip()
    return row


def test_independent_same_key_disagreement_stays_current_until_curator_decision(ledger, make_row):
    first_id, second_id = ledger.append([
        _context(make_row(provenance_ref="source:A", outcome="active")),
        _context(make_row(provenance_ref="source:B", outcome="inactive", value=0.01)),
    ])
    history = {row["id"]: row for row in ledger.query()}
    (conflict,) = detect_conflicts(list(history.values()))
    assert conflict.status == "manual_review_required"
    assert len(ledger.query()) == 2
    decision = CuratorDecision(
        decision_id="decision-exact-1", decision_run_id="decision-run-1",
        policy_version="manual_review_with_corrections.v1", winner_row_id=first_id,
        participant_row_ids=(first_id, second_id),
        participant_content_keys=(content_key(history[first_id]), content_key(history[second_id])),
        curator_identity="curator@example.test", decided_at="2026-11-12T00:00:00+00:00",
        rationale="inspect the common raw trace; the active call is the validated observation",
    )
    applied = apply_decision(ledger, decision)
    assert applied.operation == "decision_winner" and not applied.replayed
    assert len(ledger.query()) == 1
    replay = apply_decision(ledger, decision)
    assert replay.replayed and replay.winner_row_id == applied.winner_row_id
    history_after = {row["id"]: row for row in ledger.query(include_superseded=True)}
    assert len(history_after) == 3
    assert history_after[first_id]["superseded_by"] == applied.winner_row_id
    assert history_after[second_id]["superseded_by"] == applied.winner_row_id
    assert ledger.get_run(decision.decision_run_id)["agent"] == "curator:curator@example.test"


def test_numeric_agreement_different_assays_and_missing_context_do_not_arbitrate(ledger, make_row):
    first = _context(make_row(provenance_ref="source:A", value=0.2))
    second = _context(make_row(provenance_ref="source:B", value=0.21))
    third = _context(make_row(provenance_ref="source:ITC", outcome="inactive", value=0.01, assay_method="ITC"))
    ledger.append([first, second, third])
    assert detect_conflicts(ledger.query()) == ()
    missing = dict(first)
    missing["infra_note"] = "no context token"
    missing["run_id"] = "second-run"
    (missing_id,) = ledger.append([missing])
    with pytest.raises(ConflictError, match="context"):
        decision = CuratorDecision(
            decision_id="bad-missing-context", decision_run_id="bad-run",
            policy_version="manual_review_with_corrections.v1", winner_row_id=missing_id,
            participant_row_ids=(missing_id,), participant_content_keys=(content_key(missing),),
            curator_identity="curator", decided_at="2026-11-12T00:00:00+00:00", rationale="invalid",
        )
        apply_decision(ledger, decision)


def test_nmr_itc_and_inference_cross_key_decisions_are_refused_without_mutation(ledger, make_row):
    first_id, second_id = ledger.append([
        _context(make_row(provenance_ref="source:NMR", assay_method="NMR-CSP")),
        _context(make_row(provenance_ref="source:ITC", assay_method="ITC", outcome="inactive", value=0.01)),
    ])
    rows = {row["id"]: row for row in ledger.query()}
    decision = CuratorDecision(
        decision_id="cross-assay", decision_run_id="cross-assay-run",
        policy_version="manual_review_with_corrections.v1", winner_row_id=first_id,
        participant_row_ids=(first_id, second_id),
        participant_content_keys=(content_key(rows[first_id]), content_key(rows[second_id])),
        curator_identity="curator", decided_at="2026-11-12T00:00:00+00:00", rationale="forbidden cross-assay arbitration",
    )
    with pytest.raises(ConflictError, match="cross-key"):
        apply_decision(ledger, decision)
    assert len(ledger.query()) == 2


def test_same_observation_correction_and_manual_only_decision_replay(ledger, make_row):
    predecessor = _context(make_row(outcome="active", provenance_ref="plate:observation-1"))
    (predecessor_id,) = ledger.append([predecessor])
    replacement = _context(make_row(outcome="inactive", value=0.01, provenance_ref="plate:observation-1"))
    for key in ("agent", "run_id"):
        replacement.pop(key, None)
    correction = Correction(
        correction_id="correction-observation-1", predecessor_row_id=predecessor_id,
        expected_content_key=content_key(predecessor), replacement_row=replacement,
        rationale="curated plate-boundary correction on the same observation",
        correction_provenance={"curator_identity": "curator-1", "record": "local-review-1"},
    )
    applied = apply_correction(ledger, correction)
    assert applied.operation == "correction_winner"
    with LedgerCorrectionReplay(ledger) as replayed:
        replay = apply_correction(replayed, correction)
    assert replay.replayed and replay.winner_row_id == applied.winner_row_id
    history = {row["id"]: row for row in ledger.query(include_superseded=True)}
    assert history[predecessor_id]["superseded_by"] == applied.winner_row_id
    assert len(ledger.query()) == 1

    (other_id,) = ledger.append([_context(make_row(provenance_ref="plate:other"))])
    current = next(row for row in ledger.query() if row["id"] == other_id)
    other_replacement = dict(replacement)
    other_replacement["provenance_ref"] = current["provenance_ref"]
    conservative = replace(
        correction, correction_id="other-correction", predecessor_row_id=other_id,
        expected_content_key=content_key(current), replacement_row=other_replacement,
        policy_version=POLICY_MANUAL_ONLY,
    )
    with pytest.raises(ConflictError, match="authorised curator decision"):
        apply_correction(ledger, conservative, expected_policy=POLICY_MANUAL_ONLY)
    decision = CuratorDecision(
        decision_id="authorise-other-correction", decision_run_id="decision-other-correction",
        policy_version=POLICY_MANUAL_ONLY, winner_row_id=other_id,
        participant_row_ids=(other_id,), participant_content_keys=(content_key(current),),
        curator_identity="curator-1", decided_at="2026-11-12T00:00:00+00:00",
        rationale="same observation correction approved", replacement_row=other_replacement,
    )
    result = apply_correction(ledger, conservative, decision=decision, expected_policy=POLICY_MANUAL_ONLY)
    assert result.operation == "correction_winner"


class LedgerCorrectionReplay:
    """Use a second canonical handle to prove replay does not rely on local state."""
    def __init__(self, ledger):
        self.path = ledger._path
    def __enter__(self):
        from bromodomain_triage.ledger import Ledger
        self.ledger = Ledger(self.path)
        return self.ledger
    def __exit__(self, *args):
        self.ledger.close()
