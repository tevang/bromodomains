"""Offline tests of the pActivity normalisation (tasks 2.1/2.2): the
spec scenarios plus the rejection table — all pure, no network."""

from __future__ import annotations

import pytest

from bromodomain_triage.bioactivity.pactivity import (
    PACTIVITY_RULES_VERSION,
    normalise_pactivity,
    outcome_call,
)


def test_rules_version_is_versioned():
    assert PACTIVITY_RULES_VERSION.startswith("pactivity_v")


def test_spec_scenario_active_at_10_rejected_with_reason():
    """Spec scenario "Unresolvable unit": a value with no unit is
    rejected with a logged machine-readable reason, never guessed."""
    norm = normalise_pactivity("10", None, "IC50", "=")
    assert norm.pactivity is None
    assert norm.rejection == "missing_unit"


def test_missing_value_is_classification_only():
    norm = normalise_pactivity(None, None, None, None)
    assert norm.pactivity is None
    assert norm.rejection == "missing_value"


def test_convertible_units_share_one_scale():
    """Spec scenario: IC50 = 1 µM and Ki = 10 nM normalise to pActivity
    6.0 and 8.0 on the same scale."""
    ic50 = normalise_pactivity("1", "µM", "IC50", "=")
    ki = normalise_pactivity("10", "nM", "Ki", "=")
    assert ic50.pactivity == pytest.approx(6.0)
    assert ki.pactivity == pytest.approx(8.0)
    assert ic50.basis == ki.basis == "molar_conversion"
    # ASCII and Greek-mu micro spellings both convert
    assert normalise_pactivity("1", "uM", "IC50", "=").pactivity == pytest.approx(6.0)
    assert normalise_pactivity("1", "μM", "IC50", "=").pactivity == pytest.approx(6.0)
    assert normalise_pactivity("1", "mM", "IC50", "=").pactivity == pytest.approx(3.0)
    assert normalise_pactivity("1", "M", "Kd", "=").pactivity == pytest.approx(0.0)
    assert normalise_pactivity("1", "pM", "Kd", "=").pactivity == pytest.approx(12.0)


def test_pre_normalised_pchembl_accepted_as_is():
    norm = normalise_pactivity("7.81", None, "pChEMBL", "=")
    assert norm.pactivity == pytest.approx(7.81)
    assert norm.basis == "pre_normalised"


def test_pre_normalised_with_units_is_a_conflict():
    norm = normalise_pactivity("7.81", "nM", "pChEMBL", "=")
    assert norm.pactivity is None
    assert norm.rejection == "conflicting_type_unit:pChEMBL/nM"


@pytest.mark.parametrize("units", ["%", "ratio", "counts"])
def test_non_molar_units_rejected(units):
    norm = normalise_pactivity("50", units, "Inhibition", "=")
    assert norm.pactivity is None
    assert norm.rejection == f"non_molar_unit:{units}"


def test_non_molar_type_with_molar_unit_is_a_conflict():
    norm = normalise_pactivity("50", "nM", "% Inhibition", "=")
    assert norm.pactivity is None
    assert norm.rejection.startswith("conflicting_type_unit:")


def test_unparsable_and_nonpositive_values_rejected():
    assert normalise_pactivity("abc", "nM", "IC50", "=").rejection.startswith(
        "unparsable_value:"
    )
    assert normalise_pactivity("0", "nM", "IC50", "=").rejection.startswith(
        "unparsable_value:"
    )
    assert normalise_pactivity("-5", "nM", "IC50", "=").rejection.startswith(
        "unparsable_value:"
    )


def test_unknown_relation_rejected():
    norm = normalise_pactivity("10", "nM", "IC50", "approx")
    assert norm.pactivity is None
    assert norm.rejection == "unknown_relation:approx"


def test_gt_bounded_record_is_never_active():
    """Decision 5: a ``> 100 µM`` record certifies inactive versus the
    standard call rule — never an active call."""
    assert outcome_call(3.5, ">", None) == "inactive"
    assert outcome_call(7.0, ">", None) == "inconclusive"  # never "active"
    assert outcome_call(7.0, ">", "active") != "active"


def test_lt_bounded_record_certifies_active_not_inactive():
    assert outcome_call(7.0, "<", None) == "active"
    assert outcome_call(5.0, "<", None) == "inconclusive"


def test_point_relation_calls_both_ways():
    assert outcome_call(6.0, "=", None) == "active"
    assert outcome_call(5.99, "=", None) == "inactive"
    assert outcome_call(6.0, "~", None) == "active"


def test_explicitly_inactive_classified_stays_inactive():
    assert outcome_call(7.0, "=", "inactive") == "inactive"
    assert outcome_call(None, None, "inactive") == "inactive"
    assert outcome_call(None, None, None) == "inconclusive"


def test_unicode_bound_relations_accepted_and_normalised():
    """F11 (review round 1): the Unicode relation glyphs ``≤`` / ``≥``
    listed in design decision 5 are accepted verbatim and carry the
    ASCII bound semantics — never rejected as ``unknown_relation``."""
    assert normalise_pactivity("10", "nM", "IC50", "≤").pactivity == pytest.approx(8.0)
    assert normalise_pactivity("10", "nM", "IC50", "≥").pactivity == pytest.approx(8.0)
    # ≤ bounds the concentration from above: potency is AT LEAST the
    # point value — active can be certified, inactive never.
    assert outcome_call(7.0, "≤", None) == "active"
    assert outcome_call(5.0, "≤", None) == "inconclusive"
    # ≥ bounds it from below: potency is AT MOST the point value —
    # a "≥ 100 µM" record certifies inactive, never an active call.
    assert outcome_call(5.0, "≥", None) == "inactive"
    assert outcome_call(7.0, "≥", None) == "inconclusive"


def test_unicode_relations_carry_over_to_the_store_contract():
    """F11: the store write-path validation accepts the verbatim
    Unicode glyphs (``reported_relation`` is preserved verbatim)."""
    from bromodomain_triage.bioactivity.store import RELATIONS

    assert "≤" in RELATIONS and "≥" in RELATIONS
