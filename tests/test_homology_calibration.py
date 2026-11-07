from __future__ import annotations

import copy

import pytest

from bromodomain_triage.homology.artefacts import (
    CALIBRATION_RULE_VERSION,
    UNCALIBRATED_REASON,
    awaiting_calibration_status,
    content_hash,
    read_json,
    validate_calibration_status,
    validate_transfer_record,
)
from bromodomain_triage.homology.calibration import (
    build_calibration_status,
    derive_hit_call,
    scale_confidence,
    summarize_paired_screen,
    write_calibration_status,
)
from bromodomain_triage.homology.errors import ArtefactValidationError, CalibrationError
from tests.test_homology_transfer import _transfer

ALBICANS = "Candida albicans"
AURIS = "Candida auris"
LIBRARY = "synthetic-test-library-only"
SOURCE = "P12345:1-20"
CLAIMED = "Q12345:101-120"


def _compound(index):
    letter = chr(ord("A") + index)
    return f"{letter * 14}-{letter * 10}-{letter}"


def _observation(index, organism, value=0.6, **overrides):
    row = {
        "compound_id": _compound(index),
        "organism": organism,
        "library_id": LIBRARY,
        "source_target_domain_id": SOURCE,
        "claimed_target_domain_id": CLAIMED,
        "value": value,
        "units": "synthetic-unit",
        "threshold_value": 0.5,
        "threshold_comparator": ">=",
        "definitive_call_eligible": True,
    }
    row.update(overrides)
    return row


def _observations(include_anchor=True):
    rows = []
    if include_anchor:
        for index, values in enumerate(((0.6, 0.7), (0.1, 0.2), (0.8, 0.1), (0.9, 0.8))):
            rows.extend((_observation(index, ALBICANS, values[0]), _observation(index, AURIS, values[1])))
    # One missing organism, one inconclusive pair, one threshold-missing pair.
    rows.append(_observation(4, ALBICANS, 0.7))
    rows.extend((
        _observation(5, ALBICANS, None, units=None, definitive_call_eligible=False),
        _observation(5, AURIS, 0.7),
        _observation(6, ALBICANS, 0.7, threshold_value=None, threshold_comparator=None),
        _observation(6, AURIS, 0.7),
    ))
    # Different library/domain scope is retained as an exclusion, never paired.
    for organism in (ALBICANS, AURIS):
        rows.append(_observation(7, organism, 0.7, library_id="other-synthetic-library"))
        rows.append(_observation(8, organism, 0.7, claimed_target_domain_id="R12345:1-20"))
    return rows


def _summary(pair_id="observed-synthetic-pair", similarity=0.9, observations=None):
    return summarize_paired_screen(
        pair_id=pair_id,
        similarity=similarity,
        library_id=LIBRARY,
        source_target_domain_id=SOURCE,
        claimed_target_domain_id=CLAIMED,
        observations=_observations() if observations is None else observations,
        whole_domain_context={
            "source": "synthetic source-context test",
            "source_reported": 0.74,
            "computed": {"identity": 83 / 112, "match_count": 83, "comparable_count": 112},
        },
    )


def test_paired_hit_calls_counts_agreement_and_separate_exclusions():
    summary = _summary()
    assert summary["observed_row_count"] == 17
    assert summary["paired_definitive_count"] == 4
    assert summary["both_active"] == 2
    assert summary["both_inactive"] == 1
    assert summary["source_active_target_inactive"] == 1
    assert summary["source_inactive_target_active"] == 0
    assert summary["one_active_one_inactive"] == 1
    assert summary["agreement_numerator"] == 3
    assert summary["agreement"] == 0.75
    assert summary["Candida albicans_active"] == 3
    assert summary["Candida albicans_inactive"] == 1
    assert summary["Candida auris_active"] == 2
    assert summary["Candida auris_inactive"] == 2
    assert summary["unpaired_compound_count"] == 1
    assert summary["paired_inconclusive_compound_count"] == 1
    assert summary["threshold_missing_compound_count"] == 1
    assert summary["mismatched_library_observation_count"] == 2
    assert summary["mismatched_domain_observation_count"] == 2
    assert summary["paired_definitive_compound_ids"] == [_compound(index) for index in range(4)]
    assert summary["whole_domain_context"]["source_reported"] == 0.74
    assert summary["whole_domain_context"]["computed"]["match_count"] == 83


def test_mismatched_compound_identities_are_unpaired_not_inactive():
    rows = [_observation(9, ALBICANS, 0.1), _observation(10, AURIS, 0.1)]
    summary = _summary(observations=rows)
    assert summary["paired_definitive_count"] == 0
    assert summary["agreement"] is None
    assert summary["unpaired_compound_count"] == 2
    assert summary["unpaired_compound_ids"] == [_compound(9), _compound(10)]
    assert summary["both_inactive"] == 0


def test_two_organism_exclusion_reasons_are_both_retained():
    rows = [
        _observation(9, ALBICANS, None, units=None, definitive_call_eligible=False),
        _observation(9, AURIS, threshold_value=None, threshold_comparator=None),
    ]
    summary = _summary(observations=rows)
    assert summary["paired_definitive_count"] == 0
    assert summary["paired_inconclusive_compound_count"] == 1
    assert summary["threshold_missing_compound_count"] == 1


@pytest.mark.parametrize("value, comparator, expected", [
    (0.5, ">=", "active"),
    (0.5, ">", "inactive"),
    (0.5, "<=", "active"),
    (0.5, "<", "inactive"),
    (0.5, "==", "active"),
])
def test_hit_calls_use_each_stated_threshold_without_promoting_missing_values(value, comparator, expected):
    row = _observation(0, ALBICANS, value, threshold_comparator=comparator)
    assert derive_hit_call(row) == (expected, None)
    missing = dict(row, threshold_value=None, threshold_comparator=None)
    assert derive_hit_call(missing) == (None, "threshold_missing")
    inconclusive = dict(row, definitive_call_eligible=False, value=999.0)
    assert derive_hit_call(inconclusive) == (None, "inconclusive")


def test_invalid_duplicate_and_unknown_comparator_inputs_fail_loudly():
    with pytest.raises(CalibrationError, match="unsupported threshold comparator"):
        derive_hit_call(_observation(0, ALBICANS, threshold_comparator="!="))
    with pytest.raises(CalibrationError, match="duplicate paired-screen observation"):
        _summary(observations=[_observation(0, ALBICANS), _observation(0, ALBICANS)])
    with pytest.raises(CalibrationError, match="standardised InChIKey"):
        _summary(observations=[_observation(0, ALBICANS, compound_id="not-standardised")])


def test_highest_similarity_anchor_pair_id_tie_and_deterministic_calibration_id():
    high_z = _summary(pair_id="z-synthetic-pair", similarity=0.9)
    high_a = _summary(pair_id="a-synthetic-pair", similarity=0.9)
    low = _summary(pair_id="low-similarity", similarity=0.5)
    status = build_calibration_status([high_z, low, high_a])
    validate_calibration_status(status)
    assert status["anchor"]["pair_id"] == "a-synthetic-pair"
    assert status["anchor"]["anchor_numerator"] == 3
    assert status["anchor"]["anchor_denominator"] == 4
    assert status["anchor"]["formula_version"] == CALIBRATION_RULE_VERSION
    assert status["calibration_id"] == build_calibration_status([high_a, high_z, low])["calibration_id"]
    assert len(status["candidates"]) == 3

    assert scale_confidence(status, 0.0)["confidence_value"] == 0.0
    below = scale_confidence(status, 0.45)
    assert below["confidence_value"] == 0.375
    assert below["anchor_numerator"] == 3
    assert below["anchor_denominator"] == 4
    assert below["library_id"] == LIBRARY
    assert scale_confidence(status, 0.9)["confidence_value"] == 0.75
    assert scale_confidence(status, 1.0)["confidence_value"] == 0.75  # conservative cap
    values = [scale_confidence(status, similarity)["confidence_value"] for similarity in (0, .2, .4, .6, .8, .9, 1)]
    assert values == sorted(values)


def test_observed_anchor_scales_other_transfer_domains_and_retains_anchor_scope():
    status = build_calibration_status([_summary()])
    record = _transfer(
        ["ALA"] * 20,
        ["ALA"] * 7 + ["SER"] * 13,
        source_accession="R12345",
        target_accession="S12345",
        calibration_status=status,
    )
    assert record["source_target"]["target_domain_id"] == "R12345:1-20"
    assert record["claimed_target"]["target_domain_id"] == "S12345:101-120"
    assert {record["source_target"]["target_domain_id"], record["claimed_target"]["target_domain_id"]}.isdisjoint(
        {status["anchor"]["source_target_domain_id"], status["anchor"]["claimed_target_domain_id"]}
    )
    validate_transfer_record(record)
    expected = scale_confidence(status, record["transfer_similarity"])
    assert expected["confidence_value"] is not None
    assert record["confidence_value"] == expected["confidence_value"]
    assert 0.0 < record["confidence_value"] < status["anchor"]["agreement"]
    assert record["confidence_scale"]["source_target_domain_id"] == SOURCE
    assert record["confidence_scale"]["claimed_target_domain_id"] == CLAIMED
    assert record["confidence_scale"]["library_id"] == LIBRARY

    # The anchor ids are immutable provenance, but need not equal the new
    # transfer's domains. Unrehashed hand edits are still rejected outright.
    for field in ("source_target_domain_id", "claimed_target_domain_id"):
        tampered = copy.deepcopy(record)
        tampered["confidence_scale"][field] = "hand-tampered-anchor-id"
        with pytest.raises(ArtefactValidationError, match="record_hash does not match immutable content"):
            validate_transfer_record(tampered)


def test_zero_denominator_or_zero_similarity_cannot_create_anchor():
    no_pairs = _summary(observations=[_observation(4, ALBICANS)])
    assert no_pairs["paired_definitive_count"] == 0
    with pytest.raises(CalibrationError, match="calibration_anchor_unavailable"):
        build_calibration_status([no_pairs])
    with pytest.raises(CalibrationError, match="calibration_anchor_unavailable"):
        build_calibration_status([_summary(similarity=0.0)])
    with pytest.raises(CalibrationError, match="unique stable pair_id"):
        build_calibration_status([_summary(), _summary()])


def test_synthetic_observed_anchor_scales_transfer_value_only_when_explicitly_supplied():
    status = build_calibration_status([_summary()])
    calibrated = _transfer(["ALA"] * 20, ["ALA"] * 7 + ["SER"] * 13, calibration_status=status)
    assert calibrated["calibration_id"] == status["calibration_id"]
    assert "uncalibrated" not in calibrated["confidence_reason"]
    expected = scale_confidence(status, calibrated["transfer_similarity"])
    assert calibrated["confidence_value"] == expected["confidence_value"]
    assert calibrated["confidence_scale"]["anchor_numerator"] == 3
    assert calibrated["confidence_scale"]["formula_version"] == CALIBRATION_RULE_VERSION

    # Without a real supplied calibration, status/ids are absent and confidence remains null.
    uncalibrated = _transfer(["ALA"] * 20, ["ALA"] * 7 + ["SER"] * 13)
    assert uncalibrated["calibration_id"] is None
    assert uncalibrated["confidence_value"] is None
    assert uncalibrated["confidence_reason"] == UNCALIBRATED_REASON
    with pytest.raises(CalibrationError, match="awaiting_paired_screen"):
        scale_confidence(build_calibration_status([]), 0.5)


@pytest.mark.parametrize("mutate, message", [
    (lambda d: d.pop("confidence_scale"), "confidence_scale"),
    (lambda d: d.update(confidence_scale=None), "expected an object"),
    (lambda d: d["confidence_scale"].update(calibration_id="wrong"), "id/scale linkage mismatch"),
    (lambda d: d["confidence_scale"].update(similarity=0.1), "value/linkage mismatch"),
    (lambda d: d["confidence_scale"].update(confidence_value=0.1), "value/linkage mismatch"),
    (lambda d: d["confidence_scale"].update(formula_version="wrong"), "unsupported calibrated-confidence rule"),
    (lambda d: d["confidence_scale"].update(anchor_agreement=1.0), "invalid anchor counts"),
    (lambda d: d["confidence_scale"].update(source_target_domain_id=""), "source_target_domain_id must be a non-empty string"),
])
def test_calibrated_transfer_confidence_linkage_is_immutable_and_coherent(mutate, message):
    status = build_calibration_status([_summary()])
    record = _transfer(["ALA"] * 20, ["ALA"] * 7 + ["SER"] * 13, calibration_status=status)
    validate_transfer_record(record)
    mutate(record)
    record["record_hash"] = content_hash(record)
    with pytest.raises(ArtefactValidationError, match=message):
        validate_transfer_record(record)


def test_committed_calibration_status_is_awaiting_and_never_a_synthetic_observation(tmp_path):
    path = "data/homology/calibration_status.json"
    document = read_json(path, validate_calibration_status)
    assert document == awaiting_calibration_status()
    assert document["status"] == "awaiting_paired_screen"
    assert document["calibration_id"] is None
    assert document["anchor"] is None
    assert not (set(document) & {
        "observations", "candidates", "observed_count", "paired_definitive_count",
        "agreement", "both_active", "both_inactive",
    })
    assert "synthetic" not in str(document).lower()
    rewritten = tmp_path / "calibration_status.json"
    first = write_calibration_status(document, rewritten)
    second = write_calibration_status(awaiting_calibration_status(), rewritten)
    assert first == second == rewritten.read_bytes()
