from __future__ import annotations

import json
from copy import deepcopy

from bromodomain_triage.homology.artefacts import (
    awaiting_calibration_status, content_hash, read_jsonl,
    validate_calibration_status, validate_transfer_record, write_json,
)
from bromodomain_triage.homology.calibration import summarize_paired_screen
from bromodomain_triage.validation.calibration import (
    comparison_from_validated_candidate, report_calibration,
)

COMPOUNDS = ("AAAAAAAAAAAAAA-AAAAAAAAAA-A", "BBBBBBBBBBBBBB-BBBBBBBBBB-B")
DOMAINS = ("Q6PL18:980-1094", "Q92793:1084-1194")


def _observation(compound, organism, *, value=0.1, library="paired-library-v1", source=None, claimed=None):
    return {
        "compound_id": compound, "organism": organism, "value": value, "units": "uM",
        "threshold_value": 1.0, "threshold_comparator": "<=", "definitive_call_eligible": True,
        "library_id": library, "source_target_domain_id": source or DOMAINS[0],
        "claimed_target_domain_id": claimed or DOMAINS[1],
    }


def _candidate():
    observations = []
    for index, compound in enumerate(COMPOUNDS):
        for organism in ("Candida albicans", "Candida auris"):
            observations.append(_observation(compound, organism, value=0.1 if index == 0 else 5.0))
    observations.extend([
        _observation("CCCCCCCCCCCCCC-CCCCCCCCCC-C", "Candida albicans"),
        _observation("AAAAAAAAAAAAAA-AAAAAAAAAA-A", "Candida albicans", library="other-library"),
    ])
    transfer = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    return summarize_paired_screen(
        pair_id="candida-paired-test-v1", similarity=transfer["transfer_similarity"],
        library_id="paired-library-v1", source_target_domain_id=DOMAINS[0],
        claimed_target_domain_id=DOMAINS[1], observations=observations,
    )


def test_real_committed_calibration_remains_awaiting_with_null_numeric_comparisons():
    before_status = open("data/homology/calibration_status.json", "rb").read()
    before_transfer = open("data/homology/transfer_records.jsonl", "rb").read()
    report = report_calibration("data/homology")
    assert report.status == "awaiting_paired_screen"
    assert report.comparisons == ()
    assert "no paired Candida" in report.reason
    assert set(report.input_hashes) == {"calibration_status.json", "transfer_records.jsonl"}
    assert open("data/homology/calibration_status.json", "rb").read() == before_status
    assert open("data/homology/transfer_records.jsonl", "rb").read() == before_transfer


def test_measured_agreement_exclusions_and_transfer_similarity_remain_distinct():
    candidate = _candidate()
    transfer = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    comparison = comparison_from_validated_candidate(candidate, [transfer])
    assert comparison.status == "measured"
    assert comparison.paired_definitive_count == comparison.agreement_denominator == 2
    assert comparison.agreement_numerator == 2
    assert comparison.observed_hit_call_agreement == 1.0
    assert comparison.transfer_similarity == transfer["transfer_similarity"]
    assert comparison.exclusions.unpaired == 1
    assert comparison.exclusions.mismatched_library == 1
    assert comparison.calibrated_confidence is None


def test_real_candidate_calibrated_confidence_is_linked_not_invented():
    candidate = _candidate()
    transfer = deepcopy(read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0])
    # Synthetic unit-only calibrated representation; the real acceptance above
    # never constructs this and remains explicitly awaiting.
    transfer["calibration_id"] = "synthetic-unit-calibration-id"
    transfer["confidence_value"] = 0.5
    transfer["confidence_scale"] = {
        "library_id": candidate["library_id"],
        "source_target_domain_id": candidate["source_target_domain_id"],
        "claimed_target_domain_id": candidate["claimed_target_domain_id"],
    }
    report = comparison_from_validated_candidate(candidate, [transfer])
    assert report.calibrated_confidence == 0.5
    assert report.calibration_id == "synthetic-unit-calibration-id"


def test_missing_transfer_and_zero_denominator_have_explicit_distinct_reasons():
    candidate = _candidate()
    missing = comparison_from_validated_candidate(candidate, [])
    assert missing.status == "unavailable"
    assert missing.unavailable_reason == "no_applicable_transfer_record"
    assert missing.agreement_denominator == 2
    assert missing.transfer_similarity is None
    zero = summarize_paired_screen(
        pair_id="zero-real-denominator", similarity=0.5, library_id="paired-library-v1",
        source_target_domain_id=DOMAINS[0], claimed_target_domain_id=DOMAINS[1], observations=[],
    )
    absent = comparison_from_validated_candidate(zero, [])
    assert absent.paired_definitive_count == absent.agreement_denominator == 0
    assert absent.observed_hit_call_agreement is None
    assert absent.unavailable_reason == "zero_paired_definitive_observations;no_applicable_transfer_record"


def test_real_zero_denominator_keeps_zero_and_null_agreement_with_applicable_transfer():
    zero = summarize_paired_screen(
        pair_id="zero-real-denominator", similarity=0.5, library_id="paired-library-v1",
        source_target_domain_id=DOMAINS[0], claimed_target_domain_id=DOMAINS[1], observations=[],
    )
    transfer = read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0]
    zero["similarity"] = transfer["transfer_similarity"]
    comparison = comparison_from_validated_candidate(zero, [transfer])
    assert comparison.paired_definitive_count == comparison.agreement_denominator == 0
    assert comparison.agreement_numerator == 0
    assert comparison.observed_hit_call_agreement is None
    assert comparison.unavailable_reason == "zero_paired_definitive_observations"
    assert comparison.transfer_similarity == transfer["transfer_similarity"]


def test_candida_transfer_without_paired_candidate_is_enumerated_with_null_observations(tmp_path):
    transfer = deepcopy(read_jsonl("data/homology/transfer_records.jsonl", validate_transfer_record)[0])
    # Unit-only organism identities make this real-schema transfer an applicable
    # Candida orthologue pair. No observation or paired candidate is constructed.
    transfer["source_target"]["organism"] = "Candida albicans"
    transfer["claimed_target"]["organism"] = "Candida auris"
    transfer["record_hash"] = content_hash(transfer)
    write_json(tmp_path / "calibration_status.json", awaiting_calibration_status(), validate_calibration_status)
    (tmp_path / "transfer_records.jsonl").write_text(
        json.dumps(transfer, sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8",
    )

    report = report_calibration(tmp_path)
    assert report.status == "awaiting_paired_screen"
    assert len(report.comparisons) == 1
    comparison = report.comparisons[0]
    assert comparison.pair_id == f"transfer:{transfer['record_hash']}"
    assert comparison.library_id is None
    assert comparison.unavailable_reason == "no_real_paired_observations"
    assert comparison.paired_definitive_count is None
    assert comparison.agreement_numerator is comparison.agreement_denominator is None
    assert comparison.observed_hit_call_agreement is None
    assert comparison.transfer_similarity == transfer["transfer_similarity"]
    assert comparison.calibrated_confidence is None
    assert all(
        getattr(comparison.exclusions, name) is None for name in (
            "unpaired", "inconclusive", "threshold_missing", "mismatched_library", "mismatched_domain",
        )
    )
