from __future__ import annotations

import copy
import hashlib
from pathlib import Path

import pytest

from bromodomain_triage.homology.artefacts import UNCALIBRATED_REASON, content_hash
from bromodomain_triage.homology.errors import ArtefactValidationError
from bromodomain_triage.homology.ledger import (
    build_inferred_ledger_row,
    write_homology_inferences,
)
from bromodomain_triage.ledger import LedgerValidationError
from bromodomain_triage.ledger.errors import LedgerError
from tests.test_homology_transfer import _transfer

TRIAGE_FILES = (
    Path("data/triage/hit_triage_report.csv"),
    Path("data/triage/hit_triage_dossier.md"),
)


def _stored_source(ledger, make_row, record, **overrides):
    source = record["source_target"]
    row = make_row(
        target_domain_id=source["target_domain_id"],
        target_sequence=source["domain_sequence"],
        measured_on=source["target_domain_id"],
        **overrides,
    )
    (row_id,) = ledger.append(row)
    return ledger.query({"id": row_id})[0]


def test_inferred_row_preserves_observation_provenance_precision_and_weakness(
    ledger, make_row,
):
    record = _transfer(["ALA"] * 4, ["ALA", "SER", None, "ALA"])
    source = _stored_source(ledger, make_row, record)
    direct_before = ledger.query({"id": source["id"]})[0]
    artefact_hashes_before = {
        path: hashlib.sha256(path.read_bytes()).hexdigest() for path in TRIAGE_FILES
    }

    report = write_homology_inferences(
        [{"source_row": source, "transfer_record": record}],
        ledger,
        run_id="homology-test-1",
    )
    assert len(report.written_ids) == 1
    inferred = ledger.query({"id": report.written_ids[0]})[0]
    assert inferred["evidence_type"] == "inferred_by_homology"
    assert inferred["target_domain_id"] == record["claimed_target"]["target_domain_id"]
    assert inferred["target_sequence"] == record["claimed_target"]["domain_sequence"]
    assert inferred["measured_on"] == record["source_target"]["target_domain_id"]
    for field in (
        "compound_id", "assay_method", "assay_observable", "outcome", "value", "units",
        "threshold_value", "threshold_comparator", "provenance_kind", "provenance_ref",
    ):
        assert inferred[field] == source[field]
    assert inferred["confidence_value"] is None
    assert inferred["confidence_reason"] == UNCALIBRATED_REASON
    assert inferred["transfer_distance"] == format(record["transfer_distance"], ".17g")
    assert float(inferred["transfer_distance"]) == record["transfer_distance"]
    assert f"transfer_record={record['record_hash']}" in inferred["infra_note"]
    assert f"source_row_id={source['id']}" in inferred["infra_note"]
    assert "transfer_rule=equal-seq-struct-v1" in inferred["infra_note"]
    assert "alignment_rule=famsa-family-v1" in inferred["infra_note"]
    assert "projection_rule=reference-column-projection-v1" in inferred["infra_note"]
    assert "calibration_rule=paired-orthologue-one-anchor-v1" in inferred["infra_note"]
    assert "calibration_id=uncalibrated" in inferred["infra_note"]
    assert f"S_seq={format(record['sequence']['component_S_seq'], '.17g')}" in inferred["infra_note"]

    # No distance threshold deletes this weak inference, and the direct query
    # still contains only the unchanged source measurement.
    assert ledger.query({"evidence_type": "inferred_by_homology"}) == [inferred]
    assert ledger.query({"evidence_type": "direct_measurement"}) == [direct_before]
    assert ledger.query({"id": source["id"]})[0] == direct_before
    assert artefact_hashes_before == {
        path: hashlib.sha256(path.read_bytes()).hexdigest() for path in TRIAGE_FILES
    }


@pytest.mark.parametrize("mutate, message", [
    (lambda d: d.pop("family_alignment_rule_version"), "family_alignment_rule_version"),
    (lambda d: d.pop("pocket_projection"), "pocket_projection"),
    (lambda d: d.pop("confidence_scale"), "confidence_scale"),
    (lambda d: d.update(family_alignment_rule_version="invented-rule"), "invalid family_alignment_rule_version"),
    (lambda d: d["pocket_projection"].update(rule_version="invented-rule"), "invalid rule_version"),
])
def test_ledger_refuses_recomputed_hash_records_with_missing_or_tampered_provenance(
    ledger, make_row, mutate, message,
):
    record = _transfer(["ALA"] * 4, ["ALA"] * 4)
    source = _stored_source(ledger, make_row, record)
    mutate(record)
    record["record_hash"] = content_hash(record)
    with pytest.raises(ArtefactValidationError, match=message):
        write_homology_inferences(
            [{"source_row": source, "transfer_record": record}],
            ledger,
            run_id="provenance-must-not-be-invented",
        )
    assert ledger.query({"evidence_type": "inferred_by_homology"}) == []


def test_replays_are_idempotent_and_superseded_rows_stay_superseded(ledger, make_row):
    record = _transfer(["ALA"] * 4, ["ALA"] * 4)
    source = _stored_source(ledger, make_row, record)
    request = {"source_row": source, "transfer_record": record}
    first = write_homology_inferences([request], ledger, run_id="homology-test-1")
    second = write_homology_inferences([request, request], ledger, run_id="homology-test-2")
    assert second.written_ids == []
    assert second.skipped == [
        {
            "source_row_id": source["id"],
            "claimed_target_domain_id": record["claimed_target"]["target_domain_id"],
            "transfer_record": record["record_hash"],
            "reason": "already_ledgered",
        },
        {
            "source_row_id": source["id"],
            "claimed_target_domain_id": record["claimed_target"]["target_domain_id"],
            "transfer_record": record["record_hash"],
            "reason": "already_ledgered",
        },
    ]
    assert len(ledger.query({"evidence_type": "inferred_by_homology"})) == 1

    inferred = ledger.query({"id": first.written_ids[0]})[0]
    replacement = build_inferred_ledger_row(
        source, record, run_id="homology-deliberate-supersession",
        config_hash="audit-reason",
    )
    ledger.supersede(inferred["id"], replacement)
    third = write_homology_inferences([request], ledger, run_id="homology-test-3")
    assert third.written_ids == []
    # The identical replacement remains live, while history remains visible.
    assert len(ledger.query({"evidence_type": "inferred_by_homology"})) == 1
    assert len(ledger.query(
        {"evidence_type": "inferred_by_homology"}, include_superseded=True,
    )) == 2


def test_entire_batch_fails_before_any_partial_inference_row(ledger, make_row):
    record = _transfer(["ALA"] * 4, ["ALA"] * 4)
    source = _stored_source(ledger, make_row, record)
    malformed = copy.deepcopy(record)
    malformed["transfer_distance"] = 0.5
    with pytest.raises(Exception, match="record_hash"):
        write_homology_inferences([
            {"source_row": source, "transfer_record": record},
            {"source_row": source, "transfer_record": malformed},
        ], ledger, run_id="homology-atomic-validation")
    assert ledger.query({"evidence_type": "inferred_by_homology"}) == []
    assert len(ledger.query({"evidence_type": "direct_measurement"})) == 1

    missing_observable = dict(source)
    missing_observable["value"] = None
    with pytest.raises(LedgerError, match="continuous observable"):
        write_homology_inferences([
            {"source_row": source, "transfer_record": record},
            {"source_row": missing_observable, "transfer_record": record},
        ], ledger, run_id="homology-atomic-source")
    assert ledger.query({"evidence_type": "inferred_by_homology"}) == []


def test_same_rule_identity_with_different_transfer_record_halts(ledger, make_row):
    record = _transfer(["ALA"] * 4, ["ALA"] * 4)
    source = _stored_source(ledger, make_row, record)
    write_homology_inferences(
        [{"source_row": source, "transfer_record": record}], ledger, run_id="original",
    )
    drifted = copy.deepcopy(record)
    drifted["transfer_similarity"] -= 0.01
    drifted["transfer_distance"] = 1.0 - drifted["transfer_similarity"]
    drifted["record_hash"] = content_hash(drifted)
    assert drifted["record_hash"] != record["record_hash"]
    with pytest.raises(LedgerError, match="different transfer record"):
        write_homology_inferences(
            [{"source_row": source, "transfer_record": drifted}], ledger, run_id="drift",
        )
    assert len(ledger.query({"evidence_type": "inferred_by_homology"})) == 1


def test_ledger_schema_validation_failure_also_leaves_no_partial_rows(ledger, make_row):
    record = _transfer(["ALA"] * 4, ["ALA"] * 4)
    source = _stored_source(ledger, make_row, record)
    second_source = _stored_source(
        ledger, make_row, record, provenance_ref="plate7:F12",
    )
    bad_compound = dict(second_source)
    bad_compound["compound_id"] = "not-an-inchikey"
    with pytest.raises(LedgerValidationError):
        write_homology_inferences([
            {"source_row": source, "transfer_record": record},
            {"source_row": bad_compound, "transfer_record": record},
        ], ledger, run_id="ledger-validation-atomic")
    assert ledger.query({"evidence_type": "inferred_by_homology"}) == []
