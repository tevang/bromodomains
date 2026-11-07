from __future__ import annotations

import copy
from dataclasses import replace

import pytest

from bromodomain_triage.homology.artefacts import (
    PROJECTION_RULE_VERSION,
    content_hash,
    read_jsonl,
    validate_transfer_record,
)
from bromodomain_triage.homology.errors import (
    ArtefactValidationError,
    ReferenceValidationError,
    StructureUnavailableError,
)
from bromodomain_triage.homology.models import CoordinateModel
from bromodomain_triage.homology.pocket import AA3_TO_1
from bromodomain_triage.homology.transfer import (
    build_transfer_record,
    residue_differences,
    sequence_components,
    write_transfer_records,
)
from tests.test_homology_structure import _model, _projection, _target


def _projection_document(source_projection, target_projection):
    return {
        "schema_version": 1,
        "rule_version": PROJECTION_RULE_VERSION,
        "family_alignment_sha256": "a" * 64,
        "reference_manifest_sha256": "b" * 64,
        "reference_target_domain_id": source_projection["target_domain_id"],
        "reference_pocket_size": len(source_projection["mappings"]),
        "projections": sorted(
            [source_projection, target_projection], key=lambda row: row["target_domain_id"],
        ),
    }


def _transfer(
    source_names,
    target_names,
    *,
    source_accession="P12345",
    target_accession=None,
    source_reported=None,
    calibration_status=None,
):
    length = len(source_names)
    source = _target(source_accession, 1, length)
    target = _target(target_accession or "Q12345", 101, length)
    source = replace(
        source,
        domain_sequence="".join(AA3_TO_1[name] for name in source_names),
    )
    target = replace(
        target,
        domain_sequence="".join(AA3_TO_1[name] if name else "A" for name in target_names),
    )
    source_projection = _projection(source, source_names, reference_names=source_names)
    target_projection = _projection(target, target_names, reference_names=source_names)
    document = _projection_document(source_projection, target_projection)
    return build_transfer_record(
        document,
        source_model=_model(source, source_names),
        target_model=_model(target, target_names),
        source_reported_whole_domain_identity=source_reported,
        calibration_status=calibration_status,
    )


def test_sequence_35_percent_and_close_structure_are_separate_then_combined():
    record = _transfer(["ALA"] * 20, ["ALA"] * 7 + ["SER"] * 13)
    sequence = record["sequence"]
    structure = record["structure"]
    assert sequence["match_count"] == 7
    assert sequence["comparable_count_C"] == 20
    assert sequence["reference_count_R"] == 20
    assert sequence["identity_I_seq"] == pytest.approx(0.35)
    assert sequence["coverage_c_seq"] == 1.0
    assert sequence["component_S_seq"] == pytest.approx(0.35)
    assert structure["component_S_struct"] == pytest.approx((1 + 20 / 33) / 2)
    expected = 0.5 * 0.35 + 0.5 * ((1 + 20 / 33) / 2)
    assert record["transfer_similarity"] == expected
    assert record["transfer_distance"] == 1.0 - expected
    assert record["transfer_similarity"] > sequence["identity_I_seq"]
    assert record["whole_domain_context"]["computed"]["rule_version"] != sequence["sequence_rule_version"]
    assert record["difference_count"] == 13
    assert {row["status"] for row in record["differences"]} == {"substitution"}
    validate_transfer_record(record)


def test_conserved_positions_are_not_differences_and_numbering_is_explicit():
    record = _transfer(["ALA"] * 4, ["ALA", "SER", None, "ALA"])
    assert record["sequence"]["match_count"] == 2
    assert record["sequence"]["comparable_count_C"] == 3
    assert record["sequence"]["identity_I_seq"] == pytest.approx(2 / 3)
    assert record["sequence"]["coverage_c_seq"] == pytest.approx(3 / 4)
    assert record["sequence"]["component_S_seq"] == pytest.approx(0.5)
    assert record["structure"]["component_S_struct"] == pytest.approx(0.75 * (1 + 0.75) / 2)
    assert record["transfer_similarity"] == pytest.approx(0.5 * 0.5 + 0.5 * (0.75 * (1 + 0.75) / 2))
    assert record["transfer_distance"] == pytest.approx(1 - record["transfer_similarity"])
    assert [row["reference_column"] for row in record["differences"]] == [2, 3]
    substitution, gap = record["differences"]
    assert substitution["status"] == "substitution"
    assert substitution["source_residue_name"] == "ALA"
    assert substitution["target_residue_name"] == "SER"
    assert substitution["source_uniprot"] == 2
    assert substitution["target_uniprot"] == 102
    assert substitution["source_domain_position"] == 2
    assert substitution["target_domain_position"] == 2
    assert substitution["membership"] == {"kac_5A": True, "ZA": False, "BC": False}
    assert gap["status"] == "gap"
    assert gap["target_residue_name"] is None
    assert gap["target_domain_position"] is None
    assert gap["target_reason"].startswith("msa_gap:")
    assert record["pocket_projection"]["family_alignment_sha256"] == "a" * 64


def test_unpaired_and_both_gap_columns_remain_auditable():
    pair = _transfer(["ALA"] * 5, ["ALA", None, None, "ALA", "ALA"])
    assert pair["difference_count"] == 2
    assert all(row["status"] == "gap" for row in pair["differences"])

    source = _target("P12345", 1, 4)
    target = _target("Q12345", 101, 4)
    source_projection = _projection(source, ["ALA"] * 4)
    target_projection = _projection(target, ["ALA"] * 4)
    target_projection["mappings"][1].update({
        "target_residue_name": None,
        "target_uniprot": None,
        "target_domain_position": None,
        "target_label_seq": None,
        "mapping_method": "unresolved",
        "status": "unresolved",
        "reason": "ambiguous_msa:synthetic",
    })
    differences = residue_differences(source_projection, target_projection)
    assert len(differences) == 1
    assert differences[0]["status"] == "unresolved"
    assert differences[0]["target_reason"] == "ambiguous_msa:synthetic"


def test_empty_comparable_pocket_is_not_zero_identity():
    source = _target("P12345", 1, 1)
    target = _target("Q12345", 101, 1)
    with pytest.raises(ReferenceValidationError, match="no_common_mapped_pocket_residues"):
        sequence_components(
            _projection(source, ["ALA"]),
            _projection(target, [None], reference_names=["ALA"]),
        )


def test_whole_domain_identity_same_accession_and_paralogue_context_add_no_score_term():
    cross_protein = _transfer(["ALA"] * 4, ["ALA"] * 4, source_reported=0.0)
    same_protein = _transfer(
        ["ALA"] * 4,
        ["ALA"] * 4,
        source_accession="Q12345",
        target_accession="Q12345",
        source_reported=1.0,
    )
    # Equal protein accessions catch any hidden same-protein discount.
    assert same_protein["claimed_target"]["accession"] == same_protein["source_target"]["accession"]
    for field in (
        "transfer_similarity",
        "transfer_distance",
        "difference_count",
    ):
        assert same_protein[field] == cross_protein[field]
    assert same_protein["sequence"] == cross_protein["sequence"]
    assert same_protein["structure"] == cross_protein["structure"]
    assert same_protein["whole_domain_context"]["source_reported"] == 1.0
    assert cross_protein["whole_domain_context"]["source_reported"] == 0.0


def test_content_hash_and_jsonl_rewrite_are_immutable_and_deterministic(tmp_path):
    first = _transfer(["ALA"] * 4, ["ALA", "SER", "ALA", "ALA"])
    second = _transfer(["ALA"] * 4, ["ALA"] * 4, source_reported=0.38)
    assert first["record_hash"] == content_hash(first)
    changed = copy.deepcopy(first)
    changed["transfer_distance"] = 0.0
    with pytest.raises(ArtefactValidationError, match="record_hash"):
        validate_transfer_record(changed)

    path = tmp_path / "transfer_records.jsonl"
    payload1 = write_transfer_records([second, first], path)
    bytes1 = path.read_bytes()
    payload2 = write_transfer_records([first, second], path)
    assert payload1 == payload2 == bytes1 == path.read_bytes()
    rows = read_jsonl(path, validate_transfer_record)
    assert [row["record_hash"] for row in rows] == sorted(
        [first["record_hash"], second["record_hash"]],
        key=lambda digest: next(
            (row["source_target"]["target_domain_id"], row["claimed_target"]["target_domain_id"], digest)
            for row in (first, second) if row["record_hash"] == digest
        ),
    )
    with pytest.raises(ArtefactValidationError, match="duplicate"):
        write_transfer_records([first, first], path)


def test_missing_structure_never_returns_sequence_only_combined_score():
    source = _target("P12345", 1, 4)
    target = _target("Q12345", 101, 4)
    source_projection = _projection(source, ["ALA"] * 4)
    target_projection = _projection(target, ["ALA"] * 4)
    empty_model = CoordinateModel(
        target=target,
        residues={},
        provenance=_model(target, ["ALA"] * 4).provenance,
    )
    with pytest.raises(StructureUnavailableError, match="fewer_than_3_common_CA_anchors"):
        build_transfer_record(
            _projection_document(source_projection, target_projection),
            source_model=_model(source, ["ALA"] * 4),
            target_model=empty_model,
        )
