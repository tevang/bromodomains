import json
from pathlib import Path

from bromodomain_triage.reactions.benchmark import (
    benchmark_audit,
    compound_specific_candidates,
    verify_compatibility_artifact,
    write_benchmark_audit,
)


def test_compatibility_artifact_is_an_exact_ten_row_archival_copy():
    verify_compatibility_artifact()


def test_curated_candidate_audit_keeps_b3alt_out_and_absent_values_absent():
    audit = benchmark_audit()
    assert audit["compatibility_record_count"] == 10
    assert audit["compound_specific_candidate_count"] == 9
    assert audit["licensed_curated_record_count"] == 0
    assert {row["step_id"] for row in audit["curation_candidates"]} == {
        "A1", "A2", "A3", "A4", "A5", "A6", "B1", "B2", "B3"
    }
    assert audit["compatibility_only"] == [{
        "step_id": "B3alt",
        "reason": "series-level benchmark instantiation without independent compound-specific evidence",
    }]
    candidates = {row["id"]: row for row in compound_specific_candidates(
        json.loads((Path(__file__).parents[1] /
                    "public_chemical_reaction_data/published_routes/bromodomain_routes.json").read_text())
    )}
    assert candidates["B1"]["yield_pct"] is None
    assert candidates["B1"]["source_basis"] == "reaction scheme and reported resynthesis"
    assert candidates["B1"]["evidence_kind"] == "scheme_only"
    assert candidates["B1"]["procedure_reported"] is False
    assert candidates["B3"]["yield_pct"] == 34
    assert candidates["B3alt"]["yield_pct"] is None
    assert all(not row["record_eligible"] for row in candidates.values())


def test_a6_is_only_a_first_block_candidate_against_three_svg():
    audit = benchmark_audit()
    match = audit["a6_identity_audit"]
    assert match["comparison"] == "inchikey_block"
    assert match["product_inchikey"][:14] == match["structure_ligand_inchikey"][:14]
    assert match["product_inchikey"] != match["structure_ligand_inchikey"]
    assert match["candidate_only"] is True
    assert match["pdb_id"] == "3SVG"


def test_audit_snapshot_writer_is_deterministic(tmp_path):
    output = tmp_path / "audit.json"
    write_benchmark_audit(output)
    first = output.read_bytes()
    write_benchmark_audit(output)
    assert output.read_bytes() == first
    assert json.loads(first)["licensed_curated_record_count"] == 0
