"""Change-8 CLASS anchors and real fresh-replay report acceptance."""

from __future__ import annotations

import csv
import json
from dataclasses import replace
from pathlib import Path

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemotypes.matches import replay_stores_into_ledger
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.triage.evidence import resolve_claim_citations
from bromodomain_triage.triage.pipeline import (
    CSV_PATH,
    DOSSIER_PATH,
    build_triage_report,
    run_triage_report,
)
from bromodomain_triage.triage.render import (
    REPORT_COLUMNS,
    render_validated_report,
)
from bromodomain_triage.triage.tiers import CitationError

REPO_ROOT = Path(__file__).resolve().parents[1]
FIXTURE_PATH = (
    REPO_ROOT
    / "bromodomain_openspec_prompts"
    / "fixtures"
    / "fragment_hit_evidence_dossier.csv"
)
DRIFT_PATH = REPO_ROOT / "data" / "triage" / "chembl_binder_universe_measurement.json"
MOTIF_SCAN_PATH = REPO_ROOT / "data" / "triage" / "motif_justification_scan.json"
FEASIBILITY_NOTES_PATH = REPO_ROOT / "data" / "triage" / "feasibility_notes.md"

CLASS1_COLUMNS = (
    "hit",
    "smiles",
    "MW",
    "HA",
    "cLogP",
    "TPSA",
    "RotB",
    "stereo",
    "nn_tanimoto_PDB",
    "is_substructure_of_PDB_BRD",
    "pdb_bromodomain_entries",
    "pdb_entries_non_bromodomain",
    "evidence_tier",
    "promiscuity_flag",
)
EXPECTED_RANK = [
    "Plate 4 B5",
    "Plate 5 F8",
    "Plate 4 E6",
    "Plate 5 E9",
    "Plate 1 E7",
    "Plate 11 D6",
    "Plate 2 B8",
    "Plate 4 F6",
]
EXPECTED_TIERS = {
    "Plate 4 B5": "A",
    "Plate 5 F8": "B",
    "Plate 4 E6": "B",
    "Plate 5 E9": "C",
    "Plate 1 E7": "C",
    "Plate 11 D6": "C",
    "Plate 2 B8": "D",
    "Plate 4 F6": "D",
}
EXPECTED_ACTIVE_CHEMBL = {
    "Plate 4 B5": ("0.42", "1"),
    "Plate 5 F8": ("0.51", "6"),
    "Plate 4 E6": ("0.35", "20"),
    "Plate 5 E9": ("0.29", "1"),
    "Plate 1 E7": ("0.34", "1"),
    "Plate 11 D6": ("0.28", "0"),
    "Plate 2 B8": ("0.28", "0"),
    "Plate 4 F6": ("0.27", "0"),
}


def _csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _by_hit(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {row["hit"]: row for row in rows}


def _normalise_motifs(value: str) -> tuple[str, ...]:
    """CLASS-2 comparison normalises separators, case, and display whitespace."""

    return tuple(part.strip().casefold() for part in value.split(";") if part.strip())


@pytest.fixture(scope="module")
def fresh_acceptance(tmp_path_factory):
    """Replay the real stores once for all report-level acceptance scenarios."""

    root = tmp_path_factory.mktemp("triage-acceptance")
    ledger_path = root / "ledger.sqlite"
    registry_path = root / "compounds.sqlite"
    init_ledger(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        summary = replay_stores_into_ledger(ledger, registry)
        assert summary["structure_skipped_uncuratable"] == 13
        assert summary["chembl_skipped_uncuratable"] == 0

    csv_path = root / "hit_triage_report.csv"
    dossier_path = root / "hit_triage_dossier.md"
    report = run_triage_report(
        ledger_path=ledger_path,
        registry_path=registry_path,
        replay_stores=False,
        csv_path=csv_path,
        dossier_path=dossier_path,
    )
    return {
        "root": root,
        "ledger_path": ledger_path,
        "registry_path": registry_path,
        "csv_path": csv_path,
        "dossier_path": dossier_path,
        "report": report,
    }


def test_class1_committed_csv_matches_every_normative_fixture_cell():
    fixture = _by_hit(_csv_rows(FIXTURE_PATH))
    actual_rows = _csv_rows(CSV_PATH)
    actual = _by_hit(actual_rows)

    assert set(actual) == set(fixture)
    assert [row["hit"] for row in actual_rows] == EXPECTED_RANK
    assert tuple(actual_rows[0]) == REPORT_COLUMNS
    for hit, fixture_row in fixture.items():
        for column in CLASS1_COLUMNS:
            assert actual[hit][column] == fixture_row[column], (
                f"CLASS-1 mismatch: {hit} / {column}: "
                f"fixture={fixture_row[column]!r}, actual={actual[hit][column]!r}"
            )

    b5 = actual["Plate 4 B5"]
    assert b5["measured_kd_uM"] == b5["ligand_efficiency"] == ""
    assert b5["best_measured_note"] == (
        "best-supported hit; best-measured is Plate 11 D6"
    )
    d6 = actual["Plate 11 D6"]
    assert d6["measured_kd_uM"] == "1138.0"
    assert d6["ligand_efficiency"] == "0.287"
    assert d6["best_measured_note"] == (
        "best-measured hit; best-supported is Plate 4 B5"
    )
    assert all(
        not row["measured_kd_uM"] and not row["ligand_efficiency"]
        for hit, row in actual.items()
        if hit != "Plate 11 D6"
    )
    dossier = DOSSIER_PATH.read_text(encoding="utf-8")
    assert "Best-measured hit (Plate 11 D6) and best-supported hit (Plate 4 B5)" in dossier
    assert "5R4Z/GWA/A" in dossier


def test_class2_motif_cells_match_after_display_normalisation():
    fixture = _by_hit(_csv_rows(FIXTURE_PATH))
    actual = _by_hit(_csv_rows(CSV_PATH))
    for hit, fixture_row in fixture.items():
        assert _normalise_motifs(actual[hit]["motifs"]) == _normalise_motifs(
            fixture_row["motifs"]
        ), f"CLASS-2 motif mismatch for {hit}"

    scan = json.loads(MOTIF_SCAN_PATH.read_text(encoding="utf-8"))
    assert scan["filters"] == {"contacts_kac_asn": True, "retained": True}
    # Both added classes are store-justified, so no absence deviation is needed.
    assert scan["motifs"]["aryl_sulfonamide"]["n_records"] == 121
    assert scan["motifs"]["urea"]["n_records"] == 39
    notes = FEASIBILITY_NOTES_PATH.read_text(encoding="utf-8")
    normalised_notes = " ".join(notes.split())
    assert "no motif-absence deviation is needed" in normalised_notes
    assert "5R4M/M25" in normalised_notes and "5POU/8U7" in normalised_notes


def test_class3_census_cells_and_per_cell_drift_notes():
    actual = _by_hit(_csv_rows(CSV_PATH))
    expected_census = {
        "Plate 5 F8": ("CHEMBL67676", "4"),
        "Plate 1 E7": ("CHEMBL4547512", "6"),
    }
    for hit, row in actual.items():
        expected_id, expected_count = expected_census.get(hit, ("none", "0"))
        assert (row["chembl_id"], row["chembl_activity_records"]) == (
            expected_id,
            expected_count,
        )
        assert (
            row["nn_tanimoto_ChEMBL"],
            row["is_substructure_of_ChEMBL_BRD"],
        ) == EXPECTED_ACTIVE_CHEMBL[hit]

    drift = {
        cell["hit"]: cell
        for cell in json.loads(DRIFT_PATH.read_text(encoding="utf-8"))["cells"]
    }
    assert set(drift) == set(actual)
    assert all(not cell["nn_reproduced_at_fixture_precision"] for cell in drift.values())
    assert {
        hit for hit, cell in drift.items() if cell["containment_reproduced"]
    } == {"Plate 11 D6", "Plate 2 B8", "Plate 4 F6"}

    dossier = DOSSIER_PATH.read_text(encoding="utf-8")
    assert "never substituted into tiering" in dossier
    drift_dossier = dossier.split("## ChEMBL CLASS-3 scope and drift", 1)[1]
    for hit, cell in drift.items():
        expected_whole = f"{float(cell['whole_record_nn_tanimoto_ChEMBL']):.6f}"
        assert expected_whole in drift_dossier
        section = drift_dossier[drift_dossier.index(f"| {hit} |") :].split("\n", 1)[0]
        assert "NN differs" in section
    for hit in ("Plate 4 B5", "Plate 4 E6", "Plate 5 F8", "Plate 1 E7", "Plate 5 E9"):
        section = drift_dossier[drift_dossier.index(f"| {hit} |") :].split("\n", 1)[0]
        assert "containment differs" in section


def test_fresh_replay_citation_gate_and_byte_stable_pipeline_rerun(fresh_acceptance):
    report = fresh_acceptance["report"]
    assert {a.hit: a.tier.tier for a in report.assessments} == EXPECTED_TIERS
    b5 = next(a for a in report.assessments if a.hit == "Plate 4 B5")
    assert any(
        ref["provenance_kind"] == "pdb_id"
        and ref["provenance_ref"] == "5R4Z/GWA/A"
        for ref in b5.tier.evidence_refs
    )

    with Ledger(fresh_acceptance["ledger_path"]) as ledger:
        resolved = resolve_claim_citations(ledger, report.claim_refs)
        assert set(resolved) == set(report.claim_refs)
        assert all(row_ids and all(row_ids) for row_ids in resolved.values())
        # The gate returns local IDs only for validation; committed text uses keys.
        dossier = fresh_acceptance["dossier_path"].read_text(encoding="utf-8")
        assert all(
            row_id not in dossier
            for row_ids in resolved.values()
            for row_id in row_ids
        )

    # Re-run the same production path: ingest remains exactly-once and both
    # outputs are byte-identical to the first run and the committed deliverables.
    root = fresh_acceptance["root"]
    second_csv = root / "second.csv"
    second_dossier = root / "second.md"
    second_report = run_triage_report(
        ledger_path=fresh_acceptance["ledger_path"],
        registry_path=fresh_acceptance["registry_path"],
        replay_stores=False,
        csv_path=second_csv,
        dossier_path=second_dossier,
    )
    assert second_csv.read_bytes() == fresh_acceptance["csv_path"].read_bytes()
    assert second_dossier.read_bytes() == fresh_acceptance["dossier_path"].read_bytes()
    assert second_csv.read_bytes() == CSV_PATH.read_bytes()
    assert second_dossier.read_bytes() == DOSSIER_PATH.read_bytes()
    assert second_report.claim_refs == report.claim_refs


def test_post_render_gate_rejects_an_unresolvable_claim(fresh_acceptance):
    report = fresh_acceptance["report"]
    claim = next(iter(report.claim_refs))
    bad_ref = dict(report.claim_refs[claim][0])
    bad_ref["provenance_ref"] = "deliberately-unresolvable-report-ref"
    bad_report = replace(
        report,
        claim_refs={**report.claim_refs, claim: (bad_ref,)},
    )
    with Ledger(fresh_acceptance["ledger_path"]) as ledger:
        with pytest.raises(CitationError, match="resolved to 0 rows"):
            render_validated_report(bad_report, ledger)


def test_pdb_only_ablation_demotes_exactly_e6_and_f8(fresh_acceptance):
    with Ledger(fresh_acceptance["ledger_path"]) as ledger:
        ablated = build_triage_report(ledger, allowed_sets=("pdb",))
    tiers = {assessment.hit: assessment.tier.tier for assessment in ablated.assessments}
    assert tiers == {**EXPECTED_TIERS, "Plate 4 E6": "C", "Plate 5 F8": "C"}
    changed = {
        hit
        for hit in EXPECTED_TIERS
        if tiers[hit] != EXPECTED_TIERS[hit]
    }
    assert changed == {"Plate 4 E6", "Plate 5 F8"}
    assert {
        assessment.hit
        for assessment in ablated.assessments
        if assessment.next_experiment is not None
    } == {"Plate 4 B5"}
