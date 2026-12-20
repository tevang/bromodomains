"""Change-8 CLASS anchors and real fresh-replay report acceptance."""

from __future__ import annotations

import csv
import io
import json
import re
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemotypes.library import load_library
from bromodomain_triage.chemotypes.matches import (
    FIXTURE_HITS_CSV,
    replay_stores_into_ledger,
    resolve_evidence_refs,
)
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.promiscuity.models import PromiscuityValidationError
from bromodomain_triage.triage.chembl_census import load_chembl_lookup
from bromodomain_triage.triage.evidence import load_match_rows, resolve_claim_citations
from bromodomain_triage.triage.pipeline import (
    CSV_PATH,
    DOSSIER_PATH,
    build_triage_report,
    run_triage_report,
)
from bromodomain_triage.triage.render import (
    FIXTURE_COLUMNS,
    PROMISCUITY_COLUMNS,
    REPORT_COLUMNS,
    STRENGTH_COLUMNS,
    render_csv,
    render_dossier,
    render_validated_report,
    report_columns,
)
from bromodomain_triage.triage.tiers import CitationError

REPO_ROOT = Path(__file__).resolve().parents[1]
DRIFT_PATH = REPO_ROOT / "data" / "triage" / "chembl_binder_universe_measurement.json"
MOTIF_SCAN_PATH = REPO_ROOT / "data" / "triage" / "motif_justification_scan.json"
FEASIBILITY_NOTES_PATH = REPO_ROOT / "data" / "triage" / "feasibility_notes.md"
SPEC_PATH = (
    REPO_ROOT
    / "openspec"
    / "changes"
    / "add-hit-triage-report"
    / "specs"
    / "hit-triage-report"
    / "spec.md"
)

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
EXACT_CHEMBL_CENSUS_COLUMNS = ("chembl_id", "chembl_activity_records")
CLASS3_MEASURED_COLUMNS = {"nn_tanimoto_ChEMBL", "is_substructure_of_ChEMBL_BRD"}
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
        assert summary["promiscuity_observations_written"] == 15
        assert summary["promiscuity_observations_skipped"] == 0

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
    fixture = _by_hit(_csv_rows(FIXTURE_HITS_CSV))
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
    assert "Binder-set scope: `pdb + chembl`." in dossier
    assert "excluded binder metrics, census context, and citations are omitted" not in dossier
    assert "Best-measured hit (Plate 11 D6) and best-supported hit (Plate 4 B5)" in dossier
    assert "5R4Z/GWA/A" in dossier


def test_every_class1_cell_is_asserted_directly_from_fresh_report_rows(fresh_acceptance):
    fixture = _by_hit(_csv_rows(FIXTURE_HITS_CSV))
    fresh_rows = _csv_rows(fresh_acceptance["csv_path"])
    fresh = _by_hit(fresh_rows)
    assert set(fixture) == set(fresh)
    for hit in fixture:
        for column in CLASS1_COLUMNS + EXACT_CHEMBL_CENSUS_COLUMNS:
            assert fresh[hit][column] == fixture[hit][column], (
                f"fresh CLASS-1/census mismatch: {hit} / {column}"
            )


def test_class2_motif_cells_match_after_display_normalisation():
    fixture = _by_hit(_csv_rows(FIXTURE_HITS_CSV))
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
    whole_record_qualifying = {
        hit
        for hit, cell in drift.items()
        if cell["whole_record_is_substructure_of_ChEMBL_BRD"] >= 1
        and float(cell["whole_record_nn_tanimoto_ChEMBL"]) >= 0.35
    }
    assert {
        hit for hit in whole_record_qualifying if EXPECTED_TIERS[hit] not in {"A", "B"}
    } == {"Plate 1 E7", "Plate 5 E9"}
    assert drift["Plate 1 E7"]["whole_record_is_substructure_of_ChEMBL_BRD"] == 14
    assert float(drift["Plate 1 E7"]["whole_record_nn_tanimoto_ChEMBL"]) == 0.405405
    assert drift["Plate 5 E9"]["whole_record_is_substructure_of_ChEMBL_BRD"] == 13
    assert float(drift["Plate 5 E9"]["whole_record_nn_tanimoto_ChEMBL"]) == 0.384615

    dossier = DOSSIER_PATH.read_text(encoding="utf-8")
    assert "never substituted into tiering" in dossier
    assert "additionally promote exactly Plate 1 E7 and Plate 5 E9 to B" in dossier
    assert "both remain C under the committed active-universe inputs" in dossier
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
        assert all(row_ids for row_ids in resolved.values())
        per_reference = resolve_evidence_refs(
            ledger,
            [ref for refs in report.claim_refs.values() for ref in refs],
        )
        assert all(len(row_ids) == 1 for _, row_ids in per_reference)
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


def test_b5_analogue_text_and_refs_survive_full_recurrence_replay(fresh_acceptance):
    """Non-bromodomain recurrence must not rewrite seeded analogue evidence."""

    report = fresh_acceptance["report"]
    b5 = next(assessment for assessment in report.assessments if assessment.hit == "Plate 4 B5")
    proposal = b5.next_experiment
    assert proposal is not None
    expected_analogue = (
        "ZDALGCTWWSVNDR-UHFFFAOYSA-N "
        "(pdb Tanimoto 1.000000; pdb_id:5R4Z/GWA/A)"
    )
    assert proposal.nearest_analogue == expected_analogue
    expected_structural_rows = [
        *(
            (f"5N2L/8J2/{chain}", "UIHJJMSWZNYBQU-OYHNWAKOSA-N", "P25440:344-455")
            for chain in "ABCD"
        ),
        ("5N2M/8J2/A", "UIHJJMSWZNYBQU-OYHNWAKOSA-N", "O60885:56-166"),
        ("5R4Z/GWA/A", "ZDALGCTWWSVNDR-UHFFFAOYSA-N", "Q6PL18:980-1094"),
    ]
    assert proposal.evidence_refs == (
        b5.strength.screen_evidence_ref,
        *(
            {
                "evidence_type": "structural_pose",
                "provenance_kind": "pdb_id",
                "provenance_ref": provenance_ref,
                "compound_id": compound_id,
                "target_domain_id": target_domain_id,
            }
            for provenance_ref, compound_id, target_domain_id in expected_structural_rows
        ),
    )

    dossier = fresh_acceptance["dossier_path"].read_text(encoding="utf-8")
    b5_proposal = dossier.split("### Plate 4 B5 — tier A\n", 1)[1].split("\n### ", 1)[0]
    assert f"- **Nearest literature analogue:** {expected_analogue}" in b5_proposal
    recurrence_refs = {"5QIA/GWA/4/1", "5QRT/GWA/3/1", "5RB0/GWA/4/1", "7H2R/GWA/4/2"}
    assert {ref["provenance_ref"] for ref in b5.recurrence.evidence_refs} == recurrence_refs
    assert report.claim_refs["Plate 4 B5:recurrence"] == b5.recurrence.evidence_refs
    assert all(f"pdb_id:{ref}" not in b5_proposal for ref in recurrence_refs)


def test_promiscuity_fields_and_fresh_ledger_recurrence_citations(fresh_acceptance):
    report = fresh_acceptance["report"]
    assert REPORT_COLUMNS == FIXTURE_COLUMNS + STRENGTH_COLUMNS + PROMISCUITY_COLUMNS
    f8 = next(assessment for assessment in report.assessments if assessment.hit == "Plate 5 F8")
    assert f8.recurrence.pdb_entry_count == 5
    assert f8.recurrence.observed_class_count == 5
    assert f8.recurrence.unrelated_group_count == 5
    assert f8.recurrence.promiscuity_liability
    assert f8.promiscuity_flag == "appears in ≥3 unrelated fragment campaigns"
    assert set(f8.recurrence.target_classes) == {
        "Viral non-structural protein",
        "Tubulin-tyrosine ligase",
        "Rho guanine nucleotide exchange factor",
        "E3 ubiquitin-protein ligase",
        "Viral nucleoprotein",
    }
    assert len(f8.recurrence.observation_ids) == len(f8.recurrence.evidence_refs) == 5
    assert len(report.claim_refs["Plate 5 F8:recurrence"]) == 5
    with Ledger(fresh_acceptance["ledger_path"]) as ledger:
        replayed = ledger.query({"run_id": "replay-promiscuity-observed-binding-v1"})
        assert len(replayed) == 15
        assert all("binding_context=non_bromodomain" in row["infra_note"] for row in replayed)
        resolved = resolve_evidence_refs(ledger, f8.recurrence.evidence_refs)
        assert all(len(row_ids) == 1 for _, row_ids in resolved)

    rows = _by_hit(_csv_rows(fresh_acceptance["csv_path"]))
    f8_row = rows["Plate 5 F8"]
    assert f8_row["promiscuity_liability"] == "true"
    assert f8_row["observed_target_class_count"] == "5"
    assert f8_row["unrelated_target_class_count"] == "5"
    assert set(f8_row["promiscuity_target_classes"].split(";")) == set(f8.recurrence.target_classes)
    assert set(f8_row["promiscuity_observation_ids"].split(";")) == set(f8.recurrence.observation_ids)
    assert f8_row["medchem_alert_fingerprint"] == f8.alert_screen.fingerprint

    proposed = [assessment for assessment in report.assessments if assessment.next_experiment is not None]
    assert {assessment.hit for assessment in proposed} == {"Plate 4 B5", "Plate 4 E6", "Plate 5 F8"}
    for assessment in report.assessments:
        row = rows[assessment.hit]
        proposal = assessment.next_experiment
        if proposal is None:
            assert row["growth_vector_id"] == row["growth_vector_availability"] == ""
            assert row["zinc_availability_record_id"] == ""
            continue
        availability = proposal.availability
        assert availability.status == "availability-unavailable: mcp-zinc not configured"
        assert row["growth_vector_availability"] == availability.status
        assert row["zinc_availability_record_id"] == availability.availability_record_id
        for column in (
            "catalogue_analogue_count", "make_on_demand_analogue_count",
            "overlap_analogue_count", "distinct_analogue_union_count",
        ):
            assert row[column] == ""
        assert "synthesis-required" not in row["growth_vector_availability"]

    dossier = fresh_acceptance["dossier_path"].read_text(encoding="utf-8")
    f8_section = dossier.split("### Plate 5 F8\n", 1)[1].split("\n### ", 1)[0]
    assert "distinct unrelated groups=5" in f8_section
    for target_class in f8.recurrence.target_classes:
        assert target_class in f8_section
    for match in f8.alert_screen.matches:
        assert match.matched_smiles in dossier
        assert match.match_fingerprint in dossier
        assert "[" + ",".join(str(index) for index in match.atom_indices) + "]" in dossier


def test_post_render_gate_rejects_stale_recurrence_and_medchem_claims(fresh_acceptance):
    report = fresh_acceptance["report"]
    assessments = list(report.assessments)
    index = next(i for i, assessment in enumerate(assessments) if assessment.hit == "Plate 5 F8")
    stale_recurrence = replace(assessments[index].recurrence, unrelated_group_count=4)
    stale_assessments = list(assessments)
    stale_assessments[index] = replace(assessments[index], recurrence=stale_recurrence)
    with Ledger(fresh_acceptance["ledger_path"]) as ledger:
        with pytest.raises(ValueError, match="recurrence claim is stale"):
            render_validated_report(replace(report, assessments=tuple(stale_assessments)), ledger)

        missing_citations = replace(
            report,
            claim_refs={key: value for key, value in report.claim_refs.items() if key != "Plate 5 F8:recurrence"},
        )
        with pytest.raises(ValueError, match="recurrence claim_refs are incomplete"):
            render_validated_report(missing_citations, ledger)

        stale_screen = replace(assessments[index].alert_screen, fingerprint="0" * 64)
        stale_alerts = list(assessments)
        stale_alerts[index] = replace(assessments[index], alert_screen=stale_screen)
        with pytest.raises(ValueError, match="structural-alert claim is stale"):
            render_validated_report(replace(report, assessments=tuple(stale_alerts)), ledger)


def test_post_render_gate_rejects_tampered_availability_claim(fresh_acceptance):
    report = fresh_acceptance["report"]
    assessments = list(report.assessments)
    index = next(i for i, assessment in enumerate(assessments) if assessment.next_experiment is not None)
    proposal = assessments[index].next_experiment
    tampered_availability = replace(
        proposal.availability,
        catalogue_count=0,
        status="availability-unavailable: fabricated count",
    )
    tampered_assessments = list(assessments)
    tampered_assessments[index] = replace(
        assessments[index],
        next_experiment=replace(proposal, availability=tampered_availability),
    )
    with Ledger(fresh_acceptance["ledger_path"]) as ledger:
        with pytest.raises(PromiscuityValidationError, match="contradicts its validated source record"):
            render_validated_report(replace(report, assessments=tuple(tampered_assessments)), ledger)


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
        ablated_csv, ablated_dossier = render_validated_report(ablated, ledger)
    assert ablated.allowed_sets == ("pdb",)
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

    reader = csv.DictReader(io.StringIO(ablated_csv))
    rows = list(reader)
    assert len(rows) == 8
    assert set(reader.fieldnames or ()) == set(report_columns(("pdb",)))
    excluded = {
        "nn_tanimoto_ChEMBL",
        "is_substructure_of_ChEMBL_BRD",
        "chembl_id",
        "chembl_activity_records",
    }
    assert excluded.isdisjoint(reader.fieldnames or ())
    assert render_csv(ablated) == ablated_csv
    assert all(
        ref["provenance_kind"] != "chembl_activity_id"
        for refs in ablated.claim_refs.values()
        for ref in refs
    )
    assert "chembl_activity_id" not in ablated_dossier
    assert "ChEMBL active-universe containment" not in ablated_dossier
    assert "Disclosed-hit ChEMBL census" not in ablated_dossier
    assert "ChEMBL CLASS-3 scope and drift" not in ablated_dossier
    assert "CHEMBL67676" not in ablated_csv + ablated_dossier


def test_dossier_provenance_comes_from_the_supplied_validated_artifacts(
    fresh_acceptance, monkeypatch
):
    match_rows = deepcopy(load_match_rows())
    for row in match_rows.values():
        row["library_version"] = "test-library-version"
        row["census_date"] = "2099-01-02"
    census = deepcopy(load_chembl_lookup())
    census["retrieval_date"] = "2099-03-04"
    census["licence"] = "test validated census licence"
    monkeypatch.setattr(
        "bromodomain_triage.triage.render.load_match_rows", lambda: match_rows
    )
    monkeypatch.setattr(
        "bromodomain_triage.triage.render.load_library",
        lambda: SimpleNamespace(version="test-library-version"),
    )
    monkeypatch.setattr(
        "bromodomain_triage.triage.render.load_chembl_lookup", lambda: census
    )
    dossier = render_dossier(fresh_acceptance["report"])
    assert "library vtest-library-version" in dossier
    assert "library version `test-library-version`" in dossier
    assert "census retrieval date `2099-01-02`" in dossier
    assert "retrieval date `2099-03-04`" in dossier
    assert "licence: test validated census licence" in dossier
    assert f"library v{load_library().version}" not in dossier


def _contract_spec_path(root: Path) -> Path:
    """Resolve the contract across active, synced, and post-archive layouts."""

    relative = Path("specs/hit-triage-report/spec.md")
    active = root / "openspec/changes/add-hit-triage-report" / relative
    if active.is_file():
        return active
    canonical = root / "openspec/specs/hit-triage-report/spec.md"
    if canonical.is_file():
        return canonical
    archive_root = root / "openspec/changes/archive"
    archived = sorted(
        path
        for path in archive_root.glob(f"*-add-hit-triage-report/{relative.as_posix()}")
        if path.is_file()
    )
    if len(archived) == 1:
        return archived[0]
    if archived:
        choices = ", ".join(str(path) for path in archived)
        raise ValueError(f"ambiguous archived hit-triage-report contracts: {choices}")
    raise FileNotFoundError(
        "hit-triage-report contract not found in the active change, canonical main "
        "spec, or exactly one matching archive"
    )


@pytest.mark.parametrize(
    "present, expected",
    [
        (("active", "main", "archive"), "active"),
        (("main", "archive"), "main"),
        (("archive",), "archive"),
    ],
)
def test_contract_spec_resolution_priority(tmp_path, present, expected):
    paths = {
        "active": (
            tmp_path
            / "openspec/changes/add-hit-triage-report/specs/hit-triage-report/spec.md"
        ),
        "main": tmp_path / "openspec/specs/hit-triage-report/spec.md",
        "archive": (
            tmp_path
            / "openspec/changes/archive/2026-11-07-add-hit-triage-report"
            / "specs/hit-triage-report/spec.md"
        ),
    }
    for name in present:
        paths[name].parent.mkdir(parents=True, exist_ok=True)
        paths[name].write_text(name, encoding="utf-8")
    resolved = _contract_spec_path(tmp_path)
    assert resolved == paths[expected]
    assert resolved.read_text(encoding="utf-8") == expected


def test_contract_spec_resolution_requires_a_candidate(tmp_path):
    with pytest.raises(FileNotFoundError, match="active change.*canonical main.*archive"):
        _contract_spec_path(tmp_path)


def test_contract_spec_resolution_rejects_ambiguous_archives(tmp_path):
    for prefix in ("2026-11-07", "2026-11-08"):
        path = (
            tmp_path
            / f"openspec/changes/archive/{prefix}-add-hit-triage-report"
            / "specs/hit-triage-report/spec.md"
        )
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(prefix, encoding="utf-8")
    with pytest.raises(ValueError, match="ambiguous archived.*2026-11-07.*2026-11-08"):
        _contract_spec_path(tmp_path)


def test_fixture_class3_deviation_scope_is_exact_and_complete():
    fixture_columns = set(_csv_rows(FIXTURE_HITS_CSV)[0])
    exact_columns = set(CLASS1_COLUMNS) | set(EXACT_CHEMBL_CENSUS_COLUMNS)
    assert fixture_columns == exact_columns | {"motifs"} | CLASS3_MEASURED_COLUMNS
    assert exact_columns.isdisjoint(CLASS3_MEASURED_COLUMNS)


@pytest.mark.skipif(
    not (REPO_ROOT / "openspec").is_dir(),
    reason="the OpenSpec contract is available in local development checkouts",
)
def test_spec_class3_deviation_scope_is_exact_and_complete():
    spec_path = _contract_spec_path(REPO_ROOT)
    assert spec_path in {
        SPEC_PATH,
        REPO_ROOT / "openspec/specs/hit-triage-report/spec.md",
    }  # Canonical main is the valid synced contract location after archival.
    spec = spec_path.read_text(encoding="utf-8")
    requirement = spec.split("### Requirement: Ranked table and written dossier", 1)[1]
    normalised = " ".join(requirement.split())
    class3_sentences = [
        sentence for sentence in re.split(r"(?:\. |; )", normalised) if "MAY differ" in sentence
    ]
    assert len(class3_sentences) == 2  # Requirement and scenario, no other waiver.
    for sentence in class3_sentences:
        measured = set(re.findall(r"`([^`]+)`", sentence))
        assert measured == CLASS3_MEASURED_COLUMNS
    assert "No other produced-CSV cell is eligible for CLASS-3 deviation" in normalised
    assert "shall not be silently conformed" in normalised.casefold()
    assert "shall not replace the committed active-universe tier inputs" in normalised.casefold()
