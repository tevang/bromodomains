"""Real offline canonical baseline/5R4Z-holdout acceptance, shared once per module."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from bromodomain_triage.homology.artefacts import read_json, validate_calibration_status
from bromodomain_triage.orchestration.authority import ReadOnlyLedger
from bromodomain_triage.orchestration.persistence import sha256_file
from bromodomain_triage.orchestration.runner import CanonicalInputPaths
from bromodomain_triage.structures.store import read_records
from bromodomain_triage.triage.pipeline import CSV_PATH, DOSSIER_PATH
from bromodomain_triage.validation.calibration import CALIBRATION_FILENAME, TRANSFER_FILENAME
from bromodomain_triage.validation.coordinator import DEFAULT_REGRESSION_FIXTURE, run_validation
from bromodomain_triage.validation.execution import (
    FIVE_R4Z_SELECTOR,
    committed_hashes,
    resolve_selected_row,
)
from bromodomain_triage.validation.result import read_validation_result


def _selected_rows(database):
    expected = FIVE_R4Z_SELECTOR.as_dict()
    with ReadOnlyLedger(database) as ledger:
        return tuple(
            row for row in ledger.query(include_superseded=True)
            if all(row.get(name) == value for name, value in expected.items())
        )


def _selected_structures(path):
    return tuple(
        row for row in read_records(path)
        if row.get("pdb_id") == "5R4Z" and row.get("ccd") == "GWA"
        and row.get("domain_chain") == "A"
        and row.get("target_domain_id") == "Q6PL18:980-1094"
        and row.get("retained") is True and row.get("contacts_kac_asn") is True
    )


def _selected_justifications(path):
    document = json.loads(path.read_text(encoding="utf-8"))
    return tuple(
        row for motif in document["motifs"] for row in motif["justification"]
        if row.get("pdb_id") == "5R4Z" and row.get("ccd") == "GWA"
        and row.get("target_domain_id") == "Q6PL18:980-1094"
    )


def _b5_lookup(path):
    document = json.loads(path.read_text(encoding="utf-8"))
    return document["lookups"][FIVE_R4Z_SELECTOR.compound_id]["entries"]


def _normalized_scientific_and_gate_content(result):
    document = result.to_dict()
    return {
        key: document[key] for key in (
            "selector", "conclusions", "atad2", "calibration",
            "regression", "negative_controls", "gates", "passed",
        )
    }


@pytest.fixture(scope="module")
def real_validation(tmp_path_factory):
    root = tmp_path_factory.mktemp("real-validation-acceptance")
    paths = CanonicalInputPaths()
    before = committed_hashes(paths)
    fixture_before = sha256_file(DEFAULT_REGRESSION_FIXTURE)
    written = run_validation(
        run_root=root / "run", output_root=root / "output", paths=paths,
    )
    assert committed_hashes(paths) == before
    assert sha256_file(DEFAULT_REGRESSION_FIXTURE) == fixture_before
    assert read_validation_result(root / "output") == written.result
    return {
        "root": root, "paths": paths, "before": before, "written": written,
        "result": written.result, "output": root / "output", "run": root / "run",
    }


@pytest.fixture(scope="module")
def repeated_real_validation(real_validation, tmp_path_factory):
    """A second complete real command, isolated from and normalized against the first."""
    root = tmp_path_factory.mktemp("real-validation-acceptance-repeat")
    paths = real_validation["paths"]
    assert committed_hashes(paths) == real_validation["before"]
    fixture_before = sha256_file(DEFAULT_REGRESSION_FIXTURE)
    written = run_validation(
        run_root=root / "run", output_root=root / "output", paths=paths,
    )
    assert committed_hashes(paths) == real_validation["before"]
    assert sha256_file(DEFAULT_REGRESSION_FIXTURE) == fixture_before
    assert read_validation_result(root / "output") == written.result
    return {"result": written.result, "output": root / "output", "run": root / "run"}


def test_real_baseline_and_holdout_complete_every_canonical_worker_and_preserve_deliverables(real_validation):
    result = real_validation["result"]
    assert result.baseline.status == result.holdout.status == result.ablation.status == "completed"
    for stage in ("baseline", "holdout"):
        run_root = real_validation["run"] / "orchestrated" / stage
        manifest = json.loads((run_root / "manifest.json").read_text(encoding="utf-8"))
        children = {row["tool"]: row["status"] for row in manifest["child_runs"]}
        required = {
            "cached-structure-acquisition", "cached-bioactivity-acquisition",
            "cached-observation-acquisition", "cached-auxiliary-acquisition",
            "chemotype-inference", "homology-inference", "promiscuity-inference", "triage-assessor",
        }
        assert required <= children.keys()
        assert all(children[tool] in {"completed", "completed_empty"} for tool in required)
        assert {"acquisition", "curation", "inference", "feedback", "assessment"} <= set(manifest["completed_phases"])
        assert manifest["assessment_publication_committed"] is True
        for relative in (
            "published/chemotype/matches.jsonl", "published/homology/pocket_projections.json",
            "published/promiscuity/recurrence.json", "published/final-report/hit_triage_report.csv",
            "published/final-report/hit_triage_dossier.md",
        ):
            assert (run_root / relative).is_file(), relative

    assert (real_validation["output"] / "baseline" / "report.csv").read_bytes() == CSV_PATH.read_bytes()
    assert (real_validation["output"] / "baseline" / "report.md").read_bytes() == DOSSIER_PATH.read_bytes()
    assert result.regression.passed and result.regression.findings == ()
    assert result.negative_controls.passed and result.passed
    assert result.ablation.snapshot_id == result.baseline.snapshot_id
    source_matches = (
        real_validation["run"] / "orchestrated" / "baseline" /
        "published" / "chemotype" / "matches.jsonl"
    )
    binding = next(row for row in result.artifacts if row.stage == "ablation")
    assert binding.artifact_hashes["ablation/matches.jsonl"] == sha256_file(source_matches)
    assert result.ablation.artifact_hashes["chemotype_matches.jsonl"] == sha256_file(source_matches)
    assert (real_validation["output"] / "ablation" / "matches.jsonl").read_bytes() == source_matches.read_bytes()


def test_exact_5r4z_closure_is_censored_only_from_private_inputs(real_validation):
    paths = real_validation["paths"]
    private = real_validation["run"] / "private-holdout" / "inputs"
    assert len(_selected_structures(paths.structure_store)) == 1
    assert len(_selected_structures(private / "structure_evidence.jsonl")) == 0
    assert len(_selected_justifications(paths.library)) == 1
    assert len(_selected_justifications(private / "motif_library.json")) == 0
    assert sum(row.get("pdb_id") == "5R4Z" for row in _b5_lookup(paths.exact_lookup)) == 1
    censored_lookup = _b5_lookup(private / "exact_lookup_cache.json")
    assert not any(row.get("pdb_id") == "5R4Z" for row in censored_lookup)
    assert len(censored_lookup) == 4
    assert {row["label"] for row in censored_lookup} == {"non-bromodomain"}

    library = json.loads((private / "motif_library.json").read_text(encoding="utf-8"))
    independent = [
        row for motif in library["motifs"] for row in motif["justification"]
        if row.get("pdb_id") == "4A9J" and row.get("ccd") == "TYL"
    ]
    assert len(independent) == 1


def test_selected_row_is_present_in_real_baseline_but_absent_from_private_ledger_and_every_snapshot(real_validation):
    baseline_ledger = real_validation["run"] / "orchestrated" / "baseline" / "evidence" / "ledger.sqlite"
    selected = resolve_selected_row(baseline_ledger, FIVE_R4Z_SELECTOR)
    assert selected["provenance_ref"] == "5R4Z/GWA/A"
    assert len(_selected_rows(baseline_ledger)) == 1
    private_ledger = real_validation["run"] / "private-holdout" / "evidence" / "ledger.sqlite"
    assert _selected_rows(private_ledger) == ()
    snapshots = tuple((real_validation["run"] / "orchestrated" / "holdout" / "snapshots").glob("*.sqlite"))
    assert snapshots
    for snapshot in snapshots:
        assert _selected_rows(snapshot) == (), snapshot.name
    assert committed_hashes(real_validation["paths"]) == real_validation["before"]


def test_real_atad2_comparison_reports_actual_exact_analogue_routes_without_predetermining_direction(real_validation):
    result = real_validation["result"]
    aggregate = result.atad2
    assert aggregate.status in {"survives_via_other_evidence", "not_reached_without_held_out_row"}
    assert aggregate.baseline_conclusion_ids
    by_id = {row.identity.conclusion_id: row for row in result.conclusions}
    for conclusion_id in aggregate.baseline_conclusion_ids:
        row = by_id[conclusion_id]
        assert row.identity.hit == "Plate 4 B5"
        assert row.identity.target_domain_id == "Q6PL18:980-1094"
        assert row.identity.route_kind in {"exact_subject", "analogue_context"}
    if aggregate.status == "survives_via_other_evidence":
        assert aggregate.surviving_conclusion_ids
        for conclusion_id in aggregate.surviving_conclusion_ids:
            row = by_id[conclusion_id]
            assert row.outcome == "independently_reproduced" and row.holdout_present
            assert row.surviving_evidence_keys
            assert all(key.as_dict() != FIVE_R4Z_SELECTOR.as_dict() for key in row.surviving_evidence_keys)
        expected_exact = {
            row.identity.conclusion_id for row in by_id.values()
            if row.identity.conclusion_id in aggregate.surviving_conclusion_ids
            and row.identity.route_kind == "exact_subject"
        }
        expected_analogue = {
            row.identity.conclusion_id for row in by_id.values()
            if row.identity.conclusion_id in aggregate.surviving_conclusion_ids
            and row.identity.route_kind == "analogue_context"
        }
        assert set(aggregate.exact_subject_conclusion_ids) == expected_exact
        assert set(aggregate.analogue_conclusion_ids) == expected_analogue
    else:
        assert aggregate.surviving_conclusion_ids == ()
        assert aggregate.exact_subject_conclusion_ids == aggregate.analogue_conclusion_ids == ()
        assert all(by_id[value].outcome in {
            "single_record_retrieval", "lost_multiroute_or_threshold_dependent",
        } for value in aggregate.baseline_conclusion_ids)


def test_real_calibration_remains_awaiting_with_null_numeric_comparisons_and_unchanged_inputs(real_validation):
    result = real_validation["result"]
    homology_dir = real_validation["paths"].homology_dir
    committed = read_json(homology_dir / CALIBRATION_FILENAME, validate_calibration_status)
    assert committed["status"] == "awaiting_paired_screen"
    assert result.calibration.status == committed["status"]
    assert result.calibration.reason == committed["reason"]
    assert result.calibration.comparisons == ()
    assert result.calibration.input_hashes == {
        CALIBRATION_FILENAME: sha256_file(homology_dir / CALIBRATION_FILENAME),
        TRANSFER_FILENAME: sha256_file(homology_dir / TRANSFER_FILENAME),
    }
    assert committed_hashes(real_validation["paths"]) == real_validation["before"]


def test_real_negative_controls_and_pdb_only_ablation_match_observed_scientific_constraints(real_validation):
    controls = real_validation["result"].negative_controls
    by_hit = {row.hit: row for row in controls.checks}
    assert by_hit["Plate 2 B8"].observed_tier == "D"
    assert by_hit["Plate 4 F6"].observed_tier == "D"
    assert by_hit["Plate 2 B8"].qualifying_sets == by_hit["Plate 4 F6"].qualifying_sets == ()
    f8 = by_hit["Plate 5 F8"]
    assert f8.observed_tier == "B" and "chembl" in f8.qualifying_sets
    assert f8.recurrence_citation_count == 5
    assert f8.promiscuity_flag
    assert controls.ablation_f8_tier == "C"
    assert all(row.passed for row in controls.checks) and controls.passed


def test_two_complete_real_runs_have_identical_normalized_science_and_gates(
    real_validation, repeated_real_validation,
):
    first = real_validation["result"]
    second = repeated_real_validation["result"]
    assert first.baseline.status == first.holdout.status == "completed"
    assert second.baseline.status == second.holdout.status == "completed"
    assert first.ablation.status == second.ablation.status == "completed"
    assert first.ablation.snapshot_id == first.baseline.snapshot_id
    assert second.ablation.snapshot_id == second.baseline.snapshot_id
    assert _normalized_scientific_and_gate_content(first) == _normalized_scientific_and_gate_content(second)
    for run in (real_validation, repeated_real_validation):
        assert read_validation_result(run["output"]) == run["result"]
        ablation_binding = next(row for row in run["result"].artifacts if row.stage == "ablation")
        assert "ablation/matches.jsonl" in ablation_binding.artifact_hashes
    assert committed_hashes(real_validation["paths"]) == real_validation["before"]
