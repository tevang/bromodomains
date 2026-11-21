"""External regression pins, real negative controls, and PDB-only ablation."""
from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from bromodomain_triage.chemotypes.library import load_library
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.orchestration.authority import ReadOnlyLedger
from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.persistence import sha256_file
from bromodomain_triage.promiscuity.availability import read_availability_store
from bromodomain_triage.promiscuity.observations import read_observations
from bromodomain_triage.targets import load_seed
from bromodomain_triage.triage.assessments import (
    TriageReport,
    assemble_report,
    build_assessments,
    load_chembl_drift,
)
from bromodomain_triage.triage.chembl_census import load_chembl_lookup
from bromodomain_triage.triage.evidence import load_exact_structure_evidence, load_match_rows
from bromodomain_triage.triage.render import write_report
from bromodomain_triage.triage.strength import load_disclosed_hit_strengths

from .execution import CanonicalValidationRun, HoldoutError, _safe_output_path
from .models import (
    DriftReason,
    EvidenceKey,
    ExecutionLineage,
    NegativeControlCheck,
    NegativeControlResult,
    RegressionFinding,
    RegressionFixture,
    RegressionPin,
    RegressionResult,
)


@dataclass(frozen=True)
class AblationRun:
    report: TriageReport
    lineage: ExecutionLineage
    csv_path: Path
    dossier_path: Path
    match_path: Path


def load_regression_fixture(path: str | Path) -> RegressionFixture:
    source = Path(path)
    try:
        document = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ContractError(f"regression fixture cannot be read: {source.name}") from exc
    return RegressionFixture.from_dict(document)


def pins_from_report(report: TriageReport) -> tuple[RegressionPin, ...]:
    return tuple(
        RegressionPin(hit=assessment.hit, rank=rank, tier=assessment.tier.tier)
        for rank, assessment in enumerate(report.assessments, 1)
    )


def _finding(
    hit: str, code: str, expected: RegressionPin | None,
    observed: RegressionPin | None, reason: str,
) -> RegressionFinding:
    return RegressionFinding(
        hit=hit, code=code,
        expected_rank=expected.rank if expected else None,
        observed_rank=observed.rank if observed else None,
        expected_tier=expected.tier if expected else None,
        observed_tier=observed.tier if observed else None,
        reason=reason,
    )


def _drift_applies(
    reason: DriftReason, hit: str,
    expected: RegressionPin | None, observed: RegressionPin | None,
    fixture: RegressionFixture,
) -> bool:
    return (
        reason.hit == hit and reason.rule_version == fixture.rule_version
        and reason.input_set_id == fixture.input_set_id
        and reason.old_rank == (expected.rank if expected else None)
        and reason.new_rank == (observed.rank if observed else None)
        and reason.old_tier == (expected.tier if expected else None)
        and reason.new_tier == (observed.tier if observed else None)
    )


def evaluate_regression(
    observed: Sequence[RegressionPin], fixture: RegressionFixture,
) -> RegressionResult:
    """Fail every unexplained difference and every stale/duplicate unused reason."""
    observed_by_hit = {pin.hit: pin for pin in observed}
    if len(observed_by_hit) != len(observed) or len({pin.rank for pin in observed}) != len(observed):
        raise ContractError("observed regression rows require unique hit names and ranks")
    expected_by_hit = {pin.hit: pin for pin in fixture.pins}
    findings: list[RegressionFinding] = []
    applied: list[DriftReason] = []
    claimed_reasons: set[int] = set()

    for hit in sorted(set(expected_by_hit) | set(observed_by_hit)):
        expected = expected_by_hit.get(hit)
        actual = observed_by_hit.get(hit)
        changed = (
            expected is None or actual is None
            or (expected.rank, expected.tier) != (actual.rank, actual.tier)
        )
        candidates = [row for row in fixture.drift_reasons if row.hit == hit]
        if not changed:
            for reason in candidates:
                code = (
                    "stale_drift_reason"
                    if (reason.rule_version, reason.input_set_id) != (fixture.rule_version, fixture.input_set_id)
                    else "inapplicable_drift_reason"
                )
                findings.append(_finding(hit, code, expected, actual,
                    f"{code}: no baseline difference exists for this record"))
            continue
        exact = [row for row in candidates if _drift_applies(row, hit, expected, actual, fixture)]
        if len(exact) == 1 and len(candidates) == 1:
            applied.append(exact[0])
            claimed_reasons.add(id(exact[0]))
            continue
        code = (
            "unexplained_hit_set_drift" if expected is None or actual is None
            else "unexplained_tier_drift" if expected.tier != actual.tier
            else "unexplained_rank_drift"
        )
        if not candidates:
            reason_text = "missing_drift_reason"
        elif len(candidates) > 1:
            reason_text = "duplicate_drift_reason" if len(exact) > 1 or len(candidates) > 1 else "inapplicable_drift_reason"
        else:
            candidate = candidates[0]
            reason_text = (
                "stale_drift_reason"
                if (candidate.rule_version, candidate.input_set_id) != (fixture.rule_version, fixture.input_set_id)
                else "inapplicable_drift_reason"
            )
        findings.append(_finding(hit, code, expected, actual, reason_text))
        if len(candidates) > 1:
            findings.append(_finding(hit, "duplicate_drift_reason", expected, actual,
                "duplicate_drift_reason: one difference requires exactly one complete record"))

    # A record for a hit outside the expected/observed universe, or otherwise
    # not consumed by its exact complete old/new transition, cannot be ignored.
    for reason in fixture.drift_reasons:
        if id(reason) in claimed_reasons or reason.hit in set(expected_by_hit) | set(observed_by_hit):
            continue
        findings.append(_finding(reason.hit, "inapplicable_drift_reason", None, None,
            "inapplicable_drift_reason: hit is absent from both baseline sets"))

    return RegressionResult(
        fixture_fingerprint=fixture.fingerprint,
        findings=tuple(findings), applied_drift_reasons=tuple(applied),
        passed=not findings,
    )


def _check(hit: str, tier: str, *, failures: Sequence[str] = (), flag: str = "",
           recurrence_count: int = 0, qualifying_sets: Sequence[str] = ()) -> NegativeControlCheck:
    return NegativeControlCheck(
        hit=hit, observed_tier=tier, failures=tuple(failures), promiscuity_flag=flag,
        recurrence_citation_count=recurrence_count, qualifying_sets=tuple(qualifying_sets),
        passed=not failures,
    )


def evaluate_negative_controls(baseline: TriageReport, ablation: TriageReport) -> NegativeControlResult:
    by_hit = {row.hit: row for row in baseline.assessments}
    ablated_by_hit = {row.hit: row for row in ablation.assessments}
    required = {"Plate 2 B8", "Plate 4 F6", "Plate 5 F8"}
    if not required.issubset(by_hit) or "Plate 5 F8" not in ablated_by_hit:
        raise ContractError("negative controls are absent from the real baseline/ablation reports")
    if ablation.allowed_sets != ("pdb",):
        raise ContractError("negative-control ablation must use the established PDB-only report scope")

    checks = []
    for hit in ("Plate 2 B8", "Plate 4 F6"):
        row = by_hit[hit]
        failures = []
        if row.tier.tier != "D":
            failures.append(f"{hit}: observed_tier={row.tier.tier}, expected=D")
        if row.tier.qualifying_sets:
            failures.append(f"{hit}: observed_qualifying_sets={list(row.tier.qualifying_sets)}")
        promoted_refs = [
            ref for ref in row.tier.evidence_refs
            if ref.get("provenance_kind") in {"pdb_id", "chembl_activity_id"}
        ]
        if promoted_refs:
            observed_support = ", ".join(
                f"{ref.get('provenance_kind')}:{ref.get('provenance_ref')}" for ref in promoted_refs
            )
            failures.append(
                f"{hit}: non-bromodomain context entered positive tier support; "
                f"observed_tier={row.tier.tier}; observed_support={observed_support}"
            )
        if row.structure.bromodomain_entries:
            failures.append(f"{hit}: observed_bromodomain_entries={list(row.structure.bromodomain_entries)}")
        checks.append(_check(hit, row.tier.tier, failures=failures,
                             qualifying_sets=row.tier.qualifying_sets))

    f8 = by_hit["Plate 5 F8"]
    failures = []
    if f8.tier.tier != "B":
        failures.append(f"Plate 5 F8: observed_tier={f8.tier.tier}, expected=B")
    if "chembl" not in f8.tier.qualifying_sets:
        failures.append(f"Plate 5 F8: baseline B lacks independent ChEMBL qualification; observed={list(f8.tier.qualifying_sets)}")
    if len(f8.recurrence.evidence_refs) != 5 or not f8.recurrence.promiscuity_liability or not f8.promiscuity_flag:
        failures.append(
            "Plate 5 F8: observed recurrence citations/liability="
            f"{len(f8.recurrence.evidence_refs)}/{f8.recurrence.promiscuity_liability}/{f8.promiscuity_flag!r}"
        )
    tier_keys = {EvidenceKey.from_row(ref) for ref in f8.tier.evidence_refs}
    recurrence_keys = {EvidenceKey.from_row(ref) for ref in f8.recurrence.evidence_refs}
    if tier_keys & recurrence_keys:
        failures.append("Plate 5 F8: recurrence references entered tier support")
    ablated_f8 = ablated_by_hit["Plate 5 F8"]
    checks.append(_check(
        "Plate 5 F8", f8.tier.tier, failures=failures, flag=f8.promiscuity_flag,
        recurrence_count=len(f8.recurrence.evidence_refs), qualifying_sets=f8.tier.qualifying_sets,
    ))
    return NegativeControlResult(
        checks=tuple(checks), ablation_f8_tier=ablated_f8.tier.tier,
        passed=all(check.passed for check in checks) and ablated_f8.tier.tier == "C",
    )


def run_pdb_only_ablation(
    baseline: CanonicalValidationRun, *, output_root: str | Path,
) -> AblationRun:
    """Reassess the final real baseline snapshot through the established assessor."""
    if baseline.stage != "baseline" or baseline.lineage.status != "completed":
        raise HoldoutError("PDB-only ablation requires a completed real baseline")
    output_root = Path(output_root)
    csv_path = _safe_output_path(output_root / "ablation.csv", output_root,
                                 baseline.result.csv_path)
    dossier_path = _safe_output_path(output_root / "ablation.md", output_root,
                                     baseline.result.dossier_path)
    paths = baseline.paths
    match_path = baseline.run_root / "published" / "chemotype" / "matches.jsonl"
    snapshot_path = baseline.run_root / "snapshots" / "final.sqlite"
    if not match_path.is_file() or not snapshot_path.is_file():
        raise HoldoutError("real baseline final snapshot or regenerated match artifact is missing")
    match_rows = load_match_rows(match_path)
    library = load_library(paths.library)
    observations = read_observations(paths.observations, exact_lookup_path=paths.exact_lookup)
    with ReadOnlyLedger(snapshot_path) as ledger:
        assessments = build_assessments(
            ledger, allowed_sets=("pdb",), library=library, seed=load_seed(paths.seed),
            strengths=load_disclosed_hit_strengths(paths.screen_extract, fixture_csv=paths.query_structures),
            match_rows=match_rows,
            structures=load_exact_structure_evidence(paths.exact_lookup, fixture_csv=paths.query_structures),
            chembl_lookup=load_chembl_lookup(paths.chembl_lookup),
            chembl_drift=load_chembl_drift(paths.chembl_drift),
            observations=observations,
            availability_records=read_availability_store(paths.availability),
            fixture_csv=paths.query_structures, structure_store_path=paths.structure_store,
        )
        report = assemble_report(assessments, allowed_sets=("pdb",))
        write_report(
            report, ledger, csv_path, dossier_path, match_rows=match_rows,
            library=library, chembl_lookup=load_chembl_lookup(paths.chembl_lookup),
            observations=observations,
        )
    lineage = ExecutionLineage(
        stage="ablation", status="completed",
        completed_phases=("assessment", "citation_resolution"),
        input_hashes=dict(baseline.lineage.input_hashes),
        artifact_hashes={
            "ablation.csv": sha256_file(csv_path),
            "ablation.md": sha256_file(dossier_path),
            "chemotype_matches.jsonl": sha256_file(match_path),
        },
        snapshot_id=baseline.result.final_snapshot_id,
    )
    return AblationRun(
        report=report, lineage=lineage, csv_path=csv_path,
        dossier_path=dossier_path, match_path=match_path,
    )


__all__ = [
    "AblationRun", "evaluate_negative_controls", "evaluate_regression",
    "load_regression_fixture", "pins_from_report", "run_pdb_only_ablation",
]
