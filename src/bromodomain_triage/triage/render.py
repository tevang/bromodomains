"""Byte-stable ranked CSV/dossier with additive recurrence, alert and availability fields.

Legacy fixture columns and tier/ranking inputs remain unchanged. Ledger-bound
recurrence and ledger-independent medchem/ZINC records use separate post-render
resolvers so unavailable chemical space never becomes a numeric empty result.
"""

from __future__ import annotations

import csv
import io
from collections.abc import Mapping, Sequence
from pathlib import Path

from bromodomain_triage.chemistry.alerts import (
    AGGREGATION_FREQUENT_HITTER,
    REACTIVE_UNSTABLE,
    validate_alert_screen,
)
from bromodomain_triage.chemotypes.library import load_library
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.promiscuity.availability import validate_rendered_availability
from bromodomain_triage.promiscuity.observations import read_observations
from bromodomain_triage.promiscuity.recurrence import assess_recurrence
from bromodomain_triage.triage.assessments import HitAssessment, TriageReport
from bromodomain_triage.triage.chembl_census import load_chembl_lookup
from bromodomain_triage.triage.evidence import load_match_rows, resolve_claim_citations
from bromodomain_triage.triage.tiers import T_PROXIMITY

FIXTURE_COLUMNS = (
    "hit",
    "smiles",
    "MW",
    "HA",
    "cLogP",
    "TPSA",
    "RotB",
    "stereo",
    "motifs",
    "nn_tanimoto_PDB",
    "nn_tanimoto_ChEMBL",
    "is_substructure_of_PDB_BRD",
    "is_substructure_of_ChEMBL_BRD",
    "chembl_id",
    "chembl_activity_records",
    "pdb_bromodomain_entries",
    "pdb_entries_non_bromodomain",
    "evidence_tier",
    "promiscuity_flag",
)
STRENGTH_COLUMNS = ("measured_kd_uM", "ligand_efficiency", "best_measured_note")
PROMISCUITY_COLUMNS = (
    "promiscuity_liability",
    "observed_target_class_count",
    "unrelated_target_class_count",
    "promiscuity_target_classes",
    "promiscuity_observation_ids",
    "aggregation_frequent_hitter_alerts",
    "reactive_unstable_alerts",
    "medchem_alert_fingerprint",
    "growth_vector_id",
    "growth_vector_availability",
    "zinc_availability_record_id",
    "catalogue_analogue_count",
    "make_on_demand_analogue_count",
    "overlap_analogue_count",
    "distinct_analogue_union_count",
    "catalogue_supplier_ids",
    "make_on_demand_supplier_ids",
)
REPORT_COLUMNS = FIXTURE_COLUMNS + STRENGTH_COLUMNS + PROMISCUITY_COLUMNS
_BINDER_SET_LABELS = {"pdb": "PDB", "chembl": "ChEMBL"}


def _alert_cell(matches: Sequence[object]) -> str:
    if not matches:
        return "none"
    return " | ".join(
        "catalogue={0.catalogue},filter={0.filter_name},"
        "atom_indices=[{1}],matched_smiles={0.matched_smiles},"
        "match_fingerprint={0.match_fingerprint}".format(
            match, ",".join(str(index) for index in match.atom_indices)
        )
        for match in matches
    )


def _availability_csv_fields(assessment: HitAssessment) -> dict[str, str | int]:
    proposal = assessment.next_experiment
    if proposal is None:
        return {column: "" for column in PROMISCUITY_COLUMNS if column.startswith((
            "growth_vector_", "zinc_", "catalogue_", "make_on_demand_",
            "overlap_", "distinct_",
        ))}
    availability = proposal.availability
    return {
        "growth_vector_id": proposal.growth_vector_id,
        "growth_vector_availability": availability.status,
        "zinc_availability_record_id": availability.availability_record_id,
        "catalogue_analogue_count": "" if availability.catalogue_count is None else availability.catalogue_count,
        "make_on_demand_analogue_count": "" if availability.make_on_demand_count is None else availability.make_on_demand_count,
        "overlap_analogue_count": "" if availability.overlap_count is None else availability.overlap_count,
        "distinct_analogue_union_count": "" if availability.distinct_union_count is None else availability.distinct_union_count,
        "catalogue_supplier_ids": ";".join(availability.catalogue_supplier_ids),
        "make_on_demand_supplier_ids": ";".join(availability.make_on_demand_supplier_ids),
    }


def _fixed(value: float, digits: int) -> str:
    return f"{value:.{digits}f}"


def _fixture_tanimoto(value: float) -> str:
    """Match fixture precision (its exact-identity PDB anchor is written 1.0)."""

    return _fixed(value, 1) if value == 1.0 else _fixed(value, 2)


def report_columns(allowed_sets: Sequence[str] = ("pdb", "chembl")) -> tuple[str, ...]:
    """Return full fixture columns or an explicitly ablated, scope-safe schema."""

    scope = tuple(allowed_sets)
    if not scope or any(name not in {"pdb", "chembl"} for name in scope):
        raise ValueError("allowed_sets must be a non-empty subset of ('pdb', 'chembl')")
    excluded = set()
    if "pdb" not in scope:
        excluded.update({"nn_tanimoto_PDB", "is_substructure_of_PDB_BRD"})
    if "chembl" not in scope:
        excluded.update(
            {
                "nn_tanimoto_ChEMBL",
                "is_substructure_of_ChEMBL_BRD",
                # Full-universe census context is omitted, not presented as scoped evidence.
                "chembl_id",
                "chembl_activity_records",
            }
        )
    return tuple(column for column in REPORT_COLUMNS if column not in excluded)


def assessment_csv_row(
    assessment: HitAssessment, *, allowed_sets: Sequence[str] = ("pdb", "chembl")
) -> dict[str, str | int]:
    """Project one assessment without inspecting metrics outside its scope."""

    scope = tuple(allowed_sets)
    report_columns(scope)  # validate before keyed access
    descriptors = assessment.descriptors
    row: dict[str, str | int] = {
        "hit": assessment.hit,
        "smiles": assessment.smiles,
        "MW": _fixed(descriptors.mw, 1),
        "HA": descriptors.ha,
        "cLogP": _fixed(descriptors.clogp, 2),
        "TPSA": _fixed(descriptors.tpsa, 1),
        "RotB": descriptors.rotb,
        "stereo": descriptors.stereo,
        "motifs": assessment.motif_text,
        "pdb_bromodomain_entries": ";".join(assessment.structure.bromodomain_entries)
        or "none",
        "pdb_entries_non_bromodomain": len(assessment.structure.non_bromodomain_entries),
        "evidence_tier": assessment.tier.label,
        "promiscuity_flag": assessment.promiscuity_flag,
        "measured_kd_uM": ""
        if assessment.strength.measured_kd_um is None
        else _fixed(assessment.strength.measured_kd_um, 1),
        "ligand_efficiency": ""
        if assessment.strength.ligand_efficiency is None
        else _fixed(assessment.strength.ligand_efficiency, 3),
        "best_measured_note": assessment.best_measured_note,
    }
    recurrence = getattr(assessment, "recurrence", None)
    alert_screen = getattr(assessment, "alert_screen", None)
    row.update({
        "promiscuity_liability": "" if recurrence is None else str(recurrence.promiscuity_liability).lower(),
        "observed_target_class_count": "" if recurrence is None else recurrence.observed_class_count,
        "unrelated_target_class_count": "" if recurrence is None else recurrence.unrelated_group_count,
        "promiscuity_target_classes": "none" if recurrence is not None and not recurrence.target_classes else (
            "" if recurrence is None else ";".join(recurrence.target_classes)
        ),
        "promiscuity_observation_ids": "none" if recurrence is not None and not recurrence.observation_ids else (
            "" if recurrence is None else ";".join(recurrence.observation_ids)
        ),
        "aggregation_frequent_hitter_alerts": "" if alert_screen is None else _alert_cell(alert_screen.by_category(AGGREGATION_FREQUENT_HITTER)),
        "reactive_unstable_alerts": "" if alert_screen is None else _alert_cell(alert_screen.by_category(REACTIVE_UNSTABLE)),
        "medchem_alert_fingerprint": "" if alert_screen is None else alert_screen.fingerprint,
    })
    row.update(_availability_csv_fields(assessment))
    if "pdb" in scope:
        row.update(
            {
                "nn_tanimoto_PDB": _fixture_tanimoto(assessment.tier.nn_tanimoto["pdb"]),
                "is_substructure_of_PDB_BRD": assessment.tier.containment["pdb"],
            }
        )
    if "chembl" in scope:
        row.update(
            {
                "nn_tanimoto_ChEMBL": _fixed(assessment.tier.nn_tanimoto["chembl"], 2),
                "is_substructure_of_ChEMBL_BRD": assessment.tier.containment["chembl"],
                "chembl_id": assessment.chembl_id,
                "chembl_activity_records": assessment.chembl_activity_records,
            }
        )
    return row


def render_csv(report: TriageReport) -> str:
    buffer = io.StringIO(newline="")
    columns = report_columns(report.allowed_sets)
    writer = csv.DictWriter(buffer, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    for assessment in report.assessments:
        row = assessment_csv_row(assessment, allowed_sets=report.allowed_sets)
        if set(row) != set(columns):
            raise ValueError(f"internal CSV column mismatch for {assessment.hit}")
        writer.writerow(row)
    return buffer.getvalue()


def format_ref(ref: Mapping[str, object]) -> str:
    base = (
        f"{ref['evidence_type']}|{ref['provenance_kind']}:{ref['provenance_ref']}|"
        f"{ref['compound_id']}|{ref['target_domain_id']}"
    )
    if ref.get("assay_observable"):
        base += f"|observable={ref['assay_observable']}"
    return base


def _citation_lines(refs: Sequence[Mapping[str, object]]) -> list[str]:
    return [f"  - `{format_ref(ref)}`" for ref in refs]


def _claim_citations(report: TriageReport, claim: str) -> list[str]:
    refs = report.claim_refs.get(claim)
    if refs is None:
        raise ValueError(f"{claim} claim_refs are incomplete")
    return _citation_lines(refs)


def render_dossier(
    report: TriageReport,
    *,
    match_rows: Mapping[str, Mapping[str, object]] | None = None,
    library=None,
    chembl_lookup: Mapping[str, object] | None = None,
) -> str:
    """Render every evidence-facing statement with stable row content keys.

    Orchestrated callers pass the final snapshot's already-loaded artifact set;
    omitted arguments retain the legacy committed-input behavior.
    """

    scope = report.allowed_sets
    scope_label = " + ".join(scope)
    scope_note = f"Binder-set scope: `{scope_label}`"
    if set(scope) != {"pdb", "chembl"}:
        scope_note += "; excluded binder metrics, census context, and citations are omitted"
    scope_note += "."
    lines = [
        "# Disclosed CaBdf1-BD2 fragment-hit triage dossier",
        "",
        "## Acceptance triage",
        "",
        "Eight disclosed hits are assigned in evaluator order A→B→C→D. Rows are "
        "ranked by tier and then maximum reported nearest-neighbour evidence; nearest "
        "neighbour scores are rounded only for display. Each evidence-facing claim "
        "below carries stable ledger content keys under its hit section.",
        scope_note,
        "",
    ]
    headers = ["Hit", "Tier", "Motifs"]
    numeric_columns = 0
    for name in scope:
        headers.append(f"NN {_BINDER_SET_LABELS[name]}")
        numeric_columns += 1
    for name in scope:
        headers.append(f"Substructure {_BINDER_SET_LABELS[name]}")
        numeric_columns += 1
    headers.extend(["KD (µM)", "LE (kcal/mol/HA)"])
    numeric_columns += 2
    separators = ["---"] * 3 + ["---:"] * numeric_columns
    lines.extend(
        [
            "| " + " | ".join(headers) + " |",
            "|" + "|".join(separators) + "|",
        ]
    )
    for assessment in report.assessments:
        row = assessment_csv_row(assessment, allowed_sets=scope)
        cells = [assessment.hit, assessment.tier.tier, assessment.motif_text]
        for name in scope:
            key = f"nn_tanimoto_{_BINDER_SET_LABELS[name]}"
            cells.append(str(row[key]))
        for name in scope:
            key = f"is_substructure_of_{_BINDER_SET_LABELS[name]}_BRD"
            cells.append(str(row[key]))
        cells.extend(
            [
                str(row["measured_kd_uM"] or "not measured"),
                str(row["ligand_efficiency"] or "not derived"),
            ]
        )
        lines.append("| " + " | ".join(cells) + " |")

    lines.extend(
        [
            "",
            "## Best-measured versus best-supported",
            "",
            report.tension_statement,
            "",
            "Citations:",
            *_claim_citations(report, "best-measured/best-supported tension"),
            "",
            "## Tier A/B next experiments",
            "",
        ]
    )
    for assessment in report.assessments:
        proposal = assessment.next_experiment
        if proposal is None:
            continue
        availability = proposal.availability
        count = lambda value: "unknown" if value is None else str(value)
        suppliers = lambda values, unknown: ";".join(values) if values else ("unknown" if unknown else "none")
        counts_unknown = availability.catalogue_count is None
        lines.extend(
            [
                f"### {assessment.hit} — tier {assessment.tier.tier}",
                "",
                f"- **Growth vector:** {proposal.growth_vector}",
                f"- **Growth-vector identity:** `{proposal.growth_vector_id}`",
                f"- **Nearest literature analogue:** {proposal.nearest_analogue}",
                f"- **Discriminating experiment:** {proposal.discriminating_experiment}",
                f"- **Growth-vector availability:** {availability.status}; "
                f"catalogue={count(availability.catalogue_count)}; "
                f"make-on-demand={count(availability.make_on_demand_count)}; "
                f"overlap={count(availability.overlap_count)}; "
                f"distinct union={count(availability.distinct_union_count)}.",
                f"- **Availability suppliers:** catalogue="
                f"{suppliers(availability.catalogue_supplier_ids, counts_unknown)}; "
                f"make-on-demand={suppliers(availability.make_on_demand_supplier_ids, counts_unknown)}.",
                f"- **Availability derived record:** `{availability.availability_record_id}` "
                f"(mcp-zinc state `{availability.state}`; null counts mean unknown, never zero).",
                "- **Proposal citations:**",
                *_citation_lines(proposal.evidence_refs),
                "",
            ]
        )

    lines.extend(["## Per-hit evidence and citations", ""])
    for assessment in sorted(report.assessments, key=lambda item: item.hit):
        lines.extend(
            [
                f"### {assessment.hit}",
                "",
                f"- **Tier {assessment.tier.tier}:** {assessment.tier.rationale}",
                f"- **Recognised motifs:** {assessment.motif_text}.",
                f"- **PDB exact lookup:** bromodomain="
                f"{';'.join(assessment.structure.bromodomain_entries) or 'none'}; "
                f"non-bromodomain={';'.join(assessment.structure.non_bromodomain_entries) or 'none'}; "
                f"promiscuity flag={assessment.promiscuity_flag or 'none'}. "
                f"Cache basis={assessment.structure.label_basis}, retrieved "
                f"{assessment.structure.retrieval_date}.",
            ]
        )
        recurrence = getattr(assessment, "recurrence", None)
        if recurrence is not None:
            liability = recurrence.liability_text or "below the three-unrelated-group liability threshold"
            lines.append(
                "- **Observed non-bromodomain recurrence:** "
                f"PDB entries={recurrence.pdb_entry_count}; "
                f"distinct observed classes={recurrence.observed_class_count}; "
                f"distinct unrelated groups={recurrence.unrelated_group_count}; "
                f"classes={';'.join(recurrence.target_classes) or 'none'}; "
                f"liability={liability}; observations="
                f"{';'.join(recurrence.observation_ids) or 'none'}. Recurrence is liability context, never tier support."
            )
        alert_screen = getattr(assessment, "alert_screen", None)
        if alert_screen is not None:
            lines.append(
                "- **Advisory medchem screen (not an experimental outcome):** "
                f"medchem `{alert_screen.medchem_version}`; catalogue rules "
                f"`{alert_screen.catalogue_rule_version}`; standardised parent "
                f"`{alert_screen.parent_compound_id}`; screen fingerprint "
                f"`{alert_screen.fingerprint}`."
            )
            for category, label in (
                (AGGREGATION_FREQUENT_HITTER, "Aggregation/frequent-hitter-risk alerts"),
                (REACTIVE_UNSTABLE, "Reactive/unstable-group alerts"),
            ):
                lines.append(f"- **{label}:**")
                matches = alert_screen.by_category(category)
                if matches:
                    lines.extend(f"  - `{_alert_cell((match,))}`" for match in matches)
                else:
                    lines.append("  - none")
        metric_parts = []
        for name in scope:
            universe = "PDB" if name == "pdb" else "ChEMBL active-universe"
            metric_parts.append(
                f"{universe} containment={assessment.tier.containment[name]}, "
                f"NN={assessment.tier.nn_tanimoto[name]:.6f}"
            )
        mmp_parts = [
            f"{assessment.tier.mmp_context[name]} {_BINDER_SET_LABELS[name]}"
            for name in scope
        ]
        lines.append(
            "- **Binder metrics:** "
            + "; ".join(metric_parts)
            + ". MMP totals are context only ("
            + ", ".join(mmp_parts)
            + ") and never tier inputs."
        )
        if "chembl" in scope:
            lines.append(
                f"- **Disclosed-hit ChEMBL census:** {assessment.chembl_id}, "
                f"{assessment.chembl_activity_records} activity records (full-universe "
                "compound context, not an additional scoped tier metric)."
            )
        if assessment.strength.measured_kd_mm is not None:
            lines.append(
                f"- **Measured strength:** KD {assessment.strength.measured_kd_mm:.3f} "
                f"± {assessment.strength.kd_uncertainty_mm:.3f} mM "
                f"({assessment.strength.measured_kd_um:.1f} µM); LE "
                f"{assessment.strength.ligand_efficiency:.3f} kcal/mol/HA, derived "
                "from the committed extract at 298.15 K and kept separate from tier."
            )
        else:
            lines.append("- **Measured strength:** no KD in the sanctioned screen extract.")
        lines.extend(
            [
                "- **Tier citations:**",
                *_claim_citations(report, f"{assessment.hit}:tier"),
                "- **Match-metric citations:**",
                *_claim_citations(report, f"{assessment.hit}:match metrics"),
            ]
        )
        if assessment.motifs:
            lines.extend(
                [
                    "- **Motif-justification citations:**",
                    *_claim_citations(report, f"{assessment.hit}:motifs"),
                ]
            )
        if (
            assessment.structure.bromodomain_entries
            or assessment.structure.non_bromodomain_entries
        ):
            lines.extend(
                [
                    "- **PDB exact-lookup subject citations (entries are in the committed cache):**",
                    *_claim_citations(report, f"{assessment.hit}:PDB exact lookup"),
                ]
            )
        if recurrence is not None and recurrence.evidence_refs:
            lines.extend(
                [
                    "- **Recurrence structural-observation citations:**",
                    *_claim_citations(report, f"{assessment.hit}:recurrence"),
                ]
            )
        if assessment.strength.kd_evidence_ref is not None:
            lines.extend(
                [
                    "- **Strength citations:**",
                    *_claim_citations(report, f"{assessment.hit}:strength"),
                ]
            )
        lines.append("")

    if "chembl" in scope:
        lines.extend(
            [
                "## ChEMBL CLASS-3 scope and drift",
                "",
                "The tierer uses the committed active ChEMBL universe. Compound IDs and "
                "whole-ChEMBL activity totals come from the separate exact-structure "
                "`disclosed_hit_chembl_lookup.json` census. The whole-record comparison "
                "includes every seeded-target activity row with SMILES and no pActivity/"
                "ledger-status gate; it is reported beside the fixture and active-universe "
                "values, never substituted into tiering.",
                "If whole-record measurements were instead used as tier inputs, they would "
                "additionally promote exactly Plate 1 E7 and Plate 5 E9 to B. That alternative "
                "is not implemented: both remain C under the committed active-universe inputs.",
                "",
                "| Hit | Fixture NN | Active NN | Whole-record NN | Fixture containment | Active containment | Whole-record containment | Whole-record deviation |",
                "|---|---:|---:|---:|---:|---:|---:|---|",
            ]
        )
        for assessment in sorted(report.assessments, key=lambda item: item.hit):
            drift = assessment.chembl_drift
            deviations = []
            if not drift["nn_reproduced_at_fixture_precision"]:
                deviations.append("NN differs")
            if not drift["containment_reproduced"]:
                deviations.append("containment differs")
            deviation_note = "; ".join(deviations) or "none; both cells reproduced"
            lines.append(
                f"| {assessment.hit} | {float(drift['fixture_nn_tanimoto_ChEMBL']):.2f} | "
                f"{assessment.tier.nn_tanimoto['chembl']:.2f} | "
                f"{float(drift['whole_record_nn_tanimoto_ChEMBL']):.6f} | "
                f"{drift['fixture_is_substructure_of_ChEMBL_BRD']} | "
                f"{assessment.tier.containment['chembl']} | "
                f"{drift['whole_record_is_substructure_of_ChEMBL_BRD']} | "
                f"{deviation_note} |"
            )

    match_values = list((match_rows if match_rows is not None else load_match_rows()).values())
    library = library or load_library()
    if str(match_values[0]["library_version"]) != str(library.version):
        raise ValueError("rendered match/library provenance differs")
    lines.extend(
        [
            "",
            "## Method and provenance",
            "",
            f"- Proximity threshold: `{T_PROXIMITY:.2f}`; B requires containment ≥1 "
            "and nearest-neighbour Tanimoto at/above threshold in the same set. "
            "Evaluator order is A→B→C→D; MMP is context only.",
            "- Direct A evidence is restricted to seeded-domain `structural_pose` rows. "
            "Non-bromodomain exact-cache entries are promiscuity context, never A support.",
            "- Strength values are read only from "
            "`data/ingest/disclosed_hit_screen_extract.csv`; LE = |RT ln(KD in M)|/HA "
            "at 298.15 K. Strength never feeds tier assignment.",
            f"- Motifs are most-specific-suppressed display labels from library v{library.version}; "
            "every label resolves to retained `contacts_kac_asn=true` store justifications.",
            f"- Match census fingerprint: `{match_values[0]['census_fingerprint']}`; "
            f"library version `{library.version}`; census retrieval "
            f"date `{match_values[0]['census_date']}`.",
        ]
    )
    if "chembl" in scope:
        chembl_lookup = chembl_lookup or load_chembl_lookup()
        lines.append(
            "- ChEMBL compound census is pinned in "
            "`data/triage/disclosed_hit_chembl_lookup.json`; retrieval date "
            f"`{chembl_lookup['retrieval_date']}`; licence: {chembl_lookup['licence']}."
        )
    lines.extend(
        [
            "- The triage assessor performs no network access and appends no public "
            "evidence. A fresh offline replay supplies ledger rows for the post-render "
            "citation gate. Stable content keys, not environment-local UUIDs, are rendered.",
            "",
        ]
    )
    return "\n".join(lines)


def _validate_derived_report_records(
    report: TriageReport,
    csv_text: str,
    dossier: str,
    *,
    observations: Sequence[Mapping[str, object]] | None = None,
) -> None:
    """Recompute chemistry/service claims and verify their rendered source IDs."""

    observations = list(observations) if observations is not None else read_observations()
    for assessment in report.assessments:
        expected_recurrence = assess_recurrence(assessment.compound_id, observations)
        if assessment.recurrence != expected_recurrence:
            raise ValueError(f"{assessment.hit}: recurrence claim is stale or contradictory")
        if assessment.recurrence.evidence_refs:
            claim = f"{assessment.hit}:recurrence"
            if report.claim_refs.get(claim) != assessment.recurrence.evidence_refs:
                raise ValueError(f"{assessment.hit}: recurrence claim_refs are incomplete")
        for observation_id in assessment.recurrence.observation_ids:
            if observation_id not in csv_text or observation_id not in dossier:
                raise ValueError(f"{assessment.hit}: recurrence observation ID was not rendered")

        validate_alert_screen(assessment.smiles, assessment.alert_screen)
        if (
            assessment.alert_screen.fingerprint not in csv_text
            or assessment.alert_screen.fingerprint not in dossier
        ):
            raise ValueError(f"{assessment.hit}: medchem screen fingerprint was not rendered")
        for match in assessment.alert_screen.matches:
            if match.match_fingerprint not in csv_text or match.match_fingerprint not in dossier:
                raise ValueError(f"{assessment.hit}: medchem match fingerprint was not rendered")

        proposal = assessment.next_experiment
        if proposal is None:
            continue
        availability = proposal.availability
        validate_rendered_availability(availability)
        if (
            availability.growth_vector_id != proposal.growth_vector_id
            or availability.source_record.get("query", {}).get("growth_vector_context")
            != dict(proposal.growth_vector_context)
        ):
            raise ValueError(f"{assessment.hit}: availability query/vector mismatch")
        for token in (
            proposal.growth_vector_id,
            availability.availability_record_id,
            availability.status,
        ):
            if token not in csv_text or token not in dossier:
                raise ValueError(f"{assessment.hit}: availability source/status was not rendered: {token}")


def render_validated_report(
    report: TriageReport,
    ledger: Ledger,
    *,
    match_rows: Mapping[str, Mapping[str, object]] | None = None,
    library=None,
    chembl_lookup: Mapping[str, object] | None = None,
    observations: Sequence[Mapping[str, object]] | None = None,
) -> tuple[str, str]:
    """Render first, then resolve ledger and typed derived-record claims."""

    csv_text = render_csv(report)
    dossier = render_dossier(
        report, match_rows=match_rows, library=library, chembl_lookup=chembl_lookup,
    )
    _validate_derived_report_records(report, csv_text, dossier, observations=observations)
    resolved = resolve_claim_citations(ledger, report.claim_refs)
    for claim, refs in report.claim_refs.items():
        for ref in refs:
            token = f"{ref['provenance_kind']}:{ref['provenance_ref']}"
            if token not in dossier:
                raise ValueError(f"rendered citation for {claim!r} is absent: {token}")
    if not resolved:
        raise ValueError("post-render citation gate received no claims")
    return csv_text, dossier


def write_report(
    report: TriageReport,
    ledger: Ledger,
    csv_path: str | Path,
    dossier_path: str | Path,
    *,
    match_rows: Mapping[str, Mapping[str, object]] | None = None,
    library=None,
    chembl_lookup: Mapping[str, object] | None = None,
    observations: Sequence[Mapping[str, object]] | None = None,
) -> tuple[Path, Path]:
    csv_text, dossier = render_validated_report(
        report, ledger, match_rows=match_rows, library=library,
        chembl_lookup=chembl_lookup, observations=observations,
    )
    paths = (Path(csv_path), Path(dossier_path))
    for path, text in zip(paths, (csv_text, dossier)):
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(path.suffix + ".tmp")
        temporary.write_text(text, encoding="utf-8", newline="")
        temporary.replace(path)
    return paths


__all__ = [
    "FIXTURE_COLUMNS",
    "PROMISCUITY_COLUMNS",
    "REPORT_COLUMNS",
    "STRENGTH_COLUMNS",
    "assessment_csv_row",
    "format_ref",
    "render_csv",
    "report_columns",
    "render_dossier",
    "render_validated_report",
    "write_report",
]
