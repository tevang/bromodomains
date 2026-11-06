"""Byte-stable ranked CSV and templated Markdown triage dossier."""

from __future__ import annotations

import csv
import io
from collections.abc import Mapping, Sequence
from pathlib import Path

from bromodomain_triage.ledger import Ledger
from bromodomain_triage.triage.assessments import HitAssessment, TriageReport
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
REPORT_COLUMNS = FIXTURE_COLUMNS + STRENGTH_COLUMNS


def _fixed(value: float, digits: int) -> str:
    return f"{value:.{digits}f}"


def _fixture_tanimoto(value: float) -> str:
    """Match fixture precision (its exact-identity PDB anchor is written 1.0)."""

    return _fixed(value, 1) if value == 1.0 else _fixed(value, 2)


def assessment_csv_row(assessment: HitAssessment) -> dict[str, str | int]:
    """Project one assessment to exactly the fixture + strength columns."""

    descriptors = assessment.descriptors
    return {
        "hit": assessment.hit,
        "smiles": assessment.smiles,
        "MW": _fixed(descriptors.mw, 1),
        "HA": descriptors.ha,
        "cLogP": _fixed(descriptors.clogp, 2),
        "TPSA": _fixed(descriptors.tpsa, 1),
        "RotB": descriptors.rotb,
        "stereo": descriptors.stereo,
        "motifs": assessment.motif_text,
        "nn_tanimoto_PDB": _fixture_tanimoto(
            assessment.tier.nn_tanimoto["pdb"]
        ),
        "nn_tanimoto_ChEMBL": _fixed(assessment.tier.nn_tanimoto["chembl"], 2),
        "is_substructure_of_PDB_BRD": assessment.tier.containment["pdb"],
        "is_substructure_of_ChEMBL_BRD": assessment.tier.containment["chembl"],
        "chembl_id": assessment.chembl_id,
        "chembl_activity_records": assessment.chembl_activity_records,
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


def render_csv(report: TriageReport) -> str:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=REPORT_COLUMNS, lineterminator="\n")
    writer.writeheader()
    for assessment in report.assessments:
        row = assessment_csv_row(assessment)
        if set(row) != set(REPORT_COLUMNS):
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
    return _citation_lines(report.claim_refs[claim])


def render_dossier(report: TriageReport) -> str:
    """Render every evidence-facing statement with stable row content keys."""

    lines = [
        "# Disclosed CaBdf1-BD2 fragment-hit triage dossier",
        "",
        "## Acceptance triage",
        "",
        "Eight disclosed hits are assigned in evaluator order A→B→C→D. Rows are "
        "ranked by tier and then maximum reported nearest-neighbour evidence; nearest "
        "neighbour scores are rounded only for display. Each evidence-facing claim "
        "below carries stable ledger content keys under its hit section.",
        "",
        "| Hit | Tier | Motifs | NN PDB | NN ChEMBL | Substructure PDB | Substructure ChEMBL | KD (µM) | LE (kcal/mol/HA) |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for assessment in report.assessments:
        row = assessment_csv_row(assessment)
        lines.append(
            f"| {assessment.hit} | {assessment.tier.tier} | {assessment.motif_text} | "
            f"{row['nn_tanimoto_PDB']} | {row['nn_tanimoto_ChEMBL']} | "
            f"{row['is_substructure_of_PDB_BRD']} | "
            f"{row['is_substructure_of_ChEMBL_BRD']} | "
            f"{row['measured_kd_uM'] or 'not measured'} | "
            f"{row['ligand_efficiency'] or 'not derived'} |"
        )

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
        lines.extend(
            [
                f"### {assessment.hit} — tier {assessment.tier.tier}",
                "",
                f"- **Growth vector:** {proposal.growth_vector}",
                f"- **Nearest literature analogue:** {proposal.nearest_analogue}",
                f"- **Discriminating experiment:** {proposal.discriminating_experiment}",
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
                f"- **Binder metrics:** PDB containment="
                f"{assessment.tier.containment['pdb']}, "
                f"NN={assessment.tier.nn_tanimoto['pdb']:.6f}; ChEMBL active-universe "
                f"containment={assessment.tier.containment['chembl']}, "
                f"NN={assessment.tier.nn_tanimoto['chembl']:.6f}. MMP totals are "
                f"context only ({assessment.tier.mmp_context['pdb']} PDB, "
                f"{assessment.tier.mmp_context['chembl']} ChEMBL) and never tier inputs.",
                f"- **Disclosed-hit ChEMBL census:** {assessment.chembl_id}, "
                f"{assessment.chembl_activity_records} activity records.",
            ]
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
        if assessment.strength.kd_evidence_ref is not None:
            lines.extend(
                [
                    "- **Strength citations:**",
                    *_claim_citations(report, f"{assessment.hit}:strength"),
                ]
            )
        lines.append("")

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

    match_rows = list(load_match_rows().values())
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
            "- Motifs are most-specific-suppressed display labels from library v2; "
            "every label resolves to retained `contacts_kac_asn=true` store justifications.",
            f"- Match census fingerprint: `{match_rows[0]['census_fingerprint']}`; "
            f"library version `{match_rows[0]['library_version']}`; census retrieval "
            f"date `{match_rows[0]['census_date']}`. ChEMBL compound census is pinned "
            "in `data/triage/disclosed_hit_chembl_lookup.json` (2026-11-06, CC-BY-SA-3.0).",
            "- The triage assessor performs no network access and appends no public "
            "evidence. A fresh offline replay supplies ledger rows for the post-render "
            "citation gate. Stable content keys, not environment-local UUIDs, are rendered.",
            "",
        ]
    )
    return "\n".join(lines)


def render_validated_report(report: TriageReport, ledger: Ledger) -> tuple[str, str]:
    """Render first, then re-resolve EVERY claim against the fresh ledger."""

    csv_text = render_csv(report)
    dossier = render_dossier(report)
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
) -> tuple[Path, Path]:
    csv_text, dossier = render_validated_report(report, ledger)
    paths = (Path(csv_path), Path(dossier_path))
    for path, text in zip(paths, (csv_text, dossier)):
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(path.suffix + ".tmp")
        temporary.write_text(text, encoding="utf-8", newline="")
        temporary.replace(path)
    return paths


__all__ = [
    "FIXTURE_COLUMNS",
    "REPORT_COLUMNS",
    "STRENGTH_COLUMNS",
    "assessment_csv_row",
    "format_ref",
    "render_csv",
    "render_dossier",
    "render_validated_report",
    "write_report",
]
