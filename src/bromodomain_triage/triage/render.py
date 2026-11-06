"""Byte-stable ranked CSV and templated Markdown triage dossier."""

from __future__ import annotations

import csv
import io
from collections.abc import Mapping, Sequence
from pathlib import Path

from bromodomain_triage.chemotypes.library import load_library
from bromodomain_triage.ledger import Ledger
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
REPORT_COLUMNS = FIXTURE_COLUMNS + STRENGTH_COLUMNS
_BINDER_SET_LABELS = {"pdb": "PDB", "chembl": "ChEMBL"}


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
    return _citation_lines(report.claim_refs[claim])


def render_dossier(report: TriageReport) -> str:
    """Render every evidence-facing statement with stable row content keys."""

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
            ]
        )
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

    match_rows = list(load_match_rows().values())
    library = load_library()
    if str(match_rows[0]["library_version"]) != str(library.version):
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
            f"- Match census fingerprint: `{match_rows[0]['census_fingerprint']}`; "
            f"library version `{library.version}`; census retrieval "
            f"date `{match_rows[0]['census_date']}`.",
        ]
    )
    if "chembl" in scope:
        chembl_lookup = load_chembl_lookup()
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
    "report_columns",
    "render_dossier",
    "render_validated_report",
    "write_report",
]
