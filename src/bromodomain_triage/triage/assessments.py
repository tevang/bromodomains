"""Assemble hit-level assessments exclusively from committed offline evidence."""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors as RDKitDescriptors, rdMolDescriptors

from bromodomain_triage.chemistry.alerts import (
    DetailedAlertScreen,
    match_alert_details,
)
from bromodomain_triage.chemistry.standardise import standardise_structure, stereo_counts
from bromodomain_triage.chemotypes.library import Library, load_library
from bromodomain_triage.chemotypes.matches import load_fixture_hits
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.promiscuity.availability import read_availability_store
from bromodomain_triage.promiscuity.observations import read_observations
from bromodomain_triage.promiscuity.recurrence import (
    RecurrenceAssessment,
    assess_recurrence,
)
from bromodomain_triage.targets import TargetSeed, load_seed
from bromodomain_triage.triage.chembl_census import load_chembl_lookup
from bromodomain_triage.triage.evidence import (
    ExactStructureEvidence,
    direct_pose_refs,
    load_exact_structure_evidence,
    load_match_rows,
    motif_ledger_refs,
    nearest_ledger_refs,
)
from bromodomain_triage.triage.experiments import NextExperiment, derive_next_experiment
from bromodomain_triage.triage.motifs import DisplayMotif, display_motifs, motif_cell
from bromodomain_triage.triage.strength import HitStrength, load_disclosed_hit_strengths
from bromodomain_triage.triage.tiers import (
    TIER_ORDER,
    TierDecision,
    evaluate_tier,
    unique_refs,
)

REPO_ROOT = Path(__file__).resolve().parents[3]
DRIFT_PATH = REPO_ROOT / "data" / "triage" / "chembl_binder_universe_measurement.json"


@dataclass(frozen=True)
class Descriptors:
    mw: float
    ha: int
    clogp: float
    tpsa: float
    rotb: int
    stereo: int


@dataclass(frozen=True)
class HitAssessment:
    hit: str
    smiles: str
    compound_id: str
    descriptors: Descriptors
    motifs: tuple[DisplayMotif, ...]
    structure: ExactStructureEvidence
    tier: TierDecision
    strength: HitStrength
    next_experiment: NextExperiment | None
    motif_evidence_refs: tuple[dict, ...]
    match_evidence_refs: tuple[dict, ...]
    chembl_id: str
    chembl_activity_records: int
    chembl_drift: Mapping[str, object]
    recurrence: RecurrenceAssessment
    alert_screen: DetailedAlertScreen
    best_measured_note: str = ""

    @property
    def motif_text(self) -> str:
        return motif_cell(self.motifs)

    @property
    def promiscuity_flag(self) -> str:
        return self.structure.promiscuity_flag


@dataclass(frozen=True)
class TriageReport:
    assessments: tuple[HitAssessment, ...]
    tension_statement: str
    best_measured_hit: str | None
    best_supported_hit: str
    claim_refs: Mapping[str, tuple[dict, ...]]
    allowed_sets: tuple[str, ...] = ("pdb", "chembl")


def calculate_descriptors(smiles: str) -> Descriptors:
    """RDKit descriptors rounded only at rendering, matching fixture definitions."""

    raw = Chem.MolFromSmiles(smiles)
    if raw is None:
        raise ValueError("disclosed hit SMILES is not RDKit-parseable")
    parent = standardise_structure(smiles).parent_mol
    return Descriptors(
        mw=RDKitDescriptors.MolWt(parent),
        ha=parent.GetNumHeavyAtoms(),
        clogp=Crippen.MolLogP(parent),
        tpsa=rdMolDescriptors.CalcTPSA(parent),
        rotb=RDKitDescriptors.NumRotatableBonds(parent),
        stereo=stereo_counts(raw).assigned,
    )


def load_chembl_drift(path: str | Path = DRIFT_PATH) -> dict[str, dict]:
    document = json.loads(Path(path).read_text(encoding="utf-8"))
    cells = {str(cell["hit"]): dict(cell) for cell in document["cells"]}
    if len(cells) != 8:
        raise ValueError("ChEMBL drift census does not contain exactly eight cells")
    return cells


def _containment_refs(match_row: Mapping[str, object], binder_set: str) -> list[dict]:
    return [
        dict(ref)
        for hit in match_row["sets"][binder_set]["containment"]["hits"]
        for association in hit.get("associations", ())
        for ref in association.get("evidence_refs", ())
    ]


def build_assessments(
    ledger: Ledger,
    *,
    allowed_sets: Sequence[str] = ("pdb", "chembl"),
    library: Library | None = None,
    seed: TargetSeed | None = None,
    strengths: Mapping[str, HitStrength] | None = None,
    match_rows: Mapping[str, dict] | None = None,
    structures: Mapping[str, ExactStructureEvidence] | None = None,
    chembl_lookup: Mapping[str, object] | None = None,
    chembl_drift: Mapping[str, dict] | None = None,
    observations: Sequence[Mapping[str, object]] | None = None,
    availability_records: Mapping[str, Mapping[str, object]] | None = None,
    fixture_csv: str | Path | None = None,
    structure_store_path: str | Path | None = None,
) -> tuple[HitAssessment, ...]:
    """Build all eight hit assessments without network access or ledger writes."""

    library = library or load_library()
    seed = seed or load_seed()
    strengths = strengths or load_disclosed_hit_strengths(fixture_csv=fixture_csv)
    match_rows = match_rows or load_match_rows()
    structures = structures or load_exact_structure_evidence(fixture_csv=fixture_csv)
    chembl_lookup = chembl_lookup or load_chembl_lookup()
    chembl_drift = chembl_drift or load_chembl_drift()
    observations = list(observations) if observations is not None else read_observations()
    availability_records = (
        availability_records
        if availability_records is not None
        else read_availability_store()
    )

    assessments: list[HitAssessment] = []
    for query in (load_fixture_hits() if fixture_csv is None else load_fixture_hits(fixture_csv)):
        standardised = standardise_structure(query.smiles)
        compound_id = standardised.inchikey
        match_row = match_rows[compound_id]
        if match_row.get("universe_id") != "fragment_hit_evidence_dossier_v1":
            raise ValueError(f"{query.hit}: unexpected chemotype match universe")
        if match_row.get("library_version") != library.version:
            raise ValueError(f"{query.hit}: match/library version mismatch")
        strength = strengths[query.hit]
        if strength.compound_id != compound_id:
            raise ValueError(f"{query.hit}: screen/match compound identity mismatch")
        parent = standardised.parent_mol
        recurrence = assess_recurrence(compound_id, observations)
        alert_screen = match_alert_details(parent, parent_compound_id=compound_id)
        motifs = tuple(display_motifs(match_row["motifs"], parent, library))
        motif_ref_map = motif_ledger_refs(
            motifs, library, ledger, structure_store_path=structure_store_path,
        )
        motif_refs = unique_refs(
            [strength.screen_evidence_ref]
            + [ref for display in motifs for ref in motif_ref_map[display.motif_id]]
        )
        direct = direct_pose_refs(ledger, compound_id, seed)
        nearest_refs = nearest_ledger_refs(
            match_row, ledger, allowed_sets, include_all_neighbours=True, seed=seed
        )
        decision = evaluate_tier(
            match_row,
            motifs=motifs,
            direct_pose_refs=direct,
            motif_evidence_refs=motif_ref_map,
            nearest_evidence_refs=nearest_refs,
            screen_evidence_ref=strength.screen_evidence_ref,
            allowed_sets=allowed_sets,
        )
        structure = structures[compound_id]
        next_experiment = derive_next_experiment(
            decision,
            match_row,
            structure,
            nearest_refs,
            strength.screen_evidence_ref,
            availability_records,
        )
        all_nearest_refs = nearest_ledger_refs(match_row, ledger, allowed_sets, seed=seed)
        match_refs = unique_refs(
            [strength.screen_evidence_ref, *direct]
            + [
                ref
                for name in allowed_sets
                for refs in all_nearest_refs.get(name, {}).values()
                for ref in refs
            ]
            + [
                ref
                for name in allowed_sets
                for ref in _containment_refs(match_row, name)
            ]
        )
        census = chembl_lookup["lookups"][query.hit]
        if census["compound_id"] != compound_id:
            raise ValueError(f"{query.hit}: census/match compound identity mismatch")
        assessments.append(
            HitAssessment(
                hit=query.hit,
                smiles=query.smiles,
                compound_id=compound_id,
                descriptors=calculate_descriptors(query.smiles),
                motifs=motifs,
                structure=structure,
                tier=decision,
                strength=strength,
                next_experiment=next_experiment,
                motif_evidence_refs=motif_refs,
                match_evidence_refs=match_refs,
                chembl_id=census["chembl_id"] or "none",
                chembl_activity_records=int(census["chembl_activity_records"]),
                chembl_drift=chembl_drift[query.hit],
                recurrence=recurrence,
                alert_screen=alert_screen,
            )
        )
    return tuple(assessments)


def assemble_report(
    assessments: Sequence[HitAssessment], *, allowed_sets: Sequence[str] = ("pdb", "chembl")
) -> TriageReport:
    """Add measured/best-supported separation and the complete claim-ref map."""

    if len(assessments) != 8:
        raise ValueError("the disclosed triage report requires exactly eight hits")
    scope = tuple(allowed_sets)
    if not scope or any(name not in {"pdb", "chembl"} for name in scope):
        raise ValueError("allowed_sets must be a non-empty subset of ('pdb', 'chembl')")
    if any(set(assessment.tier.nn_tanimoto) != set(scope) for assessment in assessments):
        raise ValueError("assessment tier metrics do not match the requested report scope")
    ranked = sorted(
        assessments,
        key=lambda assessment: (
            TIER_ORDER[assessment.tier.tier],
            -assessment.tier.nn_score,
            assessment.hit,
        ),
    )
    measured = [a for a in assessments if a.strength.measured_kd_mm is not None]
    best_measured = min(measured, key=lambda a: (a.strength.measured_kd_mm, a.hit)) if measured else None
    best_supported = ranked[0]
    best_measured_hit = best_measured.hit if best_measured else None
    if best_measured is not None and best_measured.hit != best_supported.hit:
        tension = (
            f"Best-measured hit ({best_measured.hit}) and best-supported hit "
            f"({best_supported.hit}) are different molecules; measured affinity never "
            "changes the evidence tier."
        )
    elif best_measured is not None:
        tension = (
            f"Best-measured and best-supported hit are the same molecule "
            f"({best_measured.hit}); measured affinity remains separate from evidence tier."
        )
    else:
        tension = "No measured KD is available; evidence tiers are unaffected."

    with_notes: list[HitAssessment] = []
    for assessment in ranked:
        note = ""
        if best_measured is not None and best_measured.hit != best_supported.hit:
            if assessment.hit == best_measured.hit:
                note = f"best-measured hit; best-supported is {best_supported.hit}"
            elif assessment.hit == best_supported.hit:
                note = f"best-supported hit; best-measured is {best_measured.hit}"
        with_notes.append(replace(assessment, best_measured_note=note))

    claims: dict[str, tuple[dict, ...]] = {}
    for assessment in assessments:
        claims[f"{assessment.hit}:tier"] = assessment.tier.evidence_refs
        claims[f"{assessment.hit}:screen"] = (assessment.strength.screen_evidence_ref,)
        claims[f"{assessment.hit}:match metrics"] = assessment.match_evidence_refs
        if assessment.motifs:
            claims[f"{assessment.hit}:motifs"] = assessment.motif_evidence_refs
        if (
            assessment.structure.bromodomain_entries
            or assessment.structure.non_bromodomain_entries
        ):
            claims[f"{assessment.hit}:PDB exact lookup"] = unique_refs(
                [assessment.strength.screen_evidence_ref, *assessment.tier.evidence_refs]
            )
        if assessment.recurrence.evidence_refs:
            claims[f"{assessment.hit}:recurrence"] = assessment.recurrence.evidence_refs
        if assessment.strength.kd_evidence_ref is not None:
            claims[f"{assessment.hit}:strength"] = unique_refs(
                [assessment.strength.screen_evidence_ref, assessment.strength.kd_evidence_ref]
            )
        if assessment.next_experiment is not None:
            claims[f"{assessment.hit}:next experiment"] = (
                assessment.next_experiment.evidence_refs
            )
    if best_measured is not None:
        claims["best-measured/best-supported tension"] = unique_refs(
            [
                *best_measured.tier.evidence_refs,
                *best_supported.tier.evidence_refs,
            ]
            + (
                [best_measured.strength.kd_evidence_ref]
                if best_measured.strength.kd_evidence_ref is not None
                else []
            )
        )
    report_assessments = tuple(with_notes)
    return TriageReport(
        report_assessments,
        tension,
        best_measured_hit,
        best_supported.hit,
        claims,
        scope,
    )


__all__ = [
    "DRIFT_PATH",
    "Descriptors",
    "HitAssessment",
    "TriageReport",
    "assemble_report",
    "build_assessments",
    "calculate_descriptors",
    "load_chembl_drift",
]
