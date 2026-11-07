"""Replay-free rendering regressions for binder-set labels and scope."""

from __future__ import annotations

import csv
import io
from types import SimpleNamespace

import pytest

from bromodomain_triage.triage.assessments import TriageReport
from bromodomain_triage.triage.render import render_csv, render_dossier, report_columns


_REF = {
    "evidence_type": "direct_measurement",
    "provenance_kind": "internal_plate_well",
    "provenance_ref": "test/plate/well",
    "compound_id": "synthetic",
    "target_domain_id": "Q5A4W8:383-494",
    "assay_observable": "weighted CSP",
}


def _synthetic_report(scope: tuple[str, ...]) -> TriageReport:
    assessment = SimpleNamespace(
        hit="synthetic",
        smiles="CC",
        descriptors=SimpleNamespace(
            mw=30.1, ha=2, clogp=0.5, tpsa=0.0, rotb=0, stereo=0
        ),
        motifs=(),
        motif_text="none",
        structure=SimpleNamespace(
            bromodomain_entries=(),
            non_bromodomain_entries=(),
            label_basis="synthetic cache",
            retrieval_date="2099-01-01",
        ),
        promiscuity_flag="",
        tier=SimpleNamespace(
            tier="D",
            label="D: no public bromodomain evidence found",
            rationale="synthetic tier rationale",
            nn_tanimoto={"pdb": 0.1, "chembl": 0.2},
            containment={"pdb": 1, "chembl": 2},
            mmp_context={"pdb": 3, "chembl": 4},
        ),
        strength=SimpleNamespace(
            measured_kd_mm=None,
            measured_kd_um=None,
            ligand_efficiency=None,
            kd_evidence_ref=None,
        ),
        next_experiment=None,
        chembl_id="none",
        chembl_activity_records=0,
        chembl_drift={
            "nn_reproduced_at_fixture_precision": True,
            "containment_reproduced": True,
            "fixture_nn_tanimoto_ChEMBL": 0.2,
            "whole_record_nn_tanimoto_ChEMBL": 0.2,
            "fixture_is_substructure_of_ChEMBL_BRD": 2,
            "whole_record_is_substructure_of_ChEMBL_BRD": 2,
        },
        best_measured_note="",
    )
    claims = {
        "best-measured/best-supported tension": (_REF,),
        "synthetic:tier": (_REF,),
        "synthetic:match metrics": (_REF,),
    }
    return TriageReport(
        assessments=(assessment,),
        tension_statement="synthetic tension statement",
        best_measured_hit=None,
        best_supported_hit="synthetic",
        claim_refs=claims,
        allowed_sets=scope,
    )


@pytest.mark.parametrize(
    "scope, expected_header, expected_row",
    [
        (
            ("pdb", "chembl"),
            "| Hit | Tier | Motifs | NN PDB | NN ChEMBL | Substructure PDB | "
            "Substructure ChEMBL | KD (µM) | LE (kcal/mol/HA) |",
            "| synthetic | D | none | 0.10 | 0.20 | 1 | 2 | not measured | not derived |",
        ),
        (
            ("pdb",),
            "| Hit | Tier | Motifs | NN PDB | Substructure PDB | KD (µM) | "
            "LE (kcal/mol/HA) |",
            "| synthetic | D | none | 0.10 | 1 | not measured | not derived |",
        ),
    ],
)
def test_dossier_table_uses_exact_column_labels_without_replay(
    scope, expected_header, expected_row
):
    report = _synthetic_report(scope)
    dossier = render_dossier(report)
    assert expected_header in dossier
    assert expected_row in dossier
    assert "NN CHEMBL" not in dossier
    assert "Substructure CHEMBBL" not in dossier

    reader = csv.DictReader(io.StringIO(render_csv(report)))
    assert tuple(reader.fieldnames or ()) == report_columns(scope)
    assert len(list(reader)) == 1
    if "chembl" in scope:
        assert "Binder-set scope: `pdb + chembl`." in dossier
        assert "excluded binder metrics, census context, and citations are omitted" not in dossier
    else:
        assert (
            "Binder-set scope: `pdb`; excluded binder metrics, census context, "
            "and citations are omitted."
        ) in dossier
        assert "ChEMBL" not in dossier
