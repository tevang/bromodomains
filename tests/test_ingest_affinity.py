"""Tasks 3.1-3.2 — KD rows and ligand efficiency (spec anchor 11D6)."""

from __future__ import annotations

import math

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.ingest import (
    LE_TEMPERATURE_K,
    R_KCAL_PER_MOL_K,
    ScreenBatch,
    ScreenObservation,
    delta_g_kcal_per_mol,
    ingest_screen,
    ligand_efficiency,
)
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.targets import load_seed

CABDF1_BD2 = "Q5A4W8:383-494"

# Fragment 11D6 from the fixture dossier: SMILES carries 14 heavy atoms.
D6_SMILES = "CC1(C)CCN1C(=O)NC1=NN=CS1"
D6_KD_MM = 1.138
D6_KD_UNC_MM = 0.124


@pytest.fixture(scope="module")
def seed():
    return load_seed()


@pytest.fixture
def stores(tmp_path):
    ledger_path = tmp_path / "ledger.sqlite"
    registry_path = tmp_path / "compounds.sqlite"
    init_ledger(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        yield ledger, registry


def _kd_observation(**overrides) -> ScreenObservation:
    fields = {
        "plate": "Plate 11",
        "well": "D6",
        "smiles": D6_SMILES,
        "library": "DSI-poised Enamine (Enamine)",
        "experiment_type": "SPR",
        "deconvolution_status": "post",
        "kd_mm": D6_KD_MM,
        "kd_uncertainty_mm": D6_KD_UNC_MM,
    }
    fields.update(overrides)
    return ScreenObservation(**fields)


def _batch(observations):
    return ScreenBatch(
        batch_id="followup-2026-02",
        target=CABDF1_BD2,
        cutoff_ppm=0.10,
        screened_at="2026-02-03",
        observations=observations,
    )


# -- task 3.1: the LE computation itself -----------------------------------------


def test_constants_are_the_spec_anchors():
    assert R_KCAL_PER_MOL_K == 1.9872e-3
    assert LE_TEMPERATURE_K == 298.15


def test_reference_anchor_11d6():
    """Spec scenario: KD 1.138 ± 0.124 mM, 14 HA ⇒ 0.287 ± 0.005 kcal/mol/HA."""
    le, sigma_le = ligand_efficiency(D6_KD_MM, 14, D6_KD_UNC_MM)
    assert le == pytest.approx(0.287, abs=1e-3)
    assert sigma_le == pytest.approx(0.005, abs=1e-3)
    # And exactly against the design math: dG = -4.017 kcal/mol.
    assert delta_g_kcal_per_mol(D6_KD_MM) == pytest.approx(-4.017, abs=1e-3)


def test_le_without_kd_uncertainty_returns_none_sigma():
    le, sigma_le = ligand_efficiency(D6_KD_MM, 14)
    assert le == pytest.approx(0.287, abs=1e-3)
    assert sigma_le is None


@pytest.mark.parametrize("bad_kd", [0.0, -1.0, math.inf, math.nan])
def test_le_rejects_nonpositive_kd(bad_kd):
    with pytest.raises(ValueError, match="kd_mm"):
        ligand_efficiency(bad_kd, 14)


def test_le_rejects_zero_heavy_atoms():
    with pytest.raises(ValueError, match="heavy_atom_count"):
        ligand_efficiency(1.0, 0)


# -- ingest writes the KD row + the LE row ---------------------------------------


def test_kd_hit_writes_kd_and_le_rows_with_required_tokens(stores, seed):
    ledger, registry = stores
    report = ingest_screen(_batch([_kd_observation()]), ledger, registry, seed)
    assert report.n_rows == 2  # no CSP on this observation: KD + LE only

    (kd_row,) = ledger.query({"run_id": report.run_id, "assay_observable": "KD"})
    assert kd_row["outcome"] == "active"
    assert kd_row["evidence_type"] == "direct_measurement"
    assert kd_row["value"] == D6_KD_MM and kd_row["units"] == "mM"
    assert "kd_uncertainty_mm=0.124" in kd_row["infra_note"]
    assert kd_row["assay_method"] == "SPR"
    assert kd_row["threshold_value"] == 0.10
    assert kd_row["threshold_comparator"] == ">="
    # Review finding F2 (design decision 4): the ppm cutoff on mM/LE rows
    # is dimensionally NOT a KD/LE threshold — its semantics are recorded
    # machine-readably so re-thresholding stays scoped to weighted-CSP rows.
    assert "threshold_semantics=primary_screen_cutoff_ppm" in kd_row["infra_note"]
    assert "screen_cutoff_ppm=0.1" in kd_row["infra_note"]

    (le_row,) = ledger.query(
        {"run_id": report.run_id, "assay_observable": "ligand_efficiency"}
    )
    assert le_row["outcome"] == "active"
    assert le_row["evidence_type"] == "direct_measurement"
    assert le_row["units"] == "kcal/mol/HA"
    assert le_row["value"] == pytest.approx(0.287, abs=1e-3)
    note = le_row["infra_note"]
    assert "le_temperature_k=298.15" in note
    assert "le_basis=|dG|/HA" in note
    assert "heavy_atom_count=14" in note
    assert "le_uncertainty=" in note
    # The derivation is recorded per design decision 4.
    assert "derived" in le_row["confidence_reason"]
    # Same machine-readable cutoff-semantics tokens as the KD row (F2).
    assert le_row["threshold_value"] == 0.10
    assert le_row["threshold_comparator"] == ">="
    assert "threshold_semantics=primary_screen_cutoff_ppm" in note
    assert "screen_cutoff_ppm=0.1" in note
    # The KD row and its LE row describe the same compound/domain.
    assert le_row["compound_id"] == kd_row["compound_id"]
    assert le_row["target_domain_id"] == CABDF1_BD2


def test_kd_absent_means_no_le_row(stores, seed):
    ledger, registry = stores
    report = ingest_screen(
        _batch([_kd_observation(kd_mm=None, kd_uncertainty_mm=None, csp_ppm=0.15,
                                experiment_type="15N-HSQC")]),
        ledger,
        registry,
        seed,
    )
    assert report.n_rows == 1
    assert ledger.query({"assay_observable": "ligand_efficiency"}) == []
    assert ledger.query({"assay_observable": "KD"}) == []


def test_kd_without_uncertainty_writes_rows_without_uncertainty_tokens(stores, seed):
    ledger, registry = stores
    report = ingest_screen(
        _batch([_kd_observation(kd_uncertainty_mm=None)]), ledger, registry, seed
    )
    (kd_row,) = ledger.query({"run_id": report.run_id, "assay_observable": "KD"})
    assert "kd_uncertainty_mm" not in (kd_row["infra_note"] or "")
    (le_row,) = ledger.query(
        {"run_id": report.run_id, "assay_observable": "ligand_efficiency"}
    )
    assert "le_uncertainty=" not in (le_row["infra_note"] or "")
    assert le_row["value"] == pytest.approx(0.287, abs=1e-3)


def test_csp_and_kd_on_one_observation_write_three_rows(stores, seed):
    ledger, registry = stores
    report = ingest_screen(
        _batch([_kd_observation(csp_ppm=0.161, experiment_type="ITC")]),
        ledger,
        registry,
        seed,
    )
    assert report.n_rows == 3
    assert report.outcome_counts == {"active": 3}
    (csp_row,) = ledger.query(
        {"run_id": report.run_id, "assay_observable": "weighted CSP"}
    )
    assert csp_row["value"] == 0.161 and csp_row["units"] == "ppm"
