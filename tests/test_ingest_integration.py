"""Task 5.1 — end-to-end: CSV export -> ingest -> ledger queries -> registry
provenance -> egress refusal, all offline against the committed target seed."""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.ingest import (
    EgressRefused,
    assert_egress_allowed,
    ingest_screen,
    load_screen_csv,
)
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.targets import load_seed

CABDF1_BD2 = "Q5A4W8:383-494"
CUTOFF = 0.10
LIBRARY = "DSI-poised Enamine (Enamine)"

# A synthetic campaign: one flagged mixture of four (M7, pre-deconvolution),
# one quiet mixture of two (M9, pre), one deconvoluted negative single, the
# deconvoluted hit 11D6 (HSQC read), and its SPR KD follow-up row.
CSV_TEXT = (
    "hit,smiles,library,mixture_id,csp_ppm,kd_mm,kd_uncertainty_mm,"
    "experiment_type,deconvolution_status\n"
    "Plate 4 B5,COCC(=O)NC1=CC=CC(NC(C)=O)=C1,{lib},M7,0.142,,,15N-HSQC,pre\n"
    "Plate 4 E6,CC(C)NC(=O)C1=CC(C)=NN1C,{lib},M7,0.142,,,15N-HSQC,pre\n"
    "Plate 4 F6,CCN(CC)C(=O)C1=CC=NC(C)=N1,{lib},M7,0.142,,,15N-HSQC,pre\n"
    "Plate 5 F8,CNC(=O)C1=CC=C(C=C1)S(N)(=O)=O,{lib},M7,0.142,,,15N-HSQC,pre\n"
    "Plate 1 E7,CN(C)S(=O)(=O)C1=CN=C(N)C=C1,{lib},M9,0.031,,,15N-HSQC,pre\n"
    "Plate 5 E9,CNC(=O)C1=CN=C(C)S1,{lib},M9,0.031,,,15N-HSQC,pre\n"
    "Plate 2 B8,CC1=NC(CN2C[C@@H](F)C[C@H]2CN)=CS1,{lib},,0.021,,,15N-HSQC,post\n"
    "Plate 11 D6,CC1(C)CCN1C(=O)NC1=NN=CS1,{lib},,0.161,,,15N-HSQC,post\n"
    "Plate 11 D6,CC1(C)CCN1C(=O)NC1=NN=CS1,{lib},,,1.138,0.124,SPR,post\n"
).format(lib=LIBRARY)


@pytest.fixture(scope="module")
def seed():
    return load_seed()


@pytest.fixture
def campaign(tmp_path, seed):
    csv_path = tmp_path / "campaign.csv"
    csv_path.write_text(CSV_TEXT, encoding="utf-8")
    batch = load_screen_csv(
        csv_path,
        batch_id="DSI-2026-01",
        target=CABDF1_BD2,
        cutoff_ppm=CUTOFF,
        screened_at="2026-01-20",
        description="CaBdf1-BD2 DSI-poised screen, mixture read + deconvolution",
    )
    ledger_path = tmp_path / "ledger.sqlite"
    registry_path = tmp_path / "compounds.sqlite"
    init_ledger(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        report = ingest_screen(batch, ledger, registry, seed)
        yield ledger, registry, batch, report


def test_csv_loader_maps_the_campaign(campaign):
    _, _, batch, _ = campaign
    assert len(batch.observations) == 9
    assert {(o.plate, o.well) for o in batch.observations} == {
        ("Plate 4", "B5"), ("Plate 4", "E6"), ("Plate 4", "F6"),
        ("Plate 5", "F8"), ("Plate 1", "E7"), ("Plate 5", "E9"),
        ("Plate 2", "B8"), ("Plate 11", "D6"),
    }


def test_ingest_row_bag(campaign):
    ledger, _, batch, report = campaign
    # 4 inconclusive mixture members + 2 quiet-mixture inactives + 1 single
    # inactive + 11D6 CSP active + KD + LE = 10 rows in one transaction.
    assert report.n_observations == 9
    assert report.n_rows == 10
    assert report.outcome_counts == {"active": 3, "inactive": 3, "inconclusive": 4}

    rows = ledger.query({"run_id": report.run_id})
    assert len(rows) == 10
    # Only one evidence type anywhere in the ingest: direct measurements.
    counts = ledger.outcome_counts({"target_domain_id": CABDF1_BD2})
    assert set(counts) == {"direct_measurement"}
    assert "library_implied_inactive" not in counts

    # Mixture scenario per spec: M7's four rows are inconclusive, share the
    # mixture id, none active, and the mixture context is on the method.
    m7 = [r for r in rows if "mixture_id=M7" in r["infra_note"]]
    assert len(m7) == 4
    assert all(r["outcome"] == "inconclusive" for r in m7)
    assert all(r["assay_method"] == "15N-HSQC (mixture of 4)" for r in m7)
    assert all(r["evidence_type"] == "direct_measurement" for r in m7)
    assert all(r["units"] == "ppm" for r in m7)
    # Cutoff and observable recorded on every NMR screen row.
    nmr = [r for r in rows if r["assay_observable"] == "weighted CSP"]
    assert len(nmr) == 8
    assert all(r["threshold_value"] == CUTOFF for r in nmr)
    assert all(r["threshold_comparator"] == ">=" for r in nmr)
    # Review finding F6: the screen date is persisted on EVERY row kind
    # (the ledger's created_at only records when ingest ran).
    assert all("screened_at=2026-01-20" in r["infra_note"] for r in rows)


def test_threshold_requery_recovers_the_active(campaign):
    """An analyst re-applies the cutoff to the stored continuous observable
    (ledger 'value_gte'/'value_lt' filters) without re-ingesting."""
    ledger, _, _, _ = campaign
    above = ledger.query(
        {
            "target_domain_id": CABDF1_BD2,
            "assay_observable": "weighted CSP",
            "value_gte": CUTOFF,
        }
    )
    # M7's four members (0.142) plus 11D6 (0.161) are at/above cutoff.
    assert len(above) == 5
    assert {r["provenance_ref"] for r in above} == {
        "DSI-2026-01/Plate 4/B5",
        "DSI-2026-01/Plate 4/E6",
        "DSI-2026-01/Plate 4/F6",
        "DSI-2026-01/Plate 5/F8",
        "DSI-2026-01/Plate 11/D6",
    }
    below = ledger.query(
        {
            "target_domain_id": CABDF1_BD2,
            "assay_observable": "weighted CSP",
            "value_lt": CUTOFF,
        }
    )
    assert len(below) == 3
    assert {r["outcome"] for r in below} == {"inactive"}


def test_observable_scoped_requery_excludes_kd_and_le_rows(campaign):
    """Regression (review finding F2, design decision 4): KD (mM) and LE
    (kcal/mol/HA) rows carry the batch's ppm cutoff as their threshold
    pair because ledger validation requires the pair on definitive
    direct-measurement rows. The pair is dimensionally NOT a KD/LE
    threshold, so the rows mark it machine-readably with
    threshold_semantics=primary_screen_cutoff_ppm / screen_cutoff_ppm
    tokens, and re-thresholding MUST stay observable-scoped."""
    ledger, _, _, report = campaign
    scoped = ledger.query(
        {"assay_observable": "weighted CSP", "value_gte": CUTOFF}
    )
    # Exactly M7's four members (0.142) + 11D6 (0.161) — and no KD/LE row.
    assert len(scoped) == 5
    assert {r["assay_observable"] for r in scoped} == {"weighted CSP"}
    assert {r["units"] for r in scoped} == {"ppm"}

    (kd_row,) = ledger.query({"run_id": report.run_id, "assay_observable": "KD"})
    (le_row,) = ledger.query(
        {"run_id": report.run_id, "assay_observable": "ligand_efficiency"}
    )
    for followup in (kd_row, le_row):
        # The archived threshold requirement is still satisfied...
        assert followup["threshold_value"] == CUTOFF
        assert followup["threshold_comparator"] == ">="
        # ...and the semantics of the ppm pair are machine-readable.
        assert (
            "threshold_semantics=primary_screen_cutoff_ppm"
            in followup["infra_note"]
        )
        assert f"screen_cutoff_ppm={CUTOFF:g}" in followup["infra_note"]
    # The hazard the tokens document: an UNSCOPED value filter is
    # dimensional nonsense — at a stricter 0.30 the KD row (1.138 mM)
    # would still come back as "above cutoff".
    unscoped = ledger.query({"value_gte": 0.30})
    assert kd_row["id"] in {r["id"] for r in unscoped}
    assert kd_row["id"] not in {r["id"] for r in scoped}
    assert le_row["id"] not in {r["id"] for r in scoped}


def test_followup_kd_and_le_rows(campaign):
    ledger, _, _, report = campaign
    (kd_row,) = ledger.query({"run_id": report.run_id, "assay_observable": "KD"})
    assert kd_row["value"] == 1.138 and kd_row["units"] == "mM"
    assert kd_row["assay_method"] == "SPR"
    (le_row,) = ledger.query(
        {"run_id": report.run_id, "assay_observable": "ligand_efficiency"}
    )
    assert le_row["value"] == pytest.approx(0.287, abs=1e-3)
    assert le_row["units"] == "kcal/mol/HA"
    assert le_row["compound_id"] == kd_row["compound_id"]


def test_registry_provenance_carries_plate_and_well(campaign):
    ledger, registry, _, report = campaign
    (kd_row,) = ledger.query({"run_id": report.run_id, "assay_observable": "KD"})
    aliases = registry.get_aliases(kd_row["compound_id"])
    inhouse = [a for a in aliases if a["source_kind"] == "in_house"]
    assert inhouse, "the hit must carry in-house provenance"
    assert any(a["plate"] == "Plate 11" and a["well"] == "D6" for a in inhouse)
    assert all(a["library_or_catalogue"] == LIBRARY for a in inhouse)


def test_egress_refusal_for_the_confidential_hit(campaign):
    ledger, registry, _, report = campaign
    (kd_row,) = ledger.query({"run_id": report.run_id, "assay_observable": "KD"})
    hit_id = kd_row["compound_id"]
    with pytest.raises(EgressRefused) as exc_info:
        assert_egress_allowed(hit_id, registry)
    assert exc_info.value.compound_id == hit_id
    # A structure argument (even the salt form) resolves to the same parent.
    with pytest.raises(EgressRefused):
        assert_egress_allowed("CC1(C)CCN1C(=O)NC1=NN=CS1.[Na]", registry)
    # Explicit approval passes, for an approved destination only.
    assert (
        assert_egress_allowed(hit_id, registry, allow_external_egress=True) == hit_id
    )
