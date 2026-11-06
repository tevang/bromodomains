"""Sanctioned screen-extract ingest and its sole-source strength contract."""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemotypes.matches import resolve_evidence_refs
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.triage.strength import (
    SCREEN_EXTRACT_PATH,
    TARGET_DOMAIN_ID,
    ingest_disclosed_hit_extract,
    load_disclosed_hit_batch,
    load_disclosed_hit_strengths,
)


@pytest.fixture
def replayed_extract(tmp_path):
    ledger_path = tmp_path / "ledger.sqlite"
    registry_path = tmp_path / "compounds.sqlite"
    init_ledger(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        report = ingest_disclosed_hit_extract(ledger, registry)
        yield ledger, report


def test_committed_extract_uses_canonical_ingest_and_derives_le(replayed_extract):
    ledger, report = replayed_extract
    assert len(load_disclosed_hit_batch().observations) == 9
    assert report.n_observations == 9
    assert report.n_rows == 10
    assert report.target_domain_id == TARGET_DOMAIN_ID

    strengths = load_disclosed_hit_strengths()
    assert list(strengths) == [
        "Plate 4 B5",
        "Plate 4 E6",
        "Plate 5 F8",
        "Plate 1 E7",
        "Plate 11 D6",
        "Plate 5 E9",
        "Plate 2 B8",
        "Plate 4 F6",
    ]
    assert [value.measured_kd_mm for value in strengths.values()].count(None) == 7
    d6 = strengths["Plate 11 D6"]
    assert d6.measured_kd_mm == 1.138
    assert d6.kd_uncertainty_mm == 0.124
    assert d6.measured_kd_um == pytest.approx(1138.0)
    assert d6.ligand_efficiency == pytest.approx(0.287, abs=1e-3)

    (kd_row,) = ledger.query({"run_id": report.run_id, "assay_observable": "KD"})
    (le_row,) = ledger.query(
        {"run_id": report.run_id, "assay_observable": "ligand_efficiency"}
    )
    assert kd_row["compound_id"] == d6.compound_id
    assert kd_row["value"] == d6.measured_kd_mm
    assert le_row["value"] == pytest.approx(d6.ligand_efficiency)


def test_strength_citations_resolve_exactly_once_after_fresh_ingest(replayed_extract):
    ledger, _ = replayed_extract
    refs = []
    for strength in load_disclosed_hit_strengths().values():
        refs.append(strength.screen_evidence_ref)
        if strength.kd_evidence_ref is not None:
            refs.append(strength.kd_evidence_ref)
    resolved = resolve_evidence_refs(ledger, refs)
    assert len(resolved) == 9
    assert all(len(row_ids) == 1 for _, row_ids in resolved)


def test_no_ledger_kd_fallback_when_the_sanctioned_file_is_absent(
    replayed_extract, tmp_path
):
    """The populated ledger above cannot substitute for the sole KD input."""

    with pytest.raises(FileNotFoundError):
        load_disclosed_hit_strengths(tmp_path / "absent.csv")


def test_changed_d6_anchor_fails_instead_of_silently_accepting_another_source(tmp_path):
    changed = tmp_path / "changed.csv"
    changed.write_text(
        SCREEN_EXTRACT_PATH.read_text(encoding="utf-8").replace(
            ",,,1.138,0.124,SPR,post", ",,,2.000,0.124,SPR,post"
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="D6 KD 1.138"):
        load_disclosed_hit_strengths(changed)


def test_duplicate_kd_measurement_fails_closed(tmp_path):
    changed = tmp_path / "duplicate.csv"
    text = SCREEN_EXTRACT_PATH.read_text(encoding="utf-8")
    kd_row = next(line for line in text.splitlines() if ",1.138,0.124," in line)
    changed.write_text(text + kd_row + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate kd_mm measurement"):
        load_disclosed_hit_strengths(changed)
