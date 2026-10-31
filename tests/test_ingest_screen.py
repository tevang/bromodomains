"""Tasks 2.1-2.4 — ingest pipeline: outcomes, mixtures, idempotency."""

from __future__ import annotations

import dataclasses

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.ingest import (
    BatchAlreadyIngestedError,
    ScreenObservation,
    ScreenRowError,
    ScreenValidationError,
    ingest_screen,
    run_id_for_batch,
)
from bromodomain_triage.ingest.model import ScreenBatch
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.targets import TargetNotFoundError, TargetResolutionError, load_seed

# Seed identities (data/targets/targets_seed.json): CaBdf1 from C. albicans.
CABDF1_BD1 = "Q5A4W8:206-317"
CABDF1_BD2 = "Q5A4W8:383-494"

# Dossier/real fragment pool cycled across the synthetic library.
FRAGMENTS = [
    "COCC(=O)NC1=CC=CC(NC(C)=O)=C1",  # Plate 4 B5
    "CC(C)NC(=O)C1=CC(C)=NN1C",  # Plate 4 E6
    "CNC(=O)C1=CC=C(C=C1)S(N)(=O)=O",  # Plate 5 F8
    "CN(C)S(=O)(=O)C1=CN=C(N)C=C1",  # Plate 1 E7
    "CC1(C)CCN1C(=O)NC1=NN=CS1",  # Plate 11 D6
    "CNC(=O)C1=CN=C(C)S1",  # Plate 5 E9
    "CCN(CC)C(=O)C1=CC=NC(C)=N1",  # Plate 4 F6
    "CC1=NC(CN2C[C@@H](F)C[C@H]2CN)=CS1",  # Plate 2 B8
    "CCO",
    "c1ccncc1",
]

WELLS = [f"{row}{col}" for row in "ABCDEFGH" for col in range(1, 13)]  # 96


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


def _observation(plate_well: str, smiles: str, **overrides) -> ScreenObservation:
    """Build a deconvolution-aware observation; plate/well from e.g. 'Plate 1 A1'."""
    plate, well = plate_well.rsplit(" ", 1)
    fields = {
        "plate": plate,
        "well": well,
        "smiles": smiles,
        "library": "DSI-poised Enamine (Enamine)",
        "experiment_type": "15N-HSQC",
        "deconvolution_status": "post",
        "csp_ppm": 0.02,
    }
    fields.update(overrides)
    return ScreenObservation(**fields)


def _batch(observations, batch_id="DSI-2026-01", target=CABDF1_BD2, cutoff=0.10):
    return ScreenBatch(
        batch_id=batch_id,
        target=target,
        cutoff_ppm=cutoff,
        screened_at="2026-01-20",
        observations=observations,
        description="CaBdf1-BD2 DSI-poised fragment screen",
    )


# -- task 2.1: domain resolution -------------------------------------------------


def test_target_domain_id_resolves_to_curated_domain_and_sequence(stores, seed):
    ledger, registry = stores
    report = ingest_screen(_batch([_observation("Plate 1 A1", FRAGMENTS[0])]), ledger, registry, seed)
    (row,) = ledger.query({"run_id": report.run_id})
    # The sequence on the row is the curated one, length-matched to the boundaries.
    expected = next(r for r in seed.records if r.target_domain_id == CABDF1_BD2)
    assert row["target_sequence"] == expected.domain_sequence
    assert len(row["target_sequence"]) == 494 - 383 + 1


def test_bare_accession_of_two_domain_protein_fails_loudly(stores, seed):
    ledger, registry = stores
    with pytest.raises(TargetResolutionError) as exc_info:
        ingest_screen(_batch([_observation("Plate 1 A1", FRAGMENTS[0])], target="Q5A4W8"),
                      ledger, registry, seed)
    message = str(exc_info.value)
    assert CABDF1_BD1 in message and CABDF1_BD2 in message
    assert ledger.query({}) == []  # nothing was appended


def test_unknown_target_fails_the_batch_before_any_write(stores, seed):
    ledger, registry = stores
    with pytest.raises(TargetNotFoundError):
        ingest_screen(_batch([_observation("Plate 1 A1", FRAGMENTS[0])], target="Z99999:1-10"),
                      ledger, registry, seed)
    assert ledger.query({}) == []
    assert registry.count_compounds() == 0


def test_uncurated_domain_boundaries_fail(stores, seed):
    ledger, registry = stores
    with pytest.raises(TargetNotFoundError, match="not curated"):
        ingest_screen(_batch([_observation("Plate 1 A1", FRAGMENTS[0])], target="Q5A4W8:1-100"),
                      ledger, registry, seed)


# -- task 2.4: 900-compound spec scenario -----------------------------------------


def test_full_library_ingest_900_rows_zero_library_implied(stores, seed):
    ledger, registry = stores
    observations = []
    for i in range(900):
        plate = f"Plate {i // 96 + 1}"
        well = WELLS[i % 96]
        observations.append(
            _observation(
                f"{plate} {well}",
                FRAGMENTS[i % len(FRAGMENTS)],
                csp_ppm=0.12 if i < 8 else 0.02,  # exactly 8 reported hits
            )
        )
    report = ingest_screen(_batch(observations), ledger, registry, seed)

    assert report.n_observations == 900
    assert report.n_rows == 900
    assert report.outcome_counts == {"active": 8, "inactive": 892}
    # Review finding F8: the library collapses to exactly the fragment
    # pool's distinct parents — plate/well must never leak into compound
    # identity (registry holds exactly one compound per fragment).
    assert report.n_compounds == len(FRAGMENTS) == 10
    assert registry.count_compounds() == len(FRAGMENTS)
    assert len({row["compound_id"] for row in ledger.query({})}) == len(FRAGMENTS)

    rows = ledger.query({"target_domain_id": CABDF1_BD2})
    assert len(rows) == 900

    # Spec: ~892 inactive, all typed direct_measurement — inactives from a
    # screened library are tested inactives, never implied ones.
    counts = ledger.outcome_counts({"target_domain_id": CABDF1_BD2})
    assert counts == {"direct_measurement": {"active": 8, "inactive": 892}}
    assert ledger.query({"evidence_type": "library_implied_inactive"}) == []

    # Observable + threshold in force are recorded on every row.
    for row in rows:
        assert row["units"] == "ppm"
        assert row["value"] in (0.12, 0.02)
        assert row["threshold_value"] == 0.10
        assert row["threshold_comparator"] == ">="
        assert row["provenance_kind"] == "internal_plate_well"
        assert row["provenance_ref"].startswith("DSI-2026-01/Plate")
        assert "deconvolution=post" in row["infra_note"]
        # Review finding F6: when the screen ran is persisted on the row.
        assert "screened_at=2026-01-20" in row["infra_note"]


# -- task 2.2: mixture semantics ----------------------------------------------------


def test_pre_deconvolution_mixture_hit_gives_four_inconclusive_rows(stores, seed):
    ledger, registry = stores
    members = [
        _observation(f"Plate 1 {well}", smiles, mixture_id="M12",
                     deconvolution_status="pre", csp_ppm=0.142)
        for well, smiles in zip(("A1", "A2", "A3", "A4"), FRAGMENTS[:4])
    ]
    report = ingest_screen(_batch(members), ledger, registry, seed)
    assert report.n_rows == 4
    assert report.outcome_counts == {"inconclusive": 4}

    rows = ledger.query({"run_id": report.run_id})
    assert {row["outcome"] for row in rows} == {"inconclusive"}  # none active
    assert all("mixture_id=M12" in row["infra_note"] for row in rows)
    assert all("deconvolution=pre" in row["infra_note"] for row in rows)
    assert {row["assay_method"] for row in rows} == {"15N-HSQC (mixture of 4)"}
    assert all(row["assay_observable"] == "weighted CSP" for row in rows)
    assert all(row["value"] == 0.142 for row in rows)
    # The four members are four distinct registered compounds.
    assert len({row["compound_id"] for row in rows}) == 4


def test_below_cutoff_mixture_is_inactive_not_inconclusive(stores, seed):
    ledger, registry = stores
    members = [
        _observation(f"Plate 1 {well}", smiles, mixture_id="M3",
                     deconvolution_status="pre", csp_ppm=0.03)
        for well, smiles in zip(("B1", "B2"), FRAGMENTS[4:6])
    ]
    report = ingest_screen(_batch(members), ledger, registry, seed)
    assert report.outcome_counts == {"inactive": 2}
    rows = ledger.query({"run_id": report.run_id})
    assert {row["assay_method"] for row in rows} == {"15N-HSQC (mixture of 2)"}


def test_post_deconvolution_members_resolve_by_the_cutoff(stores, seed):
    ledger, registry = stores
    members = [
        _observation(f"Plate 1 {well}", smiles, mixture_id="M12",
                     deconvolution_status="post", csp_ppm=csp)
        for well, smiles, csp in (
            ("A1", FRAGMENTS[0], 0.150),  # the hit
            ("A2", FRAGMENTS[1], 0.010),  # co-members now known negative
            ("A3", FRAGMENTS[2], 0.010),
            ("A4", FRAGMENTS[3], 0.100),  # exactly at cutoff: active (>=)
        )
    ]
    report = ingest_screen(_batch(members), ledger, registry, seed)
    assert report.outcome_counts == {"active": 2, "inactive": 2}
    rows = ledger.query({"run_id": report.run_id, "outcome": "active"})
    assert {row["value"] for row in rows} == {0.150, 0.100}
    # Membership is still recorded, but the measured single is not "mixture of".
    assert all("mixture_id=M12" in row["infra_note"] for row in ledger.query({"run_id": report.run_id}))
    assert {row["assay_method"] for row in ledger.query({"run_id": report.run_id})} == {"15N-HSQC"}


# -- task 2.3: idempotency ----------------------------------------------------------


def test_reingesting_the_same_batch_is_refused(stores, seed):
    ledger, registry = stores
    batch = _batch([_observation("Plate 1 A1", FRAGMENTS[0])])
    report = ingest_screen(batch, ledger, registry, seed)
    with pytest.raises(BatchAlreadyIngestedError) as exc_info:
        ingest_screen(batch, ledger, registry, seed)
    assert batch.batch_id in str(exc_info.value)
    assert run_id_for_batch(batch.batch_id) in str(exc_info.value)
    # The ledger still holds exactly the first ingest's rows.
    assert len(ledger.query({"run_id": report.run_id})) == report.n_rows == 1


def test_reingest_refused_after_full_batch_superseded(stores, seed):
    """Review finding F1: correcting a bad ingest supersedes every row of
    the batch (the path BatchAlreadyIngestedError's message documents).
    Once ALL original rows are superseded, a default (current-best)
    run-scoped query finds nothing — the idempotency guard must still
    refuse a re-ingest, or the ledger double-populates alongside the
    superseding rows.
    """
    ledger, registry = stores
    members = [
        _observation(f"Plate 1 {well}", smiles, mixture_id="M12",
                     deconvolution_status="pre", csp_ppm=0.142)
        for well, smiles in zip(("A1", "A2", "A3", "A4"), FRAGMENTS[:4])
    ]
    batch = _batch(members)
    report = ingest_screen(batch, ledger, registry, seed)

    originals = ledger.query({"run_id": report.run_id})
    assert len(originals) == 4
    # Correct the whole batch via supersession under a separate
    # correction run (the ledger's own correction semantics).
    row_keys = (
        "compound_id", "target_domain_id", "target_sequence", "assay_method",
        "assay_observable", "units", "threshold_value", "threshold_comparator",
        "measured_on", "evidence_type", "provenance_kind", "provenance_ref",
        "infra_note",
    )
    for row in originals:
        replacement = {k: row[k] for k in row_keys if row.get(k) is not None}
        replacement.update(
            value=row["value"],
            outcome="inactive",  # corrected call: the flag was a false alarm
            confidence_reason=(
                "corrected by review: the M12 perturbation traced to buffer"
                " carry-over; supersedes the pre-deconvolution flag"
            ),
            agent="inhouse-screen-ingest",
            run_id=report.run_id + ":correction",
        )
        ledger.supersede(row["id"], replacement)
    # Every original row of the batch is now superseded.
    assert ledger.query({"run_id": report.run_id}) == []

    with pytest.raises(BatchAlreadyIngestedError) as exc_info:
        ingest_screen(batch, ledger, registry, seed)
    assert batch.batch_id in str(exc_info.value)
    # Nothing new was appended: the run still holds only the four
    # original rows (superseded), plus four corrections under the other
    # run id.
    assert ledger.query({"run_id": report.run_id}) == []
    assert len(ledger.query({"run_id": report.run_id}, include_superseded=True)) == 4
    assert len(ledger.query({}, include_superseded=True)) == 8


def test_observation_without_any_observable_fails_naming_well(stores, seed):
    """Review finding F4: a malformed observation fails the batch in the
    PURE pass — every observation's rows are built and validated (the
    ledger's own write-path ``validate_row``) before the first ``curate``
    call, so the GOOD observation's in-house alias is never orphaned
    either. The two-observation batch is what discriminates the fix:
    under the old per-row curate-then-validate ordering the first
    (good) observation would already be registered when the second
    fails, leaving count_compounds() == 1."""
    ledger, registry = stores
    good = _observation("Plate 9 C3", FRAGMENTS[0])
    bad = dataclasses.replace(_observation("Plate 9 C4", FRAGMENTS[1]), csp_ppm=None)
    with pytest.raises(ScreenValidationError) as exc_info:
        ingest_screen(_batch([good, bad]), ledger, registry, seed)
    assert "Plate 9 C4" in str(exc_info.value)
    assert ledger.query({}) == []
    assert registry.count_compounds() == 0


def test_pure_pass_runs_ledger_validate_row_before_any_write(
    stores, seed, monkeypatch
):
    """Review finding G1: the pure pass runs the ledger's own write-path
    ``validate_row`` on every built row and folds violations into a
    ScreenValidationError naming plate/well, BEFORE any registry write.
    Every violation class ``validate_row`` checks is pre-guarded by the
    input models (ScreenObservation/ScreenBatch/DomainTarget), so the
    check is exercised here by injecting a row-construction defect —
    the pure pass must catch what construction let through, and curate
    nothing."""
    import bromodomain_triage.ingest.ingest as ingest_module

    ledger, registry = stores
    real_rows = ingest_module._observation_rows

    def defective(batch, obs, domain, structure, run_id, mixture_size):
        rows = real_rows(batch, obs, domain, structure, run_id, mixture_size)
        rows[0]["units"] = None  # a construction defect validate_row must catch
        return rows

    monkeypatch.setattr(ingest_module, "_observation_rows", defective)
    good = _observation("Plate 9 C3", FRAGMENTS[0])
    also_failing = _observation("Plate 9 C4", FRAGMENTS[1])
    with pytest.raises(ScreenValidationError) as exc_info:
        ingest_screen(_batch([good, also_failing]), ledger, registry, seed)
    message = str(exc_info.value)
    assert "Plate 9 C3" in message  # the defective row's own well is named
    assert "value/units" in message
    assert ledger.query({}) == []
    assert registry.count_compounds() == 0


# -- TSA ΔTm reads (review finding F5; design decision 2) -------------------------

def _tsa_observation(**overrides) -> ScreenObservation:
    fields = {
        "plate": "Plate 3",
        "well": "C5",
        "smiles": FRAGMENTS[0],
        "library": "DSI-poised Enamine (Enamine)",
        "experiment_type": "TSA",
        "deconvolution_status": "post",
    }
    fields.update(overrides)
    return ScreenObservation(**fields)


def test_dtm_only_observation_passes_the_observable_gate(stores, seed):
    """A TSA-only row is ingestible: dtm_c counts as the continuous
    observable (csp_ppm/kd_mm absent is no longer a rejection)."""
    ledger, registry = stores
    obs = _tsa_observation(dtm_c=2.3)
    batch = _batch([obs], batch_id="tsa-2026-03", cutoff=0.10)
    # No dtm_cutoff_c on the batch: no hit-call semantics in force.
    report = ingest_screen(batch, ledger, registry, seed)
    assert report.n_rows == 1
    (row,) = ledger.query({"run_id": report.run_id})
    assert row["assay_observable"] == "ΔTm"
    assert row["units"] == "°C"
    assert row["value"] == 2.3
    assert row["outcome"] == "inconclusive"
    # No TSA cutoff in force -> no threshold pair is fabricated.
    assert row["threshold_value"] is None
    assert row["threshold_comparator"] is None
    assert "dtm_cutoff_c" in row["confidence_reason"]


def test_dtm_hit_call_uses_dtm_cutoff_c(stores, seed):
    """With dtm_cutoff_c supplied, the same cutoff-threshold pattern as
    the CSP screen applies: ΔTm >= cutoff -> active, below -> inactive."""
    ledger, registry = stores
    observations = [
        _tsa_observation(well="C5", dtm_c=2.3, smiles=FRAGMENTS[0]),
        _tsa_observation(well="C6", dtm_c=0.4, smiles=FRAGMENTS[1]),
    ]
    batch = ScreenBatch(
        batch_id="tsa-cut-2026-03",
        target=CABDF1_BD2,
        cutoff_ppm=0.10,
        screened_at="2026-01-20",
        observations=observations,
        dtm_cutoff_c=1.0,
    )
    report = ingest_screen(batch, ledger, registry, seed)
    assert report.n_rows == 2
    assert report.outcome_counts == {"active": 1, "inactive": 1}
    (hit,) = ledger.query({"run_id": report.run_id, "outcome": "active"})
    assert hit["assay_observable"] == "ΔTm" and hit["units"] == "°C"
    # The threshold pair is the TSA cutoff — the ppm screen cutoff is
    # NOT carried onto the ΔTm row.
    assert hit["threshold_value"] == 1.0
    assert hit["threshold_comparator"] == ">="
    assert "ΔTm" in hit["confidence_reason"]
    assert "screened_at=2026-01-20" in hit["infra_note"]


def test_nonfinite_or_nonpositive_dtm_rejected():
    with pytest.raises(ScreenRowError, match="dtm_c must be a finite number"):
        _tsa_observation(dtm_c=float("nan"))
    with pytest.raises(ScreenValidationError, match="dtm_cutoff_c"):
        ScreenBatch(
            batch_id="b",
            target=CABDF1_BD2,
            cutoff_ppm=0.10,
            screened_at="2026-01-20",
            dtm_cutoff_c=0.0,
            observations=[_tsa_observation(dtm_c=1.0)],
        )
