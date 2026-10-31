"""Tasks 2.1-2.4 — ingest pipeline: outcomes, mixtures, idempotency."""

from __future__ import annotations

import dataclasses

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.ingest import (
    BatchAlreadyIngestedError,
    ScreenObservation,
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


def test_observation_without_any_observable_fails_naming_well(stores, seed):
    ledger, registry = stores
    bad = dataclasses.replace(_observation("Plate 9 C4", FRAGMENTS[0]), csp_ppm=None)
    with pytest.raises(ScreenValidationError) as exc_info:
        ingest_screen(_batch([bad]), ledger, registry, seed)
    assert "Plate 9 C4" in str(exc_info.value)
    assert ledger.query({}) == []
