"""Task 4.1-4.2 — confidentiality marking and the egress guard."""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.ingest import (
    EgressRefused,
    ScreenBatch,
    ScreenObservation,
    assert_egress_allowed,
    ingest_screen,
    is_confidential,
)
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.targets import load_seed

CABDF1_BD2 = "Q5A4W8:383-494"

# Plate 4 B5 from the fixture dossier; its HCl salt is the public-looking form.
B5_SMILES = "COCC(=O)NC1=CC=CC(NC(C)=O)=C1"
B5_SALT = B5_SMILES + ".Cl"
# A public-catalogue-only compound (registered from a vendor catalogue).
CAFFEINE_SMILES = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
CAFFEINE_INCHIKEY = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"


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


def _ingest_one_hit(ledger, registry, seed) -> str:
    """Ingest a one-hit screen batch; return the hit's compound_id."""
    obs = ScreenObservation(
        plate="Plate 4",
        well="B5",
        smiles=B5_SMILES,
        library="DSI-poised Enamine (Enamine)",
        experiment_type="15N-HSQC",
        deconvolution_status="post",
        csp_ppm=0.141,
    )
    batch = ScreenBatch(
        batch_id="confidential-check",
        target=CABDF1_BD2,
        cutoff_ppm=0.10,
        screened_at="2026-01-20",
        observations=[obs],
    )
    report = ingest_screen(batch, ledger, registry, seed)
    (compound_id,) = {
        row["compound_id"] for row in ledger.query({"run_id": report.run_id})
    }
    return compound_id


# -- task 4.1: is_confidential -----------------------------------------------------


def test_ingested_fragment_is_confidential_by_provenance(stores, seed):
    ledger, registry = stores
    compound_id = _ingest_one_hit(ledger, registry, seed)
    assert is_confidential(compound_id, registry) is True
    aliases = registry.get_aliases(compound_id)
    assert any(
        a["source_kind"] == "in_house" and a["plate"] == "Plate 4" and a["well"] == "B5"
        for a in aliases
    )


def test_unregistered_compound_is_not_confidential(stores):
    _, registry = stores
    assert is_confidential("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", registry) is False


def test_vendor_only_compound_is_not_confidential(stores):
    _, registry = stores
    compound_id = registry.curate(
        CAFFEINE_SMILES,
        source_kind="vendor",
        library_or_catalogue="Sigma-Aldrich catalogue",
    )
    assert is_confidential(compound_id, registry) is False


# -- task 4.2: the egress guard -----------------------------------------------------


def test_confidential_hit_refused_without_flag_naming_the_compound(stores, seed):
    ledger, registry = stores
    compound_id = _ingest_one_hit(ledger, registry, seed)
    with pytest.raises(EgressRefused) as exc_info:
        assert_egress_allowed(compound_id, registry)
    exc = exc_info.value
    assert exc.compound_id == compound_id
    assert compound_id in str(exc)  # the refusal identifies the compound


def test_confidential_hit_allowed_with_flag(stores, seed):
    ledger, registry = stores
    compound_id = _ingest_one_hit(ledger, registry, seed)
    returned = assert_egress_allowed(
        compound_id, registry, allow_external_egress=True
    )
    assert returned == compound_id


def test_public_catalogue_only_compound_passes(stores):
    _, registry = stores
    compound_id = registry.curate(
        CAFFEINE_SMILES,
        source_kind="vendor",
        library_or_catalogue="Sigma-Aldrich catalogue",
    )
    # By id and by structure: no confidentiality refusal occurs.
    assert assert_egress_allowed(compound_id, registry) == compound_id
    assert assert_egress_allowed(CAFFEINE_SMILES, registry) == compound_id


def test_public_salt_of_inhouse_fragment_stays_confidential(stores, seed):
    """Guard resolves structures through chemistry-curation: the salt
    standardises to the same parent as the in-house fragment, so
    confidentiality follows the parent identity (design decision 5)."""
    ledger, registry = stores
    compound_id = _ingest_one_hit(ledger, registry, seed)
    # The salt form itself is NEVER registered; resolve-only.
    assert standardise_structure(B5_SALT).inchikey == compound_id
    with pytest.raises(EgressRefused) as exc_info:
        assert_egress_allowed(B5_SALT, registry)
    assert exc_info.value.compound_id == compound_id
    # And with explicit approval the same salt resolves to the same parent id.
    assert (
        assert_egress_allowed(B5_SALT, registry, allow_external_egress=True)
        == compound_id
    )
