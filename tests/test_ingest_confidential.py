"""Task 4.1-4.2 — confidentiality marking and the egress guard."""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemistry.standardise import INCHIKEY_RE, standardise_structure
from bromodomain_triage.ingest import (
    EgressRefused,
    ScreenBatch,
    ScreenObservation,
    assert_egress_allowed,
    ingest_screen,
    is_confidential,
)
from bromodomain_triage.ingest.confidential import _INCHIKEY_SKELETON_RE
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.targets import load_seed

CABDF1_BD2 = "Q5A4W8:383-494"

# Plate 4 B5 from the fixture dossier; its HCl salt is the public-looking form.
B5_SMILES = "COCC(=O)NC1=CC=CC(NC(C)=O)=C1"
B5_SALT = B5_SMILES + ".Cl"
# Plate 2 B8 from the fixture dossier — the in-house fragment is chiral;
# the stereo-stripped SMILES is what vendor exports routinely carry.
B8_CHIRAL_SMILES = "CC1=NC(CN2C[C@@H](F)C[C@H]2CN)=CS1"
B8_STRIPPED_SMILES = "CC1=NC(CN2CC(F)CC2CN)=CS1"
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


def test_stereo_stripped_sketch_of_inhouse_chiral_fragment_is_refused(stores, seed):
    """Review finding F3 (design decision 5): the guard matches
    confidentiality on the 14-char InChIKey connectivity skeleton — block 2
    encodes stereochemistry, so a stereo-stripped vendor-style sketch of an
    in-house chiral fragment keeps the skeleton but lands on a DIFFERENT
    compound_id; identity-only matching would let "structures derived from"
    a confidential compound (spec) escape."""
    ledger, registry = stores
    obs = ScreenObservation(
        plate="Plate 2",
        well="B8",
        smiles=B8_CHIRAL_SMILES,
        library="DSI-poised Enamine (Enamine)",
        experiment_type="15N-HSQC",
        deconvolution_status="post",
        csp_ppm=0.021,
    )
    batch = ScreenBatch(
        batch_id="stereo-check",
        target=CABDF1_BD2,
        cutoff_ppm=0.10,
        screened_at="2026-01-20",
        observations=[obs],
    )
    ingest_screen(batch, ledger, registry, seed)

    stripped_id = standardise_structure(B8_STRIPPED_SMILES).inchikey
    chiral_id = standardise_structure(B8_CHIRAL_SMILES).inchikey
    # The stereo block differs (only the registered chiral form is
    # confidential by identity) while the connectivity skeleton matches.
    assert stripped_id != chiral_id
    assert stripped_id[:14] == chiral_id[:14]
    assert is_confidential(stripped_id, registry) is False

    with pytest.raises(EgressRefused) as exc_info:
        assert_egress_allowed(B8_STRIPPED_SMILES, registry)
    assert exc_info.value.compound_id == stripped_id
    # Explicit approval passes for an approved destination only.
    assert (
        assert_egress_allowed(B8_STRIPPED_SMILES, registry,
                              allow_external_egress=True)
        == stripped_id
    )


def test_public_compound_on_no_inhouse_skeleton_still_passes(stores, seed):
    """Skeleton matching only refuses when a REGISTERED in-house compound
    shares the skeleton: a public-only compound on an unrelated skeleton is
    not blocked (F3 fail-open side stays open)."""
    _, registry = stores
    compound_id = registry.curate(
        CAFFEINE_SMILES,
        source_kind="vendor",
        library_or_catalogue="Sigma-Aldrich catalogue",
    )
    assert registry.inhouse_compound_ids_on_skeleton(compound_id[:14]) == []
    assert assert_egress_allowed(CAFFEINE_SMILES, registry) == compound_id


def test_bare_skeleton_of_confidential_compound_is_refused(stores, seed):
    """Review finding G3: a bare 14-char connectivity skeleton
    (``compound_id[:14]``) is an id-like query matched directly via
    ``inhouse_compound_ids_on_skeleton`` — it must NOT be handed to the
    standardiser (which would fail it with a chemistry error instead of
    a clean refusal)."""
    ledger, registry = stores
    compound_id = _ingest_one_hit(ledger, registry, seed)
    skeleton = compound_id[:14]
    # The dispatch precondition: the skeleton form does NOT match the
    # full-InChIKey regex, so without the skeleton branch it would fall
    # through to standardise_structure.
    assert INCHIKEY_RE.match(compound_id)
    assert not INCHIKEY_RE.match(skeleton)
    with pytest.raises(EgressRefused) as exc_info:
        assert_egress_allowed(skeleton, registry)
    assert exc_info.value.compound_id == skeleton
    # With explicit approval the skeleton passes through unchanged.
    assert (
        assert_egress_allowed(skeleton, registry, allow_external_egress=True)
        == skeleton
    )


def test_bare_skeleton_of_public_only_compound_passes(stores):
    """Review finding G3 (fail-open side): a bare skeleton carrying only
    public provenance passes the guard and is returned unchanged."""
    _, registry = stores
    compound_id = registry.curate(
        CAFFEINE_SMILES,
        source_kind="vendor",
        library_or_catalogue="Sigma-Aldrich catalogue",
    )
    skeleton = compound_id[:14]
    assert registry.inhouse_compound_ids_on_skeleton(skeleton) == []
    assert assert_egress_allowed(skeleton, registry) == skeleton


# -- review finding H1: skeleton-SHAPED text that is actually a structure --------

# 14 heavy atoms written with bare uppercase element symbols only, so both
# match ``^[A-Z]{14}$`` — yet they are SMILES (n-tetradecane and
# 1-aminotridecane), not InChIKey skeletons.
TETRADECANE_SMILES = "CCCCCCCCCCCCCC"
AMINOTRIDECANE_SMILES = "CCCCCCCCCCCCCN"


def test_skeleton_shaped_smiles_of_inhouse_compound_is_refused(stores):
    """Review finding H1 (fail-closed regression): a 14-bare-uppercase-atom
    SMILES matches the bare-skeleton regex syntactically but is a
    STRUCTURE. Before the fix it was dispatched as a skeleton id: the
    skeleton query found nothing (no InChIKey starts with SMILES text),
    the guard passed, and the SMILES was echoed back as its own
    compound_id — a confidential structure escaping. It must instead be
    standardised and refused on the resolved parent skeleton."""
    _, registry = stores
    compound_id = registry.curate(
        TETRADECANE_SMILES,
        source_kind="in_house",
        library_or_catalogue="DSI-poised Enamine (Enamine)",
        plate="Plate 9",
        well="A3",
    )
    # The ambiguous form: 14 chars, all A-Z, NOT a full InChIKey — and a
    # valid SMILES whose standardised parent is the registered compound.
    assert _INCHIKEY_SKELETON_RE.match(TETRADECANE_SMILES)
    assert not INCHIKEY_RE.match(TETRADECANE_SMILES)
    assert standardise_structure(TETRADECANE_SMILES).inchikey == compound_id
    with pytest.raises(EgressRefused) as exc_info:
        assert_egress_allowed(TETRADECANE_SMILES, registry)
    # Refused as the RESOLVED compound, not as the echoed input text.
    assert exc_info.value.compound_id == compound_id
    assert exc_info.value.compound_id != TETRADECANE_SMILES


def test_unrelated_skeleton_shaped_smiles_returns_resolved_compound_id(stores):
    """Review finding H1 (fail-open side preserved): an unrelated
    14-bare-uppercase-atom SMILES the registry has never seen passes —
    with its REAL resolved compound_id, not the input echoed back."""
    _, registry = stores
    assert _INCHIKEY_SKELETON_RE.match(AMINOTRIDECANE_SMILES)
    expected = standardise_structure(AMINOTRIDECANE_SMILES).inchikey
    returned = assert_egress_allowed(AMINOTRIDECANE_SMILES, registry)
    assert returned == expected  # the real resolved id
    assert returned != AMINOTRIDECANE_SMILES  # never the echoed input
    assert INCHIKEY_RE.match(returned)
