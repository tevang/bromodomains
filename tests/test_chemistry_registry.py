"""Spec-scenario tests for the compound registry (task 3.4).

Covers: hydrochloride + free base resolve to one compound_id with both
aliases retained; idempotent re-submission; no duplicate compound for a
new source form of an existing parent; dropped assigned stereocentre
fails with a named error and writes nothing; in-house registration
requires plate and well; every alias requires a library/catalogue; a
<300 Da PAINS-A fragment stays registered with its flag; multi-catalogue
matches are each recorded. All tests are offline.
"""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry import (
    CompoundRegistry,
    RegistryValidationError,
    StereoLossError,
    init_db,
    standardise_structure,
)

#: 5-benzylidene-rhodanine: MW 221.3 Da (verified), matches PAINS-A
#: ``ene_rhod_A`` plus BRENK/NIH/ChEMBL alerts — the advisory-at-fragment-
#: size and multi-catalogue fixture.
BENZYLIDENE_RHODANINE = r"O=C1NC(=S)S/C1=C\c1ccccc1"

#: Chiral 3,5-dimethyl-1,5-dihydro-2H-pyrrol-2-one: the assigned sp3
#: centre is genuinely stereogenic at parse time, but the canonical
#: tautomer is the aromatic hydroxypyrrole in which the centre is sp2 —
#: a real tautomer-driven stereochemistry loss, so the guard fires.
STEREO_LOSS_FIXTURE = r"CC1=C[C@H](C)C(=O)N1"


@pytest.fixture
def registry(tmp_path):
    """An initialized registry in a throwaway file (mirrors ledger fixture)."""
    db_path = tmp_path / "compounds.sqlite"
    init_db(db_path)
    with CompoundRegistry(db_path) as reg:
        yield reg


class TestOneCompoundAcrossSources:
    def test_hydrochloride_and_free_base_share_one_compound(self, registry):
        base_id = registry.curate(
            "CN1CCNCC1",
            source_kind="pdb",
            library_or_catalogue="PDB ligands",
        )
        salt_id = registry.curate(
            "CN1CCNCC1.Cl",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        assert salt_id == base_id
        assert registry.count_compounds() == 1
        aliases = registry.get_aliases(base_id)
        assert len(aliases) == 2
        forms = {a["source_form"] for a in aliases}
        assert forms == {"CN1CCNCC1", "CN1CCNCC1.Cl"}
        by_form = {a["source_form"]: a for a in aliases}
        assert by_form["CN1CCNCC1"]["source_kind"] == "pdb"
        assert by_form["CN1CCNCC1.Cl"]["source_kind"] == "vendor"

    def test_resubmitted_source_form_is_idempotent(self, registry):
        first = registry.curate(
            "CN1CCNCC1.Cl",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        second = registry.curate(
            "CN1CCNCC1.Cl",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        assert second == first
        assert registry.count_compounds() == 1
        assert len(registry.get_aliases(first)) == 1

    def test_new_source_form_creates_no_new_compound(self, registry):
        base_id = registry.curate(
            "CN1CCNCC1",
            source_kind="pdb",
            library_or_catalogue="PDB ligands",
        )
        proto_id = registry.curate(
            "C[NH+]1CCNCC1.[Cl-]",
            source_kind="vendor",
            library_or_catalogue="Sigma-Aldrich catalogue",
        )
        assert proto_id == base_id
        assert registry.count_compounds() == 1
        assert len(registry.get_aliases(base_id)) == 2


class TestStereoGuard:
    def test_dropped_stereocentre_fails_and_stores_nothing(self, registry):
        with pytest.raises(StereoLossError) as excinfo:
            registry.curate(
                STEREO_LOSS_FIXTURE,
                source_kind="vendor",
                library_or_catalogue="Enamine building blocks",
            )
        message = str(excinfo.value)
        # Error names the input and the before/after counts (spec scenario).
        assert STEREO_LOSS_FIXTURE in message
        assert "before=1" in message
        assert "after=0" in message
        # Nothing was stored — not the compound, no alias, no alerts.
        inchikey = standardise_structure(STEREO_LOSS_FIXTURE).inchikey
        assert registry.get_compound(inchikey) is None
        assert registry.get_aliases(inchikey) == []
        assert registry.get_alerts(inchikey) == []
        assert registry.count_compounds() == 0

    def test_preserved_stereochemistry_counts_stored(self, registry):
        compound_id = registry.curate(
            "C[C@H](O)CC",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        compound = registry.get_compound(compound_id)
        assert compound is not None
        assert compound["stereo_assigned_before"] == 1
        assert compound["stereo_unassigned_before"] == 0
        assert compound["stereo_assigned_after"] == 1
        assert compound["stereo_unassigned_after"] == 0
        assert "@" in compound["parent_smiles"]


class TestProvenanceValidation:
    @pytest.mark.parametrize(
        "kwargs, missing",
        [
            ({"plate": "P7"}, "well"),
            ({"well": "E6"}, "plate"),
            ({}, "plate, well"),
        ],
    )
    def test_inhouse_requires_plate_and_well(self, registry, kwargs, missing):
        with pytest.raises(RegistryValidationError) as excinfo:
            registry.curate(
                "CN1CCNCC1",
                source_kind="in_house",
                library_or_catalogue="in-house DSI-poised library",
                **kwargs,
            )
        assert f"missing: {missing}" in str(excinfo.value)
        assert registry.count_compounds() == 0

    def test_library_or_catalogue_required_for_every_alias(self, registry):
        with pytest.raises(RegistryValidationError, match="library_or_catalogue"):
            registry.curate(
                "CN1CCNCC1",
                source_kind="vendor",
                library_or_catalogue="  ",
            )
        assert registry.count_compounds() == 0

    def test_unknown_source_kind_rejected(self, registry):
        with pytest.raises(RegistryValidationError, match="source_kind"):
            registry.curate(
                "CN1CCNCC1",
                source_kind="somewhere",
                library_or_catalogue="junk",
            )
        assert registry.count_compounds() == 0

    def test_inhouse_provenance_is_stored(self, registry):
        compound_id = registry.curate(
            "CN1CCNCC1",
            source_kind="in_house",
            library_or_catalogue="in-house DSI-poised library",
            plate="P7",
            well="E6",
        )
        alias = registry.get_aliases(compound_id)[0]
        assert alias["source_kind"] == "in_house"
        assert alias["library_or_catalogue"] == "in-house DSI-poised library"
        assert alias["plate"] == "P7"
        assert alias["well"] == "E6"


class TestAdvisoryAlerts:
    def test_fragment_sized_pains_a_match_stays_registered(self, registry):
        compound_id = registry.curate(
            BENZYLIDENE_RHODANINE,
            source_kind="vendor",
            library_or_catalogue="Maybridge fragment library",
        )
        compound = registry.get_compound(compound_id)
        assert compound is not None  # remains registered
        assert compound["mol_weight"] < 300.0
        flags = registry.get_alerts(compound_id)
        pains_a = [f for f in flags if f["catalogue"] == "pains_a"]
        assert pains_a, f"expected a pains_a flag, got {flags}"
        assert all(f["filter_name"] for f in pains_a)

    def test_multi_catalogue_matches_each_recorded(self, registry):
        compound_id = registry.curate(
            BENZYLIDENE_RHODANINE,
            source_kind="vendor",
            library_or_catalogue="Maybridge fragment library",
        )
        flags = registry.get_alerts(compound_id)
        catalogues = {f["catalogue"] for f in flags}
        # Verified on medchem 2.1.1: PAINS-A, BRENK, NIH and ChEMBL
        # (schembl) all match this structure.
        assert {"pains_a", "brenk", "nih", "schembl"} <= catalogues
        assert all(f["filter_name"] for f in flags)

    def test_alert_match_has_no_deletion_api(self, registry):
        # Advisory-only is enforced by absence: the registry offers no way
        # to delete or exclude a compound on alert grounds.
        for name in ("delete", "remove", "exclude", "drop"):
            assert not hasattr(registry, name), name

    def test_clean_compound_has_no_flags(self, registry):
        compound_id = registry.curate(
            "CN1CCNCC1",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        assert registry.get_alerts(compound_id) == []
