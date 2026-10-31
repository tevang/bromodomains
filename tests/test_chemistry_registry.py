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

import logging

import pytest

from bromodomain_triage.chemistry import (
    CompoundRegistry,
    RegistryValidationError,
    StandardisationDriftError,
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

#: (S)-N-benzyl-1-phenylethanamine as its tartrate salt (review finding
#: D2): the amine fragment (16 heavy atoms) is the largest fragment, so
#: the chiral tartrate counterion (10 heavy atoms, 2 assigned centres) is
#: stripped by the spec-mandated salt stripping. The guard must compare
#: the parent's counts, not the salt's: this must register with the
#: parent's single stereocentre intact.
CHIRAL_AMINE_TARTRATE_SALT = (
    r"C[C@H](NCc1ccccc1)c1ccccc1.O=C(O)[C@H](O)[C@@H](O)C(=O)O"
)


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

    def test_same_source_form_new_provenance_appends_alias(self, registry):
        # Review finding D1: the same SMILES legitimately arriving from a
        # second source (in-house P7/E6 after a vendor registration of the
        # identical string) must be kept as a SECOND alias row — the
        # registry then exposes the in-house library/plate/well for the
        # compound ("Provenance makes a non-hit interpretable"); aliases
        # are append-only provenance records.
        vendor_id = registry.curate(
            "CN1CCNCC1",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        inhouse_id = registry.curate(
            "CN1CCNCC1",
            source_kind="in_house",
            library_or_catalogue="in-house DSI-poised library",
            plate="P7",
            well="E6",
        )
        assert inhouse_id == vendor_id
        assert registry.count_compounds() == 1
        aliases = registry.get_aliases(vendor_id)
        assert len(aliases) == 2
        inhouse = [a for a in aliases if a["source_kind"] == "in_house"]
        assert len(inhouse) == 1
        assert inhouse[0]["library_or_catalogue"] == (
            "in-house DSI-poised library"
        )
        assert inhouse[0]["plate"] == "P7"
        assert inhouse[0]["well"] == "E6"

    def test_identical_provenance_resubmission_still_idempotent(
        self, registry
    ):
        # D1 boundary: same source form + same provenance (even with a new
        # note) must NOT create duplicate alias rows.
        first = registry.curate(
            "CN1CCNCC1",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        second = registry.curate(
            "CN1CCNCC1",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
            note="re-import of the same catalogue row",
        )
        assert second == first
        assert len(registry.get_aliases(first)) == 1

    def test_differing_note_on_idempotent_path_logs_and_keeps_first(
        self, registry, caplog
    ):
        # Review finding G2: a note supplied with an idempotent
        # resubmission is NOT recorded (note is outside the provenance
        # identity; aliases append-only, design decision #3) — but the
        # drop must be visible: a WARNING naming the source form and both
        # notes, while the stored note and row count stay unchanged.
        first = registry.curate(
            "CN1CCNCC1",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
            note="original catalogue import",
        )
        with caplog.at_level(
            logging.WARNING, logger="bromodomain_triage.chemistry.store"
        ):
            second = registry.curate(
                "CN1CCNCC1",
                source_kind="vendor",
                library_or_catalogue="Enamine building blocks",
                note="batch 42 screen annotation",
            )
        assert second == first
        assert registry.count_compounds() == 1
        aliases = registry.get_aliases(first)
        assert len(aliases) == 1
        # The first record stands; the new note is not stored anywhere.
        assert aliases[0]["note"] == "original catalogue import"
        warnings = [
            record.getMessage()
            for record in caplog.records
            if record.levelno >= logging.WARNING
        ]
        assert any(
            "CN1CCNCC1" in message
            and "batch 42 screen annotation" in message
            and "original catalogue import" in message
            for message in warnings
        ), warnings

    def test_same_or_absent_note_on_idempotent_path_stays_quiet(
        self, registry, caplog
    ):
        # G2 boundary: nothing supplied, or the identical note supplied,
        # drops nothing — the idempotent path emits no WARNING.
        first = registry.curate(
            "CN1CCNCC1",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
            note="original catalogue import",
        )
        with caplog.at_level(
            logging.WARNING, logger="bromodomain_triage.chemistry.store"
        ):
            assert (
                registry.curate(
                    "CN1CCNCC1",
                    source_kind="vendor",
                    library_or_catalogue="Enamine building blocks",
                    note="original catalogue import",
                )
                == first
            )
            assert (
                registry.curate(
                    "CN1CCNCC1",
                    source_kind="vendor",
                    library_or_catalogue="Enamine building blocks",
                )
                == first
            )
        assert not [
            record
            for record in caplog.records
            if record.levelno >= logging.WARNING
        ]
        assert len(registry.get_aliases(first)) == 1

    def test_standardisation_drift_raises_and_stores_nothing(
        self, registry
    ):
        # Review finding D3: re-submitting a known source form must not
        # silently return an id inconsistent with the current
        # standardisation (e.g. after an RDKit/medchem bump). Simulated by
        # seeding an alias whose stored compound_id is stale.
        fresh_id = standardise_structure("CN1CCNCC1").inchikey
        stale_id = "AAAAAAAAAAAAAA-BBBBBBBBBB-A"  # not the current id
        assert stale_id != fresh_id
        with registry._conn:
            registry._conn.execute(
                "INSERT INTO compound (compound_id, parent_smiles, mol_weight,"
                " stereo_assigned_before, stereo_unassigned_before,"
                " stereo_assigned_after, stereo_unassigned_after, registered_at)"
                " VALUES (?, 'CN1CCNCC1', 100.21, 0, 0, 0, 0,"
                " '2026-01-01T00:00:00+00:00')",
                (stale_id,),
            )
            registry._conn.execute(
                "INSERT INTO alias (id, compound_id, source_form, source_kind,"
                " library_or_catalogue, plate, well, note, registered_at)"
                " VALUES ('a0', ?, 'CN1CCNCC1', 'vendor', 'legacy catalogue',"
                " NULL, NULL, NULL, '2026-01-01T00:00:00+00:00')",
                (stale_id,),
            )
        with pytest.raises(StandardisationDriftError) as excinfo:
            registry.curate(
                "CN1CCNCC1",
                source_kind="pdb",
                library_or_catalogue="PDB ligands",
            )
        message = str(excinfo.value)
        assert stale_id in message
        assert fresh_id in message
        # Nothing was stored: the seeded rows are untouched and no new
        # alias/compound/alert rows appeared.
        assert registry.count_compounds() == 1
        assert len(registry.get_aliases(stale_id)) == 1
        assert registry.get_compound(fresh_id) is None
        assert registry.get_alerts(stale_id) == []


class TestStereoGuard:
    def test_dropped_stereocentre_fails_and_stores_nothing(self, registry):
        # The parent itself loses an assigned centre in tautomerisation —
        # the guard's fail-closed side (also review finding D2's required
        # "must still fail" fixture).
        self._assert_dropped_stereo_fails_and_stores_nothing(
            registry, STEREO_LOSS_FIXTURE
        )

    def test_consumed_ez_bond_still_fails_closed(self, registry):
        # Review finding F2 (consumed side): (E)-prop-1-en-1-ol
        # canonicalises to propanal; the E/Z assignment is genuinely
        # consumed, so the guard fires regardless of
        # SetRemoveBondStereo(False) — before=1, after=0.
        self._assert_dropped_stereo_fails_and_stores_nothing(
            registry, r"C/C=C/O"
        )

    def _assert_dropped_stereo_fails_and_stores_nothing(
        self, registry, source_form
    ):
        with pytest.raises(StereoLossError) as excinfo:
            registry.curate(
                source_form,
                source_kind="vendor",
                library_or_catalogue="Enamine building blocks",
            )
        message = str(excinfo.value)
        # Error names the input and the before/after counts (spec scenario).
        assert source_form in message
        assert "before=1" in message
        assert "after=0" in message
        # Nothing was stored — not the compound, no alias, no alerts.
        inchikey = standardise_structure(source_form).inchikey
        assert registry.get_compound(inchikey) is None
        assert registry.get_aliases(inchikey) == []
        assert registry.get_alerts(inchikey) == []
        assert registry.count_compounds() == 0

    def test_surviving_ez_bond_registration_keeps_counts(self, registry):
        # Review finding F2 (surviving side): the alpha,beta C=C of
        # (E)-pent-3-en-2-one participates in tautomerism but survives as
        # a double bond in the canonical tautomer; with the default
        # removeBondStereo=True its assignment was stripped and the guard
        # rejected registration — the bond-level L-alanine problem.
        compound_id = registry.curate(
            r"C/C=C/C(C)=O",
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        compound = registry.get_compound(compound_id)
        assert compound is not None
        assert compound["stereo_assigned_before"] == 1
        assert compound["stereo_assigned_after"] == 1
        assert compound["parent_smiles"] == r"C/C=C/C(C)=O"

    def test_chiral_counterion_salt_still_registers(self, registry):
        # Review finding D2 (register side): a chiral tartrate counterion
        # is stripped by the spec-mandated largest-fragment selection and
        # must NOT trip the guard; the parent's assigned centre survives.
        compound_id = registry.curate(
            CHIRAL_AMINE_TARTRATE_SALT,
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        compound = registry.get_compound(compound_id)
        assert compound is not None
        # Counts describe the retained parent only (1 assigned centre);
        # the tartrate's 2 assigned centres never enter the comparison.
        assert compound["stereo_assigned_before"] == 1
        assert compound["stereo_assigned_after"] == 1
        assert "@" in compound["parent_smiles"]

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

    def test_unassigned_centre_count_recomputed_after_standardisation(
        self, registry
    ):
        # Review finding F1 (GLM; contested by DeepSeek — resolved
        # empirically): stereo_unassigned_after must be RE-DERIVED on the
        # post-pipeline mol. TautomerEnumerator's pickCanonical ends with
        # MolOps::assignStereochemistry(res, cleanIt=true, force=true), which
        # clears every _ChiralityPossible flag; stereo_counts then has to
        # re-derive them with flagPossibleStereoCenters=True (this RDKit
        # build's AssignStereochemistry defaults it to False), or the stored
        # unassigned count collapses to 0 on a surviving unassigned centre.
        compound_id = registry.curate(
            "CC(O)CC",  # 2-butanol: one potential-but-unassigned centre
            source_kind="vendor",
            library_or_catalogue="Enamine building blocks",
        )
        compound = registry.get_compound(compound_id)
        assert compound is not None
        # Assigned counts unchanged by the unassigned-count fix.
        assert compound["stereo_assigned_before"] == 0
        assert compound["stereo_assigned_after"] == 0
        # Unassigned centre survives the pipeline and is recorded.
        assert compound["stereo_unassigned_before"] == 1
        assert compound["stereo_unassigned_after"] == 1


class TestMigration0002:
    def test_upgrade_from_version_1_preserves_data(self, tmp_path):
        # D1 schema evolution: a registry created at migration 0001
        # (UNIQUE on source_form alone) upgrades cleanly to 0002 — all
        # rows preserved — and afterwards accepts a second provenance row
        # for the same source form.
        from bromodomain_triage.chemistry.schema import (
            _MIGRATION_0001,
            connect,
        )

        db_path = tmp_path / "compounds.sqlite"
        conn = connect(db_path)
        try:
            conn.execute(
                "CREATE TABLE schema_migrations ("
                " version INTEGER PRIMARY KEY,"
                " applied_at TEXT NOT NULL)"
            )
            conn.executescript(
                "BEGIN IMMEDIATE;\n"
                + _MIGRATION_0001
                + "\nINSERT INTO schema_migrations (version, applied_at)"
                " VALUES (1, '2026-01-01T00:00:00+00:00');\nCOMMIT;"
            )
            compound_id = standardise_structure("CN1CCNCC1").inchikey
            conn.execute(
                "INSERT INTO compound (compound_id, parent_smiles, mol_weight,"
                " stereo_assigned_before, stereo_unassigned_before,"
                " stereo_assigned_after, stereo_unassigned_after, registered_at)"
                " VALUES (?, 'CN1CCNCC1', 100.21, 0, 0, 0, 0,"
                " '2026-01-01T00:00:00+00:00')",
                (compound_id,),
            )
            conn.execute(
                "INSERT INTO alias (id, compound_id, source_form, source_kind,"
                " library_or_catalogue, plate, well, note, registered_at)"
                " VALUES ('a0', ?, 'CN1CCNCC1', 'vendor',"
                " 'Enamine building blocks', NULL, NULL, NULL,"
                " '2026-01-01T00:00:00+00:00')",
                (compound_id,),
            )
            conn.commit()
        finally:
            conn.close()

        # init_db applies 0002; the registry currently requires SCHEMA_VERSION
        # 2, so this also proves the migration ran.
        init_db(db_path)
        with CompoundRegistry(db_path) as reg:
            assert reg.count_compounds() == 1
            assert len(reg.get_aliases(compound_id)) == 1
            # Same source form, new in-house provenance: appended, and the
            # stored id matches the current standardisation (no drift).
            second = reg.curate(
                "CN1CCNCC1",
                source_kind="in_house",
                library_or_catalogue="in-house DSI-poised library",
                plate="P7",
                well="E6",
            )
            assert second == compound_id
            assert len(reg.get_aliases(compound_id)) == 2
            # Identical provenance again: still idempotent, no third row.
            assert (
                reg.curate(
                    "CN1CCNCC1",
                    source_kind="vendor",
                    library_or_catalogue="Enamine building blocks",
                )
                == compound_id
            )
            assert len(reg.get_aliases(compound_id)) == 2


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
