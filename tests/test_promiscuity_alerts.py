"""Additive detailed medchem alerts and legacy-pair compatibility."""

from __future__ import annotations

from dataclasses import replace

import pytest
from medchem.catalogs import NamedCatalogs
from rdkit import Chem

from bromodomain_triage.chemistry.alerts import (
    AGGREGATION_FREQUENT_HITTER,
    CATALOGUE_RULE_VERSION,
    MEDCHEM_VERSION,
    REACTIVE_UNSTABLE,
    match_alert_details,
    match_alerts,
    screen_standardised_alerts,
    validate_alert_screen,
)
from bromodomain_triage.chemistry.standardise import standardise_structure

RHODANINE = r"O=C1NC(=S)S/C1=C\c1ccccc1"


def test_known_positive_control_retains_all_reproducible_match_details():
    result = screen_standardised_alerts(RHODANINE)
    assert result.medchem_version == MEDCHEM_VERSION == "2.1.1"
    assert result.catalogue_rule_version == CATALOGUE_RULE_VERSION
    assert result.parent_compound_id == standardise_structure(RHODANINE).inchikey
    assert result.by_category(AGGREGATION_FREQUENT_HITTER)
    assert result.by_category(REACTIVE_UNSTABLE)
    assert any(match.catalogue == "pains_a" and "ene_rhod_A" in match.filter_name for match in result.matches)
    assert result.by_category("hitters") == ()
    parent = standardise_structure(RHODANINE).parent_mol
    for match in result.matches:
        assert match.atom_indices == tuple(sorted(set(match.atom_indices)))
        assert all(0 <= index < parent.GetNumAtoms() for index in match.atom_indices)
        assert match.matched_smiles
        assert Chem.MolFragmentToSmiles(parent, atomsToUse=list(match.atom_indices), canonical=True, isomericSmiles=True) == match.matched_smiles
        assert len(match.match_fingerprint) == 64
    validate_alert_screen(RHODANINE, result)


def test_atom_indices_are_target_parent_indices_not_query_target_pairs():
    parent = standardise_structure(RHODANINE).parent_mol
    entry = next(
        entry
        for entry in NamedCatalogs.brenk().GetMatches(parent)
        if entry.GetDescription() == "Michael_acceptor_1"
    )
    expected = tuple(sorted({pair[1] for pair in entry.GetFilterMatches(parent)[0].atomPairs}))
    assert expected == (0, 1, 6, 7)
    actual = next(
        match for match in match_alert_details(
            parent, parent_compound_id=Chem.MolToInchiKey(parent)
        ).matches
        if match.catalogue == "brenk" and match.filter_name == "Michael_acceptor_1"
    )
    assert actual.atom_indices == expected
    assert actual.matched_smiles == Chem.MolFragmentToSmiles(
        parent, atomsToUse=list(expected), canonical=True, isomericSmiles=True
    )


def test_no_match_compound_has_a_stable_empty_screen():
    first = screen_standardised_alerts("CC")
    second = screen_standardised_alerts("CC")
    assert first == second
    assert first.matches == () and first.fingerprint == second.fingerprint


def test_distinct_atom_sets_are_preserved_and_true_repeats_deduplicated(monkeypatch):
    class Match:
        def __init__(self, pairs):
            self.atomPairs = pairs

    class Entry:
        def GetDescription(self):
            return "synthetic maintained-entry double"

        def GetFilterMatches(self, mol):
            return [Match([(0, 0)]), Match([(0, 0)]), Match([(0, 1)])]

    class Catalogue:
        def GetMatches(self, parent):
            return [Entry()]

    monkeypatch.setattr(
        "bromodomain_triage.chemistry.alerts._catalog",
        lambda name: Catalogue() if name == "pains_a" else type("Empty", (), {"GetMatches": lambda self, mol: []})(),
    )
    parent = Chem.MolFromSmiles("CC")
    result = match_alert_details(parent, parent_compound_id=Chem.MolToInchiKey(parent))
    assert len(result.matches) == 2
    assert {match.atom_indices for match in result.matches} == {(0,), (1,)}
    assert len({match.match_fingerprint for match in result.matches}) == 2


def test_parent_identity_and_stale_fingerprints_fail_closed():
    result = screen_standardised_alerts(RHODANINE)
    parent = standardise_structure(RHODANINE).parent_mol
    with pytest.raises(ValueError, match="parent compound identity"):
        match_alert_details(parent, parent_compound_id="AAAAAAAAAAAAAA-AAAAAAAAAA-A")
    with pytest.raises(ValueError, match="stale or contradicts"):
        validate_alert_screen(RHODANINE, replace(result, fingerprint="0" * 64))


def test_original_registry_alert_pair_universe_is_unchanged():
    parent = standardise_structure(RHODANINE).parent_mol
    assert match_alerts(parent) == [
        ("brenk", "Michael_acceptor_1"),
        ("brenk", "Thiocarbonyl_group"),
        ("nih", "rhodanine"),
        ("pains_a", "ene_rhod_A(235)"),
        ("schembl", "SureChEMBL||Dithiocarbamate_min(1)||5"),
        ("schembl", "SureChEMBL||Thiazolidinone_min(1)||5"),
        ("schembl", "SureChEMBL||Thiocarbonyl_group_min(1)||5"),
    ]
