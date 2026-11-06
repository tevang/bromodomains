"""Library-v2 audit and most-specific dossier motif presentation."""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.audit import audit_library
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, load_library
from bromodomain_triage.chemotypes.matches import load_fixture_hits
from bromodomain_triage.triage.evidence import load_match_rows
from bromodomain_triage.triage.motifs import display_motifs, motif_cell


def _matches(library, smiles):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    return [
        {"motif_id": motif.id, "prevalence": {"pdb": {}, "chembl": {}}}
        for motif in library.motifs
        if mol.HasSubstructMatch(Chem.MolFromSmarts(motif.smarts))
    ]


def test_v2_new_motifs_have_store_backed_contact_justifications():
    library = load_library(LIBRARY_PATH)
    assert library.version == "2"
    assert {"aryl-sulfonamide", "urea"} <= set(library.by_id)
    assert library.by_id["aryl-sulfonamide"].justification[0].pdb_id == "5R4M"
    assert library.by_id["urea"].justification[0].pdb_id == "5POU"
    audit_library(library)


@pytest.mark.parametrize(
    "hit, expected",
    [
        ("Plate 4 B5", "acetamido-aryl"),
        ("Plate 4 E6", "1-methyl-pyrazole"),
        (
            "Plate 5 F8",
            "N-methyl/NH amide (acetyl-lysine mimic); aryl sulfonamide",
        ),
        ("Plate 1 E7", "aryl sulfonamide"),
        ("Plate 11 D6", "thiazole/thiadiazole amide; urea"),
        ("Plate 5 E9", "N-methyl/NH amide (acetyl-lysine mimic)"),
        ("Plate 2 B8", "none"),
        ("Plate 4 F6", "none"),
    ],
)
def test_disclosed_motif_cells_follow_specificity_and_lexicon(hit, expected):
    library = load_library(LIBRARY_PATH)
    row = next(row for row in load_fixture_hits() if row.hit == hit)
    mol = standardise_structure(row.smiles).parent_mol
    display = display_motifs(_matches(library, row.smiles), mol, library)
    assert motif_cell(display) == expected


@pytest.mark.parametrize(
    "hit, expected",
    [
        ("Plate 4 B5", "acetamido-aryl"),
        ("Plate 4 E6", "1-methyl-pyrazole"),
        (
            "Plate 5 F8",
            "N-methyl/NH amide (acetyl-lysine mimic); aryl sulfonamide",
        ),
        ("Plate 1 E7", "aryl sulfonamide"),
        ("Plate 11 D6", "thiazole/thiadiazole amide; urea"),
        ("Plate 5 E9", "N-methyl/NH amide (acetyl-lysine mimic)"),
        ("Plate 2 B8", "none"),
        ("Plate 4 F6", "none"),
    ],
)
def test_committed_match_rows_use_production_display_and_suppression(hit, expected):
    """Exercise the real match artifacts, not only synthetic motif detections."""

    library = load_library(LIBRARY_PATH)
    fixture_hit = next(row for row in load_fixture_hits() if row.hit == hit)
    parent = standardise_structure(fixture_hit.smiles).parent_mol
    match = load_match_rows()[standardise_structure(fixture_hit.smiles).inchikey]
    display = display_motifs(match["motifs"], parent, library)
    assert motif_cell(display) == expected
    if hit == "Plate 4 B5":
        raw_ids = {motif["motif_id"] for motif in match["motifs"]}
        assert {"acetamide", "acetamido-aryl"} <= raw_ids
        assert [motif.motif_id for motif in display] == ["acetamido-aryl"]
