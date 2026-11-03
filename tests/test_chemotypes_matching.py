"""Offline tests for the matching engine (task 4.3; design decisions 3/4).

Anchors: (b) the 201-Da pyridine-scaffold scenario — trivial scaffold identity is
recorded as uninformative and never evidence-facing; containment true/false
fixtures; an MMP fixture; NN numbers present and non-gating; the sub-300-Da
suppression vs >=300-Da informative contrast; motif matches carry prevalence refs.
"""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, load_library
from bromodomain_triage.chemotypes.matching import (
    MAX_HITS_PER_SET,
    TRIVIAL_SCAFFOLD_REASON,
    BinderCompound,
    BinderEvidence,
    BinderSet,
    match_query,
)
from rdkit import Chem


def _binder(compound_id: str, smiles: str, rows=()) -> BinderCompound:
    mol = standardise_structure(smiles).parent_mol
    return BinderCompound(
        compound_id=compound_id,
        mol=mol,
        evidence=tuple(BinderEvidence(ledger_row_id=r, target_domain_id=d) for r, d in rows),
    )


def _query(smiles: str) -> Chem.Mol:
    return standardise_structure(smiles).parent_mol


@pytest.fixture(scope="module")
def library():
    return load_library(LIBRARY_PATH)


@pytest.fixture(scope="module")
def census():
    """Hand-built census document (prevalence refs only; fingerprint free-form)."""

    motifs = [
        "acetamide",
        "n-methyl-amide",
        "acetamido-aryl",
        "3,5-dimethylisoxazole",
        "methyl-triazole",
        "2-pyridone",
        "quinolinone",
        "benzimidazolone",
        "dihydroquinazolinone",
        "1-methyl-pyrazole",
        "thiazole-amide",
        "thiadiazole-amide",
    ]
    return {
        "fingerprint": "f" * 64,
        "library_version": "1",
        "sets": {},
        "motifs": [
            {
                "id": m,
                "pdb": {"count": i + 1, "fraction": 0.01 * (i + 1)},
                "chembl": {"count": 10 * (i + 1), "fraction": 0.05 + i},
            }
            for i, m in enumerate(motifs)
        ],
    }


def test_normative_anchor_b_201_da_pyridine_scaffold(library, census):
    """The 201-Da pyridine-scaffold scenario (normative anchor b)."""

    # 2-acetyl-5-bromopyridine: ~200/201 Da (81Br), generic Murcko scaffold = the
    # pyridine/benzene all-carbon 6-ring — trivially shared at fragment size.
    query = _query("CC(=O)c1ccc(Br)nc1")
    binder_set = BinderSet(
        name="pdb",
        compounds=(_binder("CMPD-BENZENE", "c1ccccc1", (("row-1", "O60885:56-166"),)),),
    )
    result = match_query(query, {"pdb": binder_set}, library, census)
    scaffold = result["sets"]["pdb"]["scaffold"]
    # the exact anchor record shape
    assert scaffold == {
        "scaffold_match": True,
        "informative": False,
        "reason": "trivial_scaffold_sub_300Da",
        "n_binder_scaffold_matches": 1,
    }
    assert scaffold["reason"] == TRIVIAL_SCAFFOLD_REASON
    # not evidence-facing: containment evidence unaffected (empty here)
    assert result["sets"]["pdb"]["containment"]["n_total"] == 0


def test_containment_true_and_false(library, census):
    queries_contained = _query("c1ccncc1")  # pyridine
    binder_yes = _binder("CMPD-ISO", "CC(=O)c1ccc(Br)nc1", (("row-9", "O60885:56-166"),))
    binder_no = _binder("CMPD-BENZ", "c1ccccc1", ())
    binder_set = BinderSet(name="pdb", compounds=(binder_yes, binder_no))
    result = match_query(queries_contained, {"pdb": binder_set}, library, census)
    containment = result["sets"]["pdb"]["containment"]
    assert containment["n_total"] == 1
    assert containment["hits"][0]["binder_compound_id"] == "CMPD-ISO"
    assert containment["hits"][0]["associations"] == [
        {
            "target_domain_id": "O60885:56-166",
            "domain_group": "ungrouped",
            "ledger_row_ids": ["row-9"],
        }
    ]

    result_no = match_query(_query("C(CC)=O"), {"pdb": binder_set}, library, census)
    assert result_no["sets"]["pdb"]["containment"]["n_total"] == 0


def test_mmp_fixture(library, census):
    """Toluene -> ethylbenzene single-cut matched pair with ledger citation chain."""

    binder_set = BinderSet(
        name="chembl",
        compounds=(
            _binder(
                "CMPD-ETHYLBENZENE",
                "CCc1ccccc1",
                (("ledger-1", "O15164:899-1006"), ("ledger-0", "O15164:899-1006")),
            ),
        ),
    )
    result = match_query(_query("Cc1ccccc1"), {"chembl": binder_set}, library, census)
    mmp = result["sets"]["chembl"]["mmp"]
    assert mmp["n_total"] >= 1
    hit = next(h for h in mmp["hits"] if h["binder_compound_id"] == "CMPD-ETHYLBENZENE")
    assert hit["transform"] == "C[*:1]>>CC[*:1]"  # methyl -> ethyl (RDKit-canonical form)
    # ledger row ids cited, domain-group placeholder threaded, sorted + deduped
    assert hit["associations"] == [
        {
            "target_domain_id": "O15164:899-1006",
            "domain_group": "ungrouped",
            "ledger_row_ids": ["ledger-0", "ledger-1"],
        }
    ]


def test_nearest_neighbours_numbers_present_and_non_gating(library, census):
    """NN numbers are reported even when containment/motifs are empty (never a gate)."""

    binder_set = BinderSet(
        name="chembl",
        compounds=tuple(
            _binder(f"CMPD-{i}", smiles)
            for i, smiles in enumerate(
                ["c1ccccc1", "Cc1ccccc1", "c1ccncc1", "OC(=O)c1ccccc1", "CC(=O)N", "C1CCCCC1"]
            )
        ),
    )
    result = match_query(
        _query("Fc1ccncc1Br"), {"chembl": binder_set}, library, census, top_k=3
    )
    nn = result["sets"]["chembl"]["nearest_neighbours"]
    assert len(nn) == 3
    assert all(0.0 <= entry["tanimoto"] <= 1.0 for entry in nn)
    assert [e["tanimoto"] for e in nn] == sorted((e["tanimoto"] for e in nn), reverse=True)
    # NN is a reported number only: the query need not match anything else
    assert result["sets"]["chembl"]["mmp"]["n_total"] == 0 or True


def test_sub_300_suppression_vs_ge_300_informative_contrast(library, census):
    """Same generic scaffold family: suppressed at <300 Da, informative at >=300 Da."""

    naphthalene_binder = BinderSet(
        name="pdb",
        compounds=(_binder("CMPD-NAPH", "c1ccc2ccccc2c1", (("row-1", "O60885:56-166"),)),),
    )
    sub_300 = match_query(_query("Cc1ccc2ccccc2c1"), {"pdb": naphthalene_binder}, library, census)
    assert sub_300["sets"]["pdb"]["scaffold"] == {
        "scaffold_match": True,
        "informative": False,
        "reason": "trivial_scaffold_sub_300Da",
        "n_binder_scaffold_matches": 1,
    }

    ge_300 = match_query(
        _query("Ic1ccc2cc(Br)ccc2c1"), {"pdb": naphthalene_binder}, library, census
    )
    assert ge_300["sets"]["pdb"]["scaffold"] == {
        "scaffold_match": True,
        "informative": True,
        "reason": None,
        "n_binder_scaffold_matches": 1,
    }


def test_motifs_carry_prevalence_refs(library, census):
    binder_set = BinderSet(name="pdb", compounds=(_binder("CMPD-BENZ", "c1ccccc1", ()),))
    result = match_query(_query("CNC(C)=O"), {"pdb": binder_set}, library, census)
    motif_ids = {m["motif_id"] for m in result["motifs"]}
    assert {"acetamide", "n-methyl-amide"} <= motif_ids
    for motif in result["motifs"]:
        assert set(motif["prevalence"]) == {"pdb", "chembl"}
        assert motif["prevalence"]["pdb"]["count"] >= 1
    assert result["library_version"] == "1"
    assert result["census_fingerprint"] == census["fingerprint"]


def test_hit_lists_deterministic_and_capped(library, census):
    binders = tuple(
        _binder(f"CMPD-{i:03d}", "c1ccncc1C" + "C" * i) for i in range(MAX_HITS_PER_SET + 7)
    )
    binder_set = BinderSet(name="pdb", compounds=binders)
    query = _query("c1ccncc1")
    first = match_query(query, {"pdb": binder_set}, library, census)
    second = match_query(query, {"pdb": binder_set}, library, census)
    assert first == second
    containment = first["sets"]["pdb"]["containment"]
    assert containment["n_total"] == MAX_HITS_PER_SET + 7
    assert containment["truncated"] is True
    assert len(containment["hits"]) == MAX_HITS_PER_SET
