"""Offline tests for the matching engine (task 4.3; design decisions 3/4).

Anchors: (b) the 201-Da pyridine-scaffold scenario — trivial scaffold identity is
recorded as uninformative and never evidence-facing; containment true/false
fixtures; an MMP fixture (F3 non-structural hit shape); F2 fragment-vs-drug MMP
recall with the parameterised relative delta cap; NN numbers present and
non-gating (F6 concrete assertion); the sub-300-Da suppression vs >=300-Da
informative contrast; motif matches carry prevalence refs; F8 missing-evidence
marker on binder hits without ledger evidence.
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


def _binder(compound_id: str, smiles: str, rows=(), evidence_type="structural_pose") -> BinderCompound:
    mol = standardise_structure(smiles).parent_mol
    return BinderCompound(
        compound_id=compound_id,
        mol=mol,
        # F1: evidence is a stable content key {evidence_type, provenance_kind,
        # provenance_ref, compound_id, target_domain_id} — never a raw uuid.
        evidence=tuple(
            BinderEvidence(
                evidence_type=evidence_type,
                provenance_kind=(
                    "pdbe" if evidence_type == "structural_pose" else "chembl"
                ),
                provenance_ref=ref,
                compound_id=compound_id,
                target_domain_id=domain,
            )
            for ref, domain in rows
        ),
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
    hit = containment["hits"][0]
    assert hit["binder_compound_id"] == "CMPD-ISO"
    # F1: stable content-key evidence refs (never raw per-environment row ids)
    assert hit["associations"] == [
        {
            "target_domain_id": "O60885:56-166",
            "domain_group": "ungrouped",
            "evidence_refs": [
                {
                    "evidence_type": "structural_pose",
                    "provenance_kind": "pdbe",
                    "provenance_ref": "row-9",
                    "compound_id": "CMPD-ISO",
                    "target_domain_id": "O60885:56-166",
                }
            ],
        }
    ]
    # F8: hits on evidence-backed binders carry NO missing-evidence marker
    assert "evidence_missing" not in hit

    result_no = match_query(_query("C(CC)=O"), {"pdb": binder_set}, library, census)
    assert result_no["sets"]["pdb"]["containment"]["n_total"] == 0


def test_mmp_fixture(library, census):
    """Toluene -> ethylbenzene single-cut matched pair with a stable citation
    chain and the F3 non-structural hit shape: no shared context, no query-side
    variable SMILES — identity lives in the deterministic ``transform_hash``."""

    binder_set = BinderSet(
        name="chembl",
        compounds=(
            _binder(
                "CMPD-ETHYLBENZENE",
                "CCc1ccccc1",
                (("ledger-1", "O15164:899-1006"), ("ledger-0", "O15164:899-1006")),
                evidence_type="direct_measurement",
            ),
        ),
    )
    result = match_query(_query("Cc1ccccc1"), {"chembl": binder_set}, library, census)
    mmp = result["sets"]["chembl"]["mmp"]
    assert mmp["n_total"] == 1
    assert mmp["n_pairs_considered"] == 1  # pre-cap pair count (F5 measurability)
    hit = next(h for h in mmp["hits"] if h["binder_compound_id"] == "CMPD-ETHYLBENZENE")
    # F3: exactly the non-structural shape — no ``core``/``transform``/
    # ``query_variable``; the transform is identified only by hash + HA counts.
    assert set(hit) == {
        "binder_compound_id",
        "transform_hash",
        "query_variable_heavy_atoms",
        "binder_variable",
        "binder_variable_heavy_atoms",
        "associations",
    }
    assert len(hit["transform_hash"]) == 16
    assert all(c in "0123456789abcdef" for c in hit["transform_hash"])
    # methyl -> ethyl: the PUBLIC binder-side fragment may keep its structure
    assert hit["query_variable_heavy_atoms"] == 1
    assert hit["binder_variable"] == "CC[*:1]"  # RDKit-canonical form
    assert hit["binder_variable_heavy_atoms"] == 2
    # deterministic: the same inputs reproduce hash and rows exactly
    again = match_query(_query("Cc1ccccc1"), {"chembl": binder_set}, library, census)
    assert again["sets"]["chembl"]["mmp"] == mmp
    # stable content-key refs cited, domain-group placeholder threaded,
    # sorted + deduped by (evidence_type, provenance_kind, provenance_ref)
    assert hit["associations"] == [
        {
            "target_domain_id": "O15164:899-1006",
            "domain_group": "ungrouped",
            "evidence_refs": [
                {
                    "evidence_type": "direct_measurement",
                    "provenance_kind": "chembl",
                    "provenance_ref": "ledger-0",
                    "compound_id": "CMPD-ETHYLBENZENE",
                    "target_domain_id": "O15164:899-1006",
                },
                {
                    "evidence_type": "direct_measurement",
                    "provenance_kind": "chembl",
                    "provenance_ref": "ledger-1",
                    "compound_id": "CMPD-ETHYLBENZENE",
                    "target_domain_id": "O15164:899-1006",
                },
            ],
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
    # F6: NN never gates — containment and MMP are BOTH empty for this query and
    # the NN row still carries real, positive similarity NUMBERS.
    assert result["sets"]["chembl"]["containment"]["n_total"] == 0
    assert result["sets"]["chembl"]["mmp"]["n_total"] == 0
    assert any(entry["tanimoto"] > 0.0 for entry in nn)


def test_mmp_fragment_vs_drug_recall_and_parameterised_delta(library, census):
    """F2: fragment-scale queries MUST pair with drug-scale binders — the MMP
    variable-swap cap is RELATIVE to the query and parameterised, with no
    absolute binder-side cap silently discarding elaborations."""

    # 3-picoline query (7 heavy atoms): fragment-scale.
    query = _query("Cc1ccncc1")
    # small elaboration: ethyl-pyridine (binder variable 2 heavy; delta 1).
    ethyl = _binder(
        "CMPD-ETHYL-PYR", "CCc1ccncc1", (), evidence_type="direct_measurement"
    )
    # drug-scale elaboration: Ar-CH2-CONHPh (binder variable 10 heavy; delta 9).
    elaborated = _binder(
        "CMPD-DRUG-LIKE",
        "O=C(Nc1ccccc1)Cc1ccncc1",
        (("ref-1", "O15164:899-1006"),),
        evidence_type="direct_measurement",
    )
    binder_set = BinderSet(name="chembl", compounds=(ethyl, elaborated))

    default = match_query(query, {"chembl": binder_set}, library, census)
    mmp = default["sets"]["chembl"]["mmp"]
    # default cap = the query's own heavy count (7): delta-1 recalled, delta-9
    # NOT (an ABSOLUTE <=13-HA binder-side cap would be a bug here only by
    # accident of this fixture — the relative rule is what scales).
    assert {h["binder_compound_id"] for h in mmp["hits"]} == {"CMPD-ETHYL-PYR"}
    # pre-cap considered count records the ruled-out pair (F5 measurability)...
    assert mmp["n_pairs_considered"] == 2

    widened = match_query(
        query, {"chembl": binder_set}, library, census, mmp_max_delta_heavy_atoms=16
    )
    wide = widened["sets"]["chembl"]["mmp"]
    # ...and widening the parameterised cap recalls the drug-scale pair.
    assert {h["binder_compound_id"] for h in wide["hits"]} == {
        "CMPD-ETHYL-PYR",
        "CMPD-DRUG-LIKE",
    }
    # considered is cap-independent; only the emission gate moves (no explosion:
    # emitted hits never exceed the considered pairs, and the list stays capped).
    assert wide["n_pairs_considered"] == mmp["n_pairs_considered"] == 2
    assert wide["n_total"] == 2 <= wide["n_pairs_considered"]
    drug_hit = next(h for h in wide["hits"] if h["binder_compound_id"] == "CMPD-DRUG-LIKE")
    assert drug_hit["query_variable_heavy_atoms"] == 1
    assert drug_hit["binder_variable_heavy_atoms"] == 10
    assert "core" not in drug_hit and "transform" not in drug_hit
    assert "query_variable" not in drug_hit


def test_evidence_missing_marker_on_no_evidence_binder_hits(library, census):
    """F8: a binder whose ledger evidence never landed still matches — flagged
    explicitly instead of emitting a bare ``associations: []``."""

    binder_set = BinderSet(
        name="pdb",
        compounds=(_binder("CMPD-ORPHAN", "CC(=O)c1ccc(Br)nc1"),),  # evidence=()
    )
    result = match_query(_query("c1ccncc1"), {"pdb": binder_set}, library, census)
    containment = result["sets"]["pdb"]["containment"]
    assert containment["n_total"] == 1
    hit = containment["hits"][0]
    assert hit["binder_compound_id"] == "CMPD-ORPHAN"
    assert hit["associations"] == []
    assert hit["evidence_missing"] is True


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
    assert result["library_version"] == library.version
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
