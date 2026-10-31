"""Unit tests for the pure standardisation pipeline and stereo accounting.

Tasks 2.1/2.2/2.3: salt vs free base vs protonation variants and
alternative tautomers collapse to one parent + InChIKey; stereo counting
is correct on fixtures with known centres (tetrahedral and E/Z double
bonds); invalid SMILES is rejected with a clear error naming the input.
Everything here is offline and pure (no registry).
"""

from __future__ import annotations

import pytest
from rdkit import Chem

from bromodomain_triage.chemistry import (
    INCHIKEY_RE,
    StandardisationError,
    standardise_structure,
    stereo_counts,
)

# 1-methylpiperazine parent: verified InChIKey on RDKit 2026.9.x.
_METHYLPIPERAZINE_INCHIKEY = "PVOAHINGSUIXLS-UHFFFAOYSA-N"


class TestStandardisationCollapsesVariants:
    @pytest.mark.parametrize(
        "source_form",
        [
            "CN1CCNCC1",  # free base
            "CN1CCNCC1.Cl",  # hydrochloride salt (dot-disconnected HCl)
            "C[NH+]1CCNCC1.[Cl-]",  # protonated + chloride counterion
        ],
    )
    def test_salt_and_protonation_variants_collapse(self, source_form):
        result = standardise_structure(source_form)
        assert result.inchikey == _METHYLPIPERAZINE_INCHIKEY
        assert result.parent_smiles == "CN1CCNCC1"

    def test_alternative_tautomers_collapse(self):
        enol = standardise_structure("Oc1ccccn1")  # 2-pyridinol
        keto = standardise_structure("O=c1cccc[nH]1")  # 2-pyridone
        assert enol.inchikey == keto.inchikey
        assert enol.parent_smiles == keto.parent_smiles

    def test_keto_enol_pair_collapses(self):
        keto = standardise_structure("CC(=O)c1ccccc1")
        enol = standardise_structure("C=C(O)c1ccccc1")
        assert keto.inchikey == enol.inchikey

    def test_result_shape(self):
        result = standardise_structure("CN1CCNCC1.Cl")
        assert isinstance(result.parent_mol, Chem.Mol)
        assert result.parent_mol.GetNumAtoms() > 0
        assert INCHIKEY_RE.match(result.inchikey)
        # RDKit default InChIKey: 27 chars with two hyphens.
        assert len(result.inchikey) == 27

    def test_stereochemistry_preserved_on_parent(self):
        # An assigned stereocentre that survives must remain in the parent
        # SMILES and hence in the stereo-bearing InChIKey layer.
        levo = standardise_structure("C[C@H](O)CC")
        dextro = standardise_structure("C[C@@H](O)CC")
        assert "@" in levo.parent_smiles
        assert levo.inchikey != dextro.inchikey

    def test_molblock_input(self):
        mol = Chem.MolFromSmiles("CN1CCNCC1")
        molblock = Chem.MolToMolBlock(mol)
        result = standardise_structure(molblock)
        assert result.inchikey == _METHYLPIPERAZINE_INCHIKEY


class TestStereoCounts:
    @pytest.mark.parametrize(
        "smiles, assigned, unassigned",
        [
            ("C[C@H](O)CC", 1, 0),  # one assigned tetrahedral centre
            ("C[C@@H](O)CC", 1, 0),
            ("CC(O)CC", 0, 1),  # potential-but-unassigned centre (2-butanol)
            ("C/C=C/C", 1, 0),  # assigned E double bond
            ("C/C=C\\C", 1, 0),  # assigned Z double bond
            ("CC=CC", 0, 1),  # potential-but-unassigned double bond
            ("F/C=C/[C@@H](C)Cl", 2, 0),  # one E/Z + one tetrahedral
            ("c1ccccc1", 0, 0),
            ("NCC(=O)O", 0, 0),  # glycine: no centres
            ("C=CCC", 0, 0),  # terminal alkene: not stereogenic
        ],
    )
    def test_counts_on_known_fixtures(self, smiles, assigned, unassigned):
        counts = stereo_counts(Chem.MolFromSmiles(smiles))
        assert counts.assigned == assigned
        assert counts.unassigned == unassigned

    def test_does_not_mutate_input_mol(self):
        mol = Chem.MolFromSmiles("CC=CC")
        before = Chem.MolToSmiles(mol)
        stereo_counts(mol)
        assert Chem.MolToSmiles(mol) == before
        assert all(
            bond.GetStereo() == before_stereo
            for bond, before_stereo in zip(
                mol.GetBonds(),
                [Chem.BondStereo.STEREONONE] * mol.GetNumBonds(), strict=True,
            )
        )


class TestTautomerBondStereo:
    """Review finding F2 fixtures, one per side.

    RDKit's setTautomerStereoAndIsoHs cumulatively marks every bond touched
    during enumeration (d_modifiedBonds) and, with the default
    removeBondStereo=True, clears stereo on a modified bond even when it is
    still double in the canonical tautomer.
    """

    def test_surviving_ez_bond_keeps_assigned_stereo(self):
        # (E)-pent-3-en-2-one: a reachable enol tautomer flips the alpha,beta
        # C=C along the path, so the bond is in d_modifiedBonds; but the
        # canonical tautomer is the keto form with the same double bond
        # still double and E/Z-preservable. Verified on RDKit 2026.9.1:
        # default enumerator returns achiral "CC=CC(C)=O" (stereo dropped);
        # SetRemoveBondStereo(False) returns the stereo SMILES below.
        result = standardise_structure("C/C=C/C(C)=O")
        assert result.parent_smiles == "C/C=C/C(C)=O"
        assert stereo_counts(result.parent_mol).assigned == 1

    def test_consumed_ez_bond_still_drops_the_count(self):
        # (E)-prop-1-en-1-ol: the canonical tautomer is propanal — the
        # stereo-bearing C=C is genuinely consumed under BOTH settings, so
        # the assigned count drops to zero and the registry guard fails
        # closed (counterpart registry test lives in
        # tests/test_chemistry_registry.py).
        result = standardise_structure("C/C=C/O")
        assert "/" not in result.parent_smiles
        counts = stereo_counts(result.parent_mol)
        assert counts.assigned == 0


class TestInvalidInput:
    def test_invalid_smiles_rejected_naming_input(self):
        with pytest.raises(StandardisationError, match=r"not_a_smiles"):
            standardise_structure("not_a_smiles(##")

    def test_empty_input_rejected(self):
        with pytest.raises(StandardisationError, match="empty"):
            standardise_structure("   ")
