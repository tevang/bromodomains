"""Pure structure standardisation and stereochemistry accounting.

Implements design decisions #1, #2 and #4 of ``add-chemistry-curation``.
Everything in this module is pure (no I/O, no global state), so it is
separately testable; the registry store is the only consumer of these
functions.

Standardisation pipeline (design decision #1), in fixed order:

1. ``rdMolStandardize.Cleanup`` — metal disconnect / normalisation;
2. ``LargestFragmentChooser().choose`` — salt stripping by keeping the
   largest organic fragment (largest fragment BEFORE neutralisation and
   tautomerisation, the conventional datamol order);
3. ``Uncharger().uncharge`` — charge neutralisation;
4. ``TautomerEnumerator().Canonicalize`` — canonical tautomer.

Parameter deviation recorded per decision #1's note that the operation list
is not a config prescription: on RDKit 2026.9.x the tautomer enumerator's
default ``removeSp3Stereo=True`` strips *every* sp3 stereocentre during
canonicalisation (verified: L-alanine standardises to achiral
``CC(N)C(=O)O``), which would make practically every chiral fragment
unregistrable. The enumerator is therefore configured with
``SetRemoveSp3Stereo(False)`` so stereochemistry survives whenever it is
still chemically meaningful on the canonical tautomer; genuine losses (e.g.
an sp3 centre consumed by enolisation, as in 3-methylpentane-2,4-dione)
still occur and are caught fail-closed by the stereo guard in
``store.curate``. The named operation ``TautomerEnumerator().Canonicalize``
and the pipeline order are exactly as specified.

Compound identity is the RDKit default InChIKey of the standardised parent
(decision #2): stereoisomers are distinct compounds, while salt, tautomer
and protonation variants collapse to one id.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from .errors import StandardisationError

#: InChIKey fixed format: 14-char molecular-skeleton hash, hyphen, 10-char
#: stereo/protonation hash, hyphen, single flag letter (27 chars total).
#: Same convention as the ledger's write-path check; kept here so the
#: registry can assert its own generated ids without an RDKit round-trip
#: downstream and without coupling this package to the ledger's validation.
INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")


@dataclass(frozen=True)
class StandardisationResult:
    """Result of standardising one submitted source form."""

    parent_mol: Chem.Mol
    parent_smiles: str
    inchikey: str


@dataclass(frozen=True)
class StereoCounts:
    """Counts of stereocentres on one molecule (design decision #4).

    ``assigned``: tetrahedral atoms tagged CHI_TETRAHEDRAL_CW/CCW plus
    double bonds with assigned STEREOE/STEREOZ. ``unassigned``:
    potential-but-unassigned centres (atoms flagged ``_ChiralityPossible``
    by ``AssignStereochemistry``; double bonds ``FindPotentialStereoBonds``
    marks STEREOANY as cis/trans-capable but unassigned).
    """

    assigned: int
    unassigned: int


def _parse_structure(text: str) -> Chem.Mol:
    """Parse a source form as SMILES or MDL molblock.

    Detection is by content (molblocks contain ``M  END``); the other
    parser is tried as a fallback before failing. The text is parsed
    exactly as submitted — molblock headers are positional, so leading
    blank lines must NOT be stripped. Raises :class:`StandardisationError`
    naming the input on unparseable text.
    """
    stripped = text.strip()
    snippet = next(
        (line.strip() for line in stripped.splitlines() if line.strip()), ""
    )[:80]
    if not stripped:
        raise StandardisationError("empty structure input")
    mol = None
    if "M  END" in text:
        mol = Chem.MolFromMolBlock(text, sanitize=True)
        if mol is None:
            mol = Chem.MolFromSmiles(text, sanitize=True)
    else:
        mol = Chem.MolFromSmiles(text, sanitize=True)
        if mol is None:
            mol = Chem.MolFromMolBlock(text, sanitize=True)
    if mol is None:
        raise StandardisationError(
            f"cannot parse structure (neither SMILES nor molblock): {snippet!r}"
        )
    if mol.GetNumAtoms() == 0:
        raise StandardisationError(f"structure has no atoms: {snippet!r}")
    return mol


def standardise_structure(text: str) -> StandardisationResult:
    """Standardise one source form to the canonical parent (decision #1).

    Every structure entering the project passes through this pipeline
    exactly once: Cleanup → LargestFragmentChooser → Uncharger →
    TautomerEnumerator().Canonicalize. Returns the parent mol, its
    isomeric canonical SMILES, and the RDKit default InChIKey that serves
    as ``compound_id``. Pure: no registry interaction.
    """
    mol = _parse_structure(text)
    mol = rdMolStandardize.Cleanup(mol)
    mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
    mol = rdMolStandardize.Uncharger().uncharge(mol)
    # See module docstring: SetRemoveSp3Stereo(False) keeps sp3 stereo
    # whenever it survives tautomerisation chemically; genuine losses are
    # caught by the fail-closed stereo guard before anything is stored.
    tautomer_enumerator = rdMolStandardize.TautomerEnumerator()
    tautomer_enumerator.SetRemoveSp3Stereo(False)
    parent = tautomer_enumerator.Canonicalize(mol)
    parent_smiles = Chem.MolToSmiles(parent, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(parent)
    if not INCHIKEY_RE.match(inchikey):
        raise StandardisationError(
            f"standardised parent produced a malformed InChIKey {inchikey!r}"
        )
    return StandardisationResult(parent, parent_smiles, inchikey)


def stereo_counts(mol: Chem.Mol) -> StereoCounts:
    """Count assigned and unassigned stereocentres (decision #4).

    Pure and cheap: operates on a copy because
    ``FindPotentialStereoBonds`` marks cis/trans-capable double bonds on
    the molecule in place. ``cleanIt`` is deliberately NOT passed to
    ``AssignStereochemistry`` — it erases the ``_ChiralityPossible``
    markings that the unassigned count depends on.
    """
    m = Chem.Mol(mol)
    Chem.AssignStereochemistry(m, force=True, cleanIt=False)
    Chem.FindPotentialStereoBonds(m)
    assigned = 0
    unassigned = 0
    for atom in m.GetAtoms():
        tag = atom.GetChiralTag()
        if tag in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        ):
            assigned += 1
        elif atom.HasProp("_ChiralityPossible"):
            unassigned += 1
    for bond in m.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        stereo = bond.GetStereo()
        if stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            assigned += 1
        elif stereo == Chem.BondStereo.STEREOANY:
            unassigned += 1
    return StereoCounts(assigned=assigned, unassigned=unassigned)
