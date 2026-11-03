"""Matching engine: substructure / MMP / nearest-neighbour against the binder sets
(design decisions 3 and 4; spec: "Substructure and matched-pair analysis, not
scaffold identity").

Everything runs on the chemistry-curation canonical tautomers
(``standardise_structure(...).parent_mol``); the engine consumes caller-provided
:class:`BinderSet` objects so the same pure code paths serve the committed-store
census universes, the ledger-backed pipeline (task 5), and tiny synthetic fixtures
in tests.

Per query the engine computes:

- *motifs* — library motif SMARTS contained in the query, each reported WITH its
  prevalence refs from the census (spec: a common motif must not be mistaken for a
  specific one);
- *containment* — query ⊆ binder (RDKit ``HasSubstructMatch``,
  chirality-insensitive); each hit cites the binder compound id and, per target
  domain of its evidence, the ledger row ids (the citation chain change 8 renders),
  with ``domain_group="ungrouped"`` threaded (design decision 6);
- *matched molecular pairs* — rdMMPA single-cut fragmentation; recorded with the
  transform + the binder's ledger rows;
- *nearest neighbours* — Morgan FP (radius 2, 2048 bits) Tanimoto top-k NUMBERS
  with binder identity; never a gate, never a tier input;
- *scaffold record* — generic Murcko scaffold identity; for queries < 300 Da it is
  recorded as ``{"scaffold_match": ..., "informative": false,
  "reason": "trivial_scaffold_sub_300Da"}`` and is NOT an evidence-facing field
  (normative anchor b).

Hit lists are sorted deterministically and capped (:data:`MAX_HITS_PER_SET`) with
``n_total`` + ``truncated`` recorded, so artefacts stay bounded and byte-identical
on re-run.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping

from rdkit import Chem, DataStructs
from rdkit.Chem import rdMMPA
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from rdkit.Chem.rdMolDescriptors import CalcExactMolWt

from bromodomain_triage.chemotypes.census import prevalence_table
from bromodomain_triage.chemotypes.library import Library

#: Sub-300-Da scaffold identity is trivially shared at fragment size and MUST NOT
#: feed any evidence-facing field (normative anchor b).
TRIVIAL_SCAFFOLD_MW = 300.0
TRIVIAL_SCAFFOLD_REASON = "trivial_scaffold_sub_300Da"

#: Group placeholder seam for pocket-homology-transfer (design decision 6).
DOMAIN_GROUP_PLACEHOLDER = "ungrouped"

#: Deterministic cap on long hit lists (artefact size bound; n_total always kept).
MAX_HITS_PER_SET = 100

DEFAULT_TOP_K = 5


@dataclass(frozen=True)
class BinderEvidence:
    """One evidence row backing a binder compound: a local ledger row id keyed on
    the target domain the evidence was mined on."""

    ledger_row_id: str
    target_domain_id: str


@dataclass(frozen=True)
class BinderCompound:
    """A distinct standardised binder compound plus its ledger citation chain."""

    compound_id: str
    mol: Chem.Mol = field(compare=False, repr=False)
    evidence: tuple[BinderEvidence, ...] = ()


@dataclass
class BinderSet:
    """One binder universe (``pdb`` / ``chembl``) with lazily built match indices."""

    name: str
    compounds: tuple[BinderCompound, ...]
    _mmp_index: dict[str, list[tuple[str, int]]] | None = field(default=None, repr=False)
    _fps: list | None = field(default=None, repr=False)
    _generic_scaffolds: dict[str, int] | None = field(default=None, repr=False)


_FP_GENERATOR = GetMorganGenerator(radius=2, fpSize=2048)


def _morgan_fp(mol: Chem.Mol):
    return _FP_GENERATOR.GetFingerprint(mol)


def generic_murcko_scaffold_smiles(mol: Chem.Mol) -> str:
    """Generic (all-carbon) Murcko scaffold SMILES of a mol."""

    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    generic = MurckoScaffold.MakeScaffoldGeneric(scaffold)
    return Chem.MolToSmiles(generic)


def _heavy_atoms(fragment_smiles: str) -> int:
    """Heavy (non-dummy) atom count of an rdMMPA fragment SMILES."""

    mol = Chem.MolFromSmiles(fragment_smiles)
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() > 0)


#: Hussain–Rea variable-size cap: transforms replacing more than 13 heavy atoms
#: are not classical MMPs and swamp the transform space with noise.
MMP_MAX_VARIABLE_HEAVY_ATOMS = 13


def _fragment_pairs(mol: Chem.Mol) -> list[tuple[str, str, int]]:
    """rdMMPA single-cut (context, variable, context-heavy-atoms) triples for MMP
    matching.

    A pair is kept only when the context carries at least as many heavy atoms as
    the variable (the classic matched-molecular-pair transform — otherwise
    1–2-atom "contexts" pair every molecule with everything and the list is pure
    noise) and the variable respects the Hussain–Rea size cap.
    """

    heavy_cache: dict[str, int] = {}

    def heavy(fragment_smiles: str) -> int:
        if fragment_smiles not in heavy_cache:
            heavy_cache[fragment_smiles] = _heavy_atoms(fragment_smiles)
        return heavy_cache[fragment_smiles]

    triples: list[tuple[str, str, int]] = []

    def add(context: str, variable: str) -> None:
        context_heavy, variable_heavy = heavy(context), heavy(variable)
        if variable_heavy > MMP_MAX_VARIABLE_HEAVY_ATOMS:
            return
        if context_heavy >= variable_heavy:
            triples.append((context, variable, context_heavy))

    for fragments in rdMMPA.FragmentMol(mol, maxCuts=1, resultsAsMols=False):
        core, chains = fragments[0], fragments[1]
        if core:
            for variable in chains.split("."):
                add(core, variable)
        else:
            # molecule with a single cuttable bond: rdMMPA packs both halves
            # into the chain string (empty core) — context is the larger half.
            halves = chains.split(".")
            if len(halves) != 2:
                continue
            # add() keeps only context-major directions; equal halves keep both.
            first, second = halves
            add(first, second)
            add(second, first)
    return triples


def _ensure_mmp_index(binder_set: BinderSet) -> dict[str, list[tuple[str, int]]]:
    if binder_set._mmp_index is None:
        index: dict[str, list[tuple[str, int]]] = {}
        for idx, binder in enumerate(binder_set.compounds):
            for context, variable, _core_heavy in _fragment_pairs(binder.mol):
                index.setdefault(context, []).append((variable, idx))
        binder_set._mmp_index = index
    return binder_set._mmp_index


def _ensure_fps(binder_set: BinderSet) -> list:
    if binder_set._fps is None:
        binder_set._fps = [_morgan_fp(b.mol) for b in binder_set.compounds]
    return binder_set._fps


def _ensure_scaffolds(binder_set: BinderSet) -> dict[str, int]:
    if binder_set._generic_scaffolds is None:
        table: dict[str, int] = {}
        for binder in binder_set.compounds:
            scaffold = generic_murcko_scaffold_smiles(binder.mol)
            table[scaffold] = table.get(scaffold, 0) + 1
        binder_set._generic_scaffolds = table
    return binder_set._generic_scaffolds


def _evidence_associations(binder: BinderCompound) -> list[dict]:
    """Group a binder's ledger rows by target domain, threading the group seam."""

    by_domain: dict[str, list[str]] = {}
    for ev in binder.evidence:
        by_domain.setdefault(ev.target_domain_id, []).append(ev.ledger_row_id)
    return [
        {
            "target_domain_id": domain,
            "domain_group": DOMAIN_GROUP_PLACEHOLDER,
            "ledger_row_ids": sorted(set(by_domain[domain])),
        }
        for domain in sorted(by_domain)
    ]


def _containment_hits(query_mol: Chem.Mol, binder_set: BinderSet) -> dict:
    hits = []
    for binder in binder_set.compounds:
        if binder.mol.HasSubstructMatch(query_mol):
            hits.append(
                {
                    "binder_compound_id": binder.compound_id,
                    "associations": _evidence_associations(binder),
                }
            )
    hits.sort(key=lambda h: h["binder_compound_id"])
    return {
        "n_total": len(hits),
        "truncated": len(hits) > MAX_HITS_PER_SET,
        "hits": hits[:MAX_HITS_PER_SET],
    }


def _mmp_hits(query_mol: Chem.Mol, binder_set: BinderSet) -> dict:
    index = _ensure_mmp_index(binder_set)
    hits = []
    seen: set[tuple[str, str, str]] = set()
    query_heavy = query_mol.GetNumHeavyAtoms()
    for context, query_variable, core_heavy in _fragment_pairs(query_mol):
        # the shared context must carry the majority of the query: fragment-scale
        # MMPs are only meaningful when the pair agrees on most of the query.
        if 2 * core_heavy < query_heavy:
            continue
        for binder_variable, idx in index.get(context, []):
            if binder_variable == query_variable:
                continue
            binder = binder_set.compounds[idx]
            key = (binder.compound_id, query_variable, binder_variable)
            if key in seen:
                continue
            seen.add(key)
            hits.append(
                {
                    "binder_compound_id": binder.compound_id,
                    "core": context,
                    "transform": f"{query_variable}>>{binder_variable}",
                    "associations": _evidence_associations(binder),
                }
            )
    hits.sort(key=lambda h: (h["binder_compound_id"], h["transform"]))
    return {
        "n_total": len(hits),
        "truncated": len(hits) > MAX_HITS_PER_SET,
        "hits": hits[:MAX_HITS_PER_SET],
    }


def _nearest_neighbours(query_mol: Chem.Mol, binder_set: BinderSet, top_k: int) -> list[dict]:
    fps = _ensure_fps(binder_set)
    query_fp = _morgan_fp(query_mol)
    scored = [
        (DataStructs.TanimotoSimilarity(query_fp, fp), binder.compound_id)
        for binder, fp in zip(binder_set.compounds, fps)
    ]
    scored.sort(key=lambda item: (-item[0], item[1]))
    return [
        {"binder_compound_id": compound_id, "tanimoto": round(tanimoto, 6)}
        for tanimoto, compound_id in scored[:top_k]
    ]


def _scaffold_record(query_mol: Chem.Mol, binder_set: BinderSet) -> dict:
    """Generic Murcko scaffold record with the sub-300-Da suppression rule."""

    query_scaffold = generic_murcko_scaffold_smiles(query_mol)
    scaffold_counts = _ensure_scaffolds(binder_set)
    n_matching = scaffold_counts.get(query_scaffold, 0)
    scaffold_match = n_matching > 0
    if CalcExactMolWt(query_mol) < TRIVIAL_SCAFFOLD_MW:
        return {
            "scaffold_match": scaffold_match,
            "informative": False,
            "reason": TRIVIAL_SCAFFOLD_REASON,
            "n_binder_scaffold_matches": n_matching,
        }
    return {
        "scaffold_match": scaffold_match,
        "informative": True,
        "reason": None,
        "n_binder_scaffold_matches": n_matching,
    }


def match_query(
    query_mol: Chem.Mol,
    binder_sets: Mapping[str, BinderSet],
    library: Library,
    census: Mapping[str, object],
    top_k: int = DEFAULT_TOP_K,
) -> dict:
    """Match one standardised query mol against all binder sets.

    Returns a JSON-serialisable match document (design decision 5 fields); the
    caller adds the query ``compound_id`` and writes the artefact. Chirality is
    ignored in all substructure matching (design decision 4).
    """

    prevalence = prevalence_table(census)
    motifs = []
    for motif in library.motifs:
        pattern = Chem.MolFromSmarts(motif.smarts)
        if query_mol.HasSubstructMatch(pattern):
            motifs.append(
                {
                    "motif_id": motif.id,
                    "prevalence": prevalence[motif.id],
                }
            )

    sets_document: dict[str, dict] = {}
    for name in sorted(binder_sets):
        binder_set = binder_sets[name]
        sets_document[name] = {
            "containment": _containment_hits(query_mol, binder_set),
            "mmp": _mmp_hits(query_mol, binder_set),
            "nearest_neighbours": _nearest_neighbours(query_mol, binder_set, top_k),
            "scaffold": _scaffold_record(query_mol, binder_set),
        }

    return {
        "library_version": library.version,
        "census_fingerprint": census.get("fingerprint"),
        "motifs": motifs,
        "sets": sets_document,
    }
