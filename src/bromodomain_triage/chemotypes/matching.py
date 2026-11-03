"""Matching engine: substructure / MMP / nearest-neighbour against the binder sets
(design decisions 3 and 4 as amended 2026-11-03; spec: "Substructure and
matched-pair analysis, not scaffold identity").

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
  domain of its evidence, STABLE ``evidence_refs``
  ``{evidence_type, provenance_kind, provenance_ref, compound_id,
  target_domain_id}`` that resolve in any fresh ledger replay (design decision 5
  as amended: never raw per-environment ledger uuids), with
  ``domain_group="ungrouped"`` threaded (design decision 6);
- *matched molecular pairs* — rdMMPA single-cut fragmentation (restriction set,
  design decision 4 as amended; Hussain–Rea-style MMPs):

  1. the shared context must carry at least half of the query's heavy atoms
     (``2 * context_heavy >= query_heavy``) — fragment-scale MMPs are only
     meaningful when the pair agrees on most of the query, otherwise 1–2-atom
     "contexts" pair every molecule with everything (the 2.5M-transform noise
     collapse during curation);
  2. the pair's variable-difference is capped relative to the query:
     ``abs(binder_variable_heavy - query_variable_heavy) <=
     mmp_max_delta_heavy_atoms`` (default: the query's own heavy-atom count, so
     fragment→drug elaborations up to the query's size pairing ARE recovered while
     wild large-side transforms stay bounded — no absolute ≤13-HA cap, which would
     discard exactly the fragment-vs-drug pairs the capability exists to find);

  each hit records the PUBLIC binder variable (SMILES of a binder fragment),
  both variable heavy-atom counts, and a ``transform_hash`` identifying the
  (context, query_variable, binder_variable) triple — the query-side context and
  variable are NEVER committed (query structures never reach the artefact,
  design decision 5); ``mmp.n_pairs_considered`` counts the context-matched
  pairs before the delta cap so the rule's tightness is measurable in the
  artefact;
- *nearest neighbours* — Morgan FP (radius 2, 2048 bits) Tanimoto top-k NUMBERS
  with binder identity; never a gate, never a tier input;
- *scaffold record* — generic Murcko scaffold identity; for queries < 300 Da it is
  recorded as ``{"scaffold_match": ..., "informative": false,
  "reason": "trivial_scaffold_sub_300Da"}`` and is NOT an evidence-facing field
  (normative anchor b).

A binder whose ledger evidence failed to write (uncuratable ligand) still yields
hits — flagged ``"evidence_missing": true`` on the hit (review finding F8).

Hit lists are sorted deterministically and capped (:data:`MAX_HITS_PER_SET`) with
``n_total`` + ``truncated`` recorded, so artefacts stay bounded and byte-identical
on re-run from the same stores.
"""

from __future__ import annotations

import hashlib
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

#: Hash width of the non-structural MMP transform identifier (design 5; F3).
TRANSFORM_HASH_WIDTH = 16


@dataclass(frozen=True)
class BinderEvidence:
    """One evidence row backing a binder compound, as a STABLE content key that
    resolves (via ledger query on these exact fields) in ANY fresh ledger replay
    — never the per-environment ledger uuid (design decision 5 as amended; F1)."""

    evidence_type: str
    provenance_kind: str
    provenance_ref: str
    compound_id: str
    target_domain_id: str

    def ref_dict(self) -> dict:
        return {
            "evidence_type": self.evidence_type,
            "provenance_kind": self.provenance_kind,
            "provenance_ref": self.provenance_ref,
            "compound_id": self.compound_id,
            "target_domain_id": self.target_domain_id,
        }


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
    _mmp_index: dict[str, list[tuple[str, int, int]]] | None = field(default=None, repr=False)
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


def _fragment_pairs(mol: Chem.Mol) -> list[tuple[str, str, int, int]]:
    """rdMMPA single-cut (context, variable, context-heavy, variable-heavy) tuples.

    No size filtering happens here: the caller applies the documented restriction
    set (query-side context-majority + pair delta cap) so the SAME index serves
    any query scale. Both fragment directions are kept.
    """

    heavy_cache: dict[str, int] = {}

    def heavy(fragment_smiles: str) -> int:
        if fragment_smiles not in heavy_cache:
            heavy_cache[fragment_smiles] = _heavy_atoms(fragment_smiles)
        return heavy_cache[fragment_smiles]

    out: list[tuple[str, str, int, int]] = []
    seen: set[tuple[str, str]] = set()

    def add(context: str, variable: str) -> None:
        if (context, variable) in seen:
            return
        seen.add((context, variable))
        out.append((context, variable, heavy(context), heavy(variable)))

    for fragments in rdMMPA.FragmentMol(mol, maxCuts=1, resultsAsMols=False):
        core, chains = fragments[0], fragments[1]
        if core:
            for variable in chains.split("."):
                add(core, variable)
        else:
            # molecule with a single cuttable bond: rdMMPA packs both halves
            # into the chain string (empty core) — register both directions.
            halves = chains.split(".")
            if len(halves) != 2:
                continue
            first, second = halves
            add(first, second)
            add(second, first)
    return out


def _ensure_mmp_index(binder_set: BinderSet) -> dict[str, list[tuple[str, int, int]]]:
    """context-SMILES -> [(variable-SMILES, variable-heavy-atoms, binder idx)]."""

    if binder_set._mmp_index is None:
        index: dict[str, list[tuple[str, int, int]]] = {}
        for idx, binder in enumerate(binder_set.compounds):
            for context, variable, _context_heavy, variable_heavy in _fragment_pairs(
                binder.mol
            ):
                index.setdefault(context, []).append((variable, variable_heavy, idx))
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
    """Group a binder's evidence refs by target domain, threading the group seam."""

    by_domain: dict[str, list[BinderEvidence]] = {}
    for ev in binder.evidence:
        by_domain.setdefault(ev.target_domain_id, []).append(ev)
    return [
        {
            "target_domain_id": domain,
            "domain_group": DOMAIN_GROUP_PLACEHOLDER,
            "evidence_refs": [
                ev.ref_dict()
                for ev in sorted(
                    set(by_domain[domain]),
                    key=lambda e: (e.evidence_type, e.provenance_kind, e.provenance_ref),
                )
            ],
        }
        for domain in sorted(by_domain)
    ]


def _hit_evidence_fields(binder: BinderCompound) -> dict:
    """Hit-level evidence tail: associations + the F8 missing-evidence marker."""

    fields: dict = {"associations": _evidence_associations(binder)}
    if not binder.evidence:
        fields["evidence_missing"] = True
    return fields


def _containment_hits(query_mol: Chem.Mol, binder_set: BinderSet) -> dict:
    hits = []
    for binder in binder_set.compounds:
        if binder.mol.HasSubstructMatch(query_mol):
            hits.append(
                {"binder_compound_id": binder.compound_id, **_hit_evidence_fields(binder)}
            )
    hits.sort(key=lambda h: h["binder_compound_id"])
    return {
        "n_total": len(hits),
        "truncated": len(hits) > MAX_HITS_PER_SET,
        "hits": hits[:MAX_HITS_PER_SET],
    }


def _transform_hash(context: str, query_variable: str, binder_variable: str) -> str:
    """Non-structural identifier of the (context, query->binder) transform (F3)."""

    payload = f"{context}>>{query_variable}>>{binder_variable}"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:TRANSFORM_HASH_WIDTH]


def _mmp_hits(
    query_mol: Chem.Mol, binder_set: BinderSet, max_delta: int
) -> dict:
    index = _ensure_mmp_index(binder_set)
    hits = []
    seen: set[tuple[str, str, str]] = set()
    n_pairs_considered = 0
    query_heavy = query_mol.GetNumHeavyAtoms()
    for context, query_variable, context_heavy, query_variable_heavy in _fragment_pairs(
        query_mol
    ):
        # restriction 1: the shared context must carry the majority of the query.
        if 2 * context_heavy < query_heavy:
            continue
        for binder_variable, binder_variable_heavy, idx in index.get(context, []):
            if binder_variable == query_variable:
                continue
            n_pairs_considered += 1
            # restriction 2: the variable swap is bounded RELATIVE to the query.
            if abs(binder_variable_heavy - query_variable_heavy) > max_delta:
                continue
            binder = binder_set.compounds[idx]
            key = (binder.compound_id, query_variable, binder_variable)
            if key in seen:
                continue
            seen.add(key)
            hits.append(
                {
                    "binder_compound_id": binder.compound_id,
                    # query-side fragments are NEVER committed (design 5; F3):
                    "transform_hash": _transform_hash(
                        context, query_variable, binder_variable
                    ),
                    "query_variable_heavy_atoms": query_variable_heavy,
                    # the binder side is public data and may retain structure:
                    "binder_variable": binder_variable,
                    "binder_variable_heavy_atoms": binder_variable_heavy,
                    **_hit_evidence_fields(binder),
                }
            )
    hits.sort(key=lambda h: (h["binder_compound_id"], h["transform_hash"]))
    return {
        "n_total": len(hits),
        "n_pairs_considered": n_pairs_considered,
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
    mmp_max_delta_heavy_atoms: int | None = None,
) -> dict:
    """Match one standardised query mol against all binder sets.

    Returns a JSON-serialisable match document (design decision 5 fields); the
    caller adds the query ``compound_id`` and writes the artefact. Chirality is
    ignored in all substructure matching (design decision 4).

    ``mmp_max_delta_heavy_atoms`` bounds the MMP variable swap relative to the
    query (default: the query's own heavy-atom count; see the module docstring's
    restriction set).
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

    query_heavy = query_mol.GetNumHeavyAtoms()
    max_delta = mmp_max_delta_heavy_atoms if mmp_max_delta_heavy_atoms is not None else query_heavy

    sets_document: dict[str, dict] = {}
    for name in sorted(binder_sets):
        binder_set = binder_sets[name]
        sets_document[name] = {
            "containment": _containment_hits(query_mol, binder_set),
            "mmp": _mmp_hits(query_mol, binder_set, max_delta),
            "nearest_neighbours": _nearest_neighbours(query_mol, binder_set, top_k),
            "scaffold": _scaffold_record(query_mol, binder_set),
        }

    return {
        "library_version": library.version,
        "census_fingerprint": census.get("fingerprint"),
        "motifs": motifs,
        "sets": sets_document,
    }
