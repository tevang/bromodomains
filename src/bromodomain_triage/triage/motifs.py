"""Specificity suppression and dossier-lexicon display of matched motifs.

Library identifiers and prevalence records are unchanged by this presentation
step. Suppression is structural, not a hard-coded priority list: a match is
folded into another match only when its complete query-atom set is a strict
subset of the more specific motif's atom set (design decision 10).
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from rdkit import Chem

from bromodomain_triage.chemotypes.library import Library

DISPLAY_NAMES: Mapping[str, str] = {
    "n-methyl-amide": "N-methyl/NH amide (acetyl-lysine mimic)",
    "thiadiazole-amide": "thiazole/thiadiazole amide",
    "aryl-sulfonamide": "aryl sulfonamide",
}


@dataclass(frozen=True)
class DisplayMotif:
    motif_id: str
    display_name: str
    prevalence: Mapping[str, object]


def suppress_motif_matches(
    matches: Iterable[Mapping[str, object]],
    query_mol: Chem.Mol,
    library: Library,
) -> list[Mapping[str, object]]:
    """Remove only motif matches strictly subsumed on the same query atoms."""

    retained = list(matches)
    by_id = library.by_id
    atom_sets: dict[str, list[frozenset[int]]] = {}
    for match in retained:
        motif_id = str(match["motif_id"])
        try:
            motif = by_id[motif_id]
        except KeyError as exc:
            raise ValueError(f"match cites unknown motif id {motif_id!r}") from exc
        pattern = Chem.MolFromSmarts(motif.smarts)
        atom_sets[motif_id] = [
            frozenset(atoms)
            for atoms in query_mol.GetSubstructMatches(pattern, uniquify=False, useChirality=False)
        ]
        if not atom_sets[motif_id]:
            raise ValueError(f"committed match motif {motif_id!r} no longer matches its query")

    output: list[Mapping[str, object]] = []
    for match in retained:
        motif_id = str(match["motif_id"])
        own_sets = atom_sets[motif_id]
        suppressed = any(
            other_id != motif_id
            and any(
                len(own) < len(other) and own < other
                for own in own_sets
                for other in other_sets
            )
            for other_id, other_sets in atom_sets.items()
        )
        if not suppressed:
            output.append(match)
    return output


def display_motifs(
    matches: Iterable[Mapping[str, object]],
    query_mol: Chem.Mol,
    library: Library,
) -> list[DisplayMotif]:
    """Return most-specific matches in fixture vocabulary and library order."""

    return [
        DisplayMotif(
            motif_id=str(match["motif_id"]),
            display_name=DISPLAY_NAMES.get(str(match["motif_id"]), str(match["motif_id"])),
            prevalence=match["prevalence"],
        )
        for match in suppress_motif_matches(matches, query_mol, library)
    ]


def motif_cell(display: Iterable[DisplayMotif]) -> str:
    names = [motif.display_name for motif in display]
    return "; ".join(names) if names else "none"


__all__ = [
    "DISPLAY_NAMES",
    "DisplayMotif",
    "display_motifs",
    "motif_cell",
    "suppress_motif_matches",
]
