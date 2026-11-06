"""Evaluator-order A→B→C→D with same-set containment/proximity gating."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import json

T_PROXIMITY = 0.35
TIER_ORDER = {"A": 0, "B": 1, "C": 2, "D": 3}
TIER_LABELS = {
    "A": "A: direct structural evidence on a bromodomain",
    "B": "B: substructure/near-neighbour in known bromodomain binders",
    "C": "C: carries a recognised KAc-mimetic motif only",
    "D": "D: no public bromodomain evidence found",
}


class CitationError(ValueError):
    """A tier or other report claim lacks its required resolvable citation."""


def unique_refs(refs) -> tuple[dict, ...]:
    """Stable content-key de-duplication without environment ledger UUIDs."""

    by_key: dict[str, dict] = {}
    for ref in refs:
        copied = dict(ref)
        by_key.setdefault(json.dumps(copied, sort_keys=True), copied)
    return tuple(by_key[key] for key in sorted(by_key))


def nearest_neighbours(match_row: Mapping[str, object], binder_set: str) -> list[Mapping]:
    """Return a deterministic NN order without mutating the committed match row."""

    try:
        neighbours = list(match_row["sets"][binder_set]["nearest_neighbours"])
        return sorted(
            neighbours,
            key=lambda neighbour: (
                -float(neighbour["tanimoto"]),
                str(neighbour["binder_compound_id"]),
            ),
        )
    except (KeyError, TypeError) as exc:
        raise ValueError(f"match row lacks {binder_set} nearest-neighbour evidence") from exc


def nearest_tanimoto(match_row: Mapping[str, object], binder_set: str) -> float:
    neighbours = nearest_neighbours(match_row, binder_set)
    return 0.0 if not neighbours else float(neighbours[0]["tanimoto"])


def containment_count(match_row: Mapping[str, object], binder_set: str) -> int:
    try:
        return int(match_row["sets"][binder_set]["containment"]["n_total"])
    except (KeyError, TypeError) as exc:
        raise ValueError(f"match row lacks {binder_set} containment evidence") from exc


def mmp_count(match_row: Mapping[str, object], binder_set: str) -> int:
    """MMP totals are exposed for context only and never inspected by tiering."""

    return int(match_row["sets"][binder_set]["mmp"]["n_total"])


def _refs_for_containment(match_row: Mapping[str, object], binder_set: str) -> tuple[dict, ...]:
    hits = match_row["sets"][binder_set]["containment"]["hits"]
    refs = [
        ref
        for hit in hits
        for association in hit.get("associations", [])
        for ref in association.get("evidence_refs", [])
    ]
    if not refs:
        raise CitationError(
            f"{binder_set} containment supports tier B but has no ledger evidence_refs"
        )
    return unique_refs(refs)


@dataclass(frozen=True)
class TierDecision:
    tier: str
    label: str
    rationale: str
    evidence_refs: tuple[dict, ...]
    qualifying_sets: tuple[str, ...]
    nn_tanimoto: Mapping[str, float]
    containment: Mapping[str, int]
    mmp_context: Mapping[str, int]

    @property
    def nn_score(self) -> float:
        return max(self.nn_tanimoto.values(), default=0.0)


def evaluate_tier(
    match_row: Mapping[str, object],
    *,
    motifs: Sequence[object] = (),
    direct_pose_refs: Sequence[Mapping[str, object]] = (),
    motif_evidence_refs: Mapping[str, Sequence[Mapping[str, object]]] | None = None,
    nearest_evidence_refs: Mapping[str, Mapping[str, Sequence[Mapping[str, object]]]] | None = None,
    screen_evidence_ref: Mapping[str, object] | None,
    allowed_sets: Sequence[str] = ("pdb", "chembl"),
    proximity: float = T_PROXIMITY,
) -> TierDecision:
    """Evaluate one hit without mutating evidence or consulting any network.

    ``allowed_sets`` performs the PDB-only ablation. Direct structural poses
    remain direct A evidence in that ablation; the ChEMBL binder set alone is
    removed from B consideration, while motif C and fallback D are unchanged.
    """

    if not allowed_sets or any(name not in {"pdb", "chembl"} for name in allowed_sets):
        raise ValueError("allowed_sets must be a non-empty subset of ('pdb', 'chembl')")
    if screen_evidence_ref is None:
        raise CitationError("every tier assignment requires the in-house screen citation")
    screen_ref = dict(screen_evidence_ref)
    direct = unique_refs(direct_pose_refs)
    motif_refs = motif_evidence_refs or {}
    nearest_refs = nearest_evidence_refs or {}
    nn = {name: nearest_tanimoto(match_row, name) for name in allowed_sets}
    containment = {name: containment_count(match_row, name) for name in allowed_sets}
    mmp = {name: mmp_count(match_row, name) for name in allowed_sets}

    if direct:
        return TierDecision(
            "A",
            TIER_LABELS["A"],
            "Direct structural_pose evidence on a seeded bromodomain domain.",
            unique_refs([screen_ref, *direct]),
            (),
            nn,
            containment,
            mmp,
        )

    qualifying = tuple(
        name
        for name in allowed_sets
        if containment[name] >= 1 and nn[name] >= proximity
    )
    if qualifying:
        refs: list[Mapping[str, object]] = [screen_ref]
        for name in qualifying:
            refs.extend(_refs_for_containment(match_row, name))
            top = nearest_neighbours(match_row, name)[0]
            binder_id = str(top["binder_compound_id"])
            top_refs = nearest_refs.get(name, {}).get(binder_id, ())
            if not top_refs:
                raise CitationError(
                    f"{name} highest-NN binder {binder_id} has no ledger evidence_refs"
                )
            refs.extend(top_refs)
        detail = ", ".join(
            f"{name}: containment={containment[name]}, NN={nn[name]:.6f}"
            for name in qualifying
        )
        return TierDecision(
            "B",
            TIER_LABELS["B"],
            f"Same-set containment and proximity >= {proximity:.2f} ({detail}).",
            unique_refs(refs),
            qualifying,
            nn,
            containment,
            mmp,
        )

    if motifs:
        refs: list[Mapping[str, object]] = [screen_ref]
        for display in motifs:
            motif_id = str(display.motif_id)
            citations = motif_refs.get(motif_id, ())
            if not citations:
                raise CitationError(f"motif {motif_id!r} has no ledger evidence_refs")
            refs.extend(citations)
        return TierDecision(
            "C",
            TIER_LABELS["C"],
            "Recognised KAc-mimetic motif(s), without qualifying A/B evidence.",
            unique_refs(refs),
            (),
            nn,
            containment,
            mmp,
        )

    # Negative A/B/C conclusions are computed from the complete committed
    # artefacts. The in-house row anchors the evaluated subject; the report also
    # names the searched artefacts and never invents positive public rows for D.
    return TierDecision(
        "D",
        TIER_LABELS["D"],
        "No direct pose, qualifying same-set binder relation, or recognised motif.",
        unique_refs([screen_ref]),
        (),
        nn,
        containment,
        mmp,
    )


__all__ = [
    "CitationError",
    "TIER_LABELS",
    "TIER_ORDER",
    "T_PROXIMITY",
    "TierDecision",
    "containment_count",
    "evaluate_tier",
    "mmp_count",
    "nearest_neighbours",
    "nearest_tanimoto",
    "unique_refs",
]
