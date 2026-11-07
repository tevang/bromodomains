"""Deterministic, evidence-derived next experiments for tier A/B hits."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from bromodomain_triage.promiscuity.availability import (
    GrowthVectorAvailability,
    availability_for_context,
    growth_vector_id,
    unavailable_record,
)
from bromodomain_triage.triage.evidence import ExactStructureEvidence
from bromodomain_triage.triage.tiers import (
    CitationError,
    TierDecision,
    nearest_neighbours,
    unique_refs,
)


@dataclass(frozen=True)
class NextExperiment:
    growth_vector: str
    nearest_analogue: str
    discriminating_experiment: str
    evidence_refs: tuple[dict, ...]
    growth_vector_id: str
    growth_vector_context: Mapping[str, object]
    availability: GrowthVectorAvailability


def _association_refs(hit: Mapping[str, object]) -> list[dict]:
    return [
        dict(ref)
        for association in hit.get("associations", ())
        for ref in association.get("evidence_refs", ())
    ]


def derive_next_experiment(
    tier: TierDecision,
    match_row: Mapping[str, object],
    structure: ExactStructureEvidence,
    nearest_evidence_refs: Mapping[str, Mapping[str, Sequence[Mapping[str, object]]]],
    screen_evidence_ref: Mapping[str, object],
    availability_records: Mapping[str, Mapping[str, object]] | None = None,
) -> NextExperiment | None:
    """Return a cited proposal for A/B and exactly ``None`` for C/D."""

    if tier.tier not in {"A", "B"}:
        return None
    analogue_set = "pdb" if tier.tier == "A" else tier.qualifying_sets[0]
    cited_analogue = next(
        (
            (neighbour, tuple(dict(ref) for ref in refs))
            for neighbour in nearest_neighbours(match_row, analogue_set)
            for refs in [
                nearest_evidence_refs.get(analogue_set, {}).get(
                    str(neighbour["binder_compound_id"]), ()
                )
            ]
            if refs
        ),
        None,
    )
    if cited_analogue is None:
        raise CitationError(
            f"next experiment has no cited nearest {analogue_set} literature analogue"
        )
    # Next-experiment selection may skip an uncited NN, unlike tier-B support,
    # which must fail hard when its true highest-NN binder lacks citations.
    top, analogue_refs = cited_analogue
    binder_id = str(top["binder_compound_id"])
    analogue_provenance = sorted(
        {
            f"{ref['provenance_kind']}:{ref['provenance_ref']}"
            for ref in analogue_refs
        }
    )
    analogue = (
        f"{binder_id} ({analogue_set} Tanimoto {float(top['tanimoto']):.6f}; "
        + "; ".join(analogue_provenance)
        + ")"
    )

    mmp_hits = list(match_row["sets"][analogue_set]["mmp"]["hits"])
    # Prefer the nearest analogue's own extension, then the artefact's stable
    # binder/transform order. Query-side MMP fragments are never rendered.
    extension = next(
        (hit for hit in mmp_hits if hit["binder_compound_id"] == binder_id),
        mmp_hits[0] if mmp_hits else None,
    )
    if extension is not None:
        extension_refs = _association_refs(extension)
        if not extension_refs:
            raise CitationError("growth-vector MMP hit has no ledger evidence_refs")
        growth = (
            f"Extend at [*:1] in the public matched-binder variable "
            f"{extension['binder_variable']} (binder "
            f"{extension['binder_compound_id']}; the query-side variable remains confidential)."
        )
        growth_refs = extension_refs
        vector_context = {
            "kind": "mmp",
            # Similarity enumerates analogues of the public binder whose
            # variable actually defines this vector, which need not be the
            # separately cited nearest literature analogue.
            "seed_compound_id": extension["binder_compound_id"],
            "analogue_set": analogue_set,
            "binder_compound_id": extension["binder_compound_id"],
            "transform_hash": extension["transform_hash"],
            "binder_variable": extension["binder_variable"],
            "attachment": "[*:1]",
        }
    else:
        growth = (
            f"Use the elaboration face of nearest {analogue_set} analogue {binder_id} "
            "toward the KAc pocket; no extending MMP variable is recorded, so the "
            "fallback vector is taken from the cited matched-binder pose/assay context."
        )
        growth_refs = list(analogue_refs)
        vector_context = {
            "kind": "fallback",
            "seed_compound_id": binder_id,
            "analogue_set": analogue_set,
            "nearest_analogue_compound_id": binder_id,
            "no_mmp_reason": "no extending MMP variable is recorded; use cited pose/assay context",
        }

    vector_id = growth_vector_id(vector_context)
    availability = (
        availability_for_context(availability_records, vector_context)
        if availability_records is not None
        else GrowthVectorAvailability.from_record(unavailable_record(vector_context))
    )

    if tier.tier == "A" and structure.non_bromodomain_entries:
        entries = ", ".join(structure.non_bromodomain_entries)
        experiment = (
            f"Counter-screen the non-bromodomain exact-lookup context ({entries}) and "
            "co-crystallise with CaBdf1-BD2 (Q5A4W8:383-494), distinguishing "
            "bromodomain-driven binding from promiscuous binding."
        )
    elif analogue_set == "chembl" and "pdb" not in tier.qualifying_sets:
        domains = sorted({str(ref["target_domain_id"]) for ref in analogue_refs})
        experiment = (
            f"Measure direct binding on the cited cognate bromodomain ({', '.join(domains)}) "
            "by SPR, with DSF as an orthogonal readout, discriminating genuine "
            "analogue-like bromodomain binding from nonspecific/promiscuous binding."
        )
    else:
        experiment = (
            "Co-crystallise with CaBdf1-BD2 and run an orthogonal SPR counter-screen, "
            "discriminating the cited binder-pose explanation from nonspecific binding."
        )

    return NextExperiment(
        growth,
        analogue,
        experiment,
        unique_refs([screen_evidence_ref, *analogue_refs, *growth_refs]),
        vector_id,
        dict(vector_context),
        availability,
    )


__all__ = ["NextExperiment", "derive_next_experiment"]
