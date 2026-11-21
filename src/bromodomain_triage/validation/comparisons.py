"""Stable per-conclusion extraction and baseline/holdout comparison."""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.models import fingerprint
from bromodomain_triage.triage.assessments import TriageReport

from .models import (
    Atad2Comparison,
    ConclusionComparison,
    ConclusionIdentity,
    EvidenceKey,
    EvidenceSelector,
)


class ComparisonError(ValueError):
    """A report cannot be represented without losing scientific identity."""


@dataclass(frozen=True)
class ExtractedConclusion:
    identity: ConclusionIdentity
    evidence_keys: tuple[EvidenceKey, ...]
    tier: str | None = None
    rank: int | None = None


def _identity_id(kind: str, fields: Mapping[str, object]) -> str:
    return f"{kind}:{fingerprint(dict(fields))}"


def _keys(refs: Sequence[Mapping[str, object]]) -> tuple[EvidenceKey, ...]:
    by_identity = {fingerprint(key.as_dict()): key for key in (EvidenceKey.from_row(ref) for ref in refs)}
    return tuple(by_identity[identity] for identity in sorted(by_identity))


def extract_conclusions(report: TriageReport) -> tuple[ExtractedConclusion, ...]:
    """Extract tier/rank and evidence-backed association routes from a real report."""
    output: dict[str, ExtractedConclusion] = {}
    assessments = tuple(sorted(report.assessments, key=lambda row: row.hit))
    for rank, assessment in enumerate(report.assessments, 1):
        identity = ConclusionIdentity(
            conclusion_id=_identity_id("tier", {
                "hit": assessment.hit, "claim_kind": "evidence_tier",
                "subject_compound_id": assessment.compound_id,
            }),
            conclusion_kind="tier", hit=assessment.hit, claim_kind="evidence_tier",
            subject_compound_id=assessment.compound_id,
            route_kind="not_applicable",
        )
        output[identity.conclusion_id] = ExtractedConclusion(
            identity=identity, evidence_keys=_keys(assessment.tier.evidence_refs),
            tier=assessment.tier.tier, rank=rank,
        )

    # Multiple evidence rows for one (claim, compound, domain) association form
    # its supporting key set. Different claim kinds intentionally remain distinct.
    associations: dict[tuple[str, str, str, str, str], set[EvidenceKey]] = defaultdict(set)
    subjects = {assessment.hit: assessment.compound_id for assessment in assessments}
    for claim_name, refs in report.claim_refs.items():
        if ":" not in claim_name:
            continue
        hit, claim_kind = claim_name.split(":", 1)
        if hit not in subjects or claim_kind == "tier":
            continue
        for ref in refs:
            key = EvidenceKey.from_row(ref)
            associations[(hit, claim_kind, subjects[hit], key.compound_id, key.target_domain_id)].add(key)

    for (hit, claim_kind, subject, evidence_compound, target_domain), keys in sorted(associations.items()):
        route_kind = "exact_subject" if evidence_compound == subject else "analogue_context"
        identity = ConclusionIdentity(
            conclusion_id=_identity_id("target_association", {
                "hit": hit, "claim_kind": claim_kind, "subject_compound_id": subject,
                "evidence_compound_id": evidence_compound, "target_domain_id": target_domain,
            }),
            conclusion_kind="target_association", hit=hit, claim_kind=claim_kind,
            subject_compound_id=subject, evidence_compound_id=evidence_compound,
            target_domain_id=target_domain, route_kind=route_kind,
        )
        if identity.conclusion_id in output:
            raise ComparisonError("duplicate stable conclusion identity after extraction")
        output[identity.conclusion_id] = ExtractedConclusion(
            identity=identity, evidence_keys=tuple(sorted(keys, key=lambda row: fingerprint(row.as_dict()))),
        )
    return tuple(output[key] for key in sorted(output))


def compare_conclusions(
    baseline: TriageReport | None,
    holdout: TriageReport | None,
    selector: EvidenceSelector,
    *,
    holdout_execution_failed: bool = False,
) -> tuple[ConclusionComparison, ...]:
    """Compare stable conclusions; failed execution creates no scientific loss labels."""
    if baseline is None:
        if holdout is not None or not holdout_execution_failed:
            raise ComparisonError("a missing baseline requires execution failure and no holdout report")
        return ()
    baseline_rows = {row.identity.conclusion_id: row for row in extract_conclusions(baseline)}
    holdout_rows = {} if holdout is None else {row.identity.conclusion_id: row for row in extract_conclusions(holdout)}
    if holdout_execution_failed:
        if holdout is not None:
            raise ComparisonError("failed holdout execution cannot supply a scientific report")
        return tuple(
            ConclusionComparison(
                identity=row.identity, baseline_present=True, holdout_present=False,
                outcome="not_assessable_execution_failure",
                baseline_evidence_keys=row.evidence_keys,
                baseline_tier=row.tier, baseline_rank=row.rank,
            )
            for _, row in sorted(baseline_rows.items())
        )
    if holdout is None:
        raise ComparisonError("successful comparison requires both real reports")

    selected = EvidenceKey(**selector.as_dict())
    comparisons = []
    for conclusion_id in sorted(set(baseline_rows) | set(holdout_rows)):
        before = baseline_rows.get(conclusion_id)
        after = holdout_rows.get(conclusion_id)
        identity = (before or after).identity
        baseline_keys = before.evidence_keys if before else ()
        surviving = tuple(key for key in (after.evidence_keys if after else ()) if key != selected)
        if after is not None and len(surviving) != len(after.evidence_keys):
            raise ComparisonError(f"selected evidence leaked into holdout conclusion {conclusion_id}")
        if before is None:
            outcome = "new_holdout_only"
        elif after is None:
            outcome = (
                "single_record_retrieval"
                if len(baseline_keys) == 1 and baseline_keys[0] == selected
                else "lost_multiroute_or_threshold_dependent"
            )
        else:
            outcome = "independently_reproduced"
            if not surviving:
                raise ComparisonError(f"holdout conclusion {conclusion_id} has no resolved surviving evidence")
        comparisons.append(ConclusionComparison(
            identity=identity, baseline_present=before is not None, holdout_present=after is not None,
            outcome=outcome, baseline_evidence_keys=baseline_keys,
            surviving_evidence_keys=surviving,
            baseline_tier=before.tier if before else None,
            holdout_tier=after.tier if after else None,
            baseline_rank=before.rank if before else None,
            holdout_rank=after.rank if after else None,
        ))
    return tuple(comparisons)


def compare_atad2(
    comparisons: Sequence[ConclusionComparison],
    *,
    execution_failed: bool = False,
) -> Atad2Comparison:
    """Aggregate actual B5 ATAD2 routes without requiring either direction."""
    target = "Q6PL18:980-1094"
    baseline = tuple(
        row for row in comparisons
        if row.identity.conclusion_kind == "target_association"
        and row.identity.hit == "Plate 4 B5" and row.identity.target_domain_id == target
        and row.baseline_present
    )
    survivors = tuple(row for row in baseline if row.outcome == "independently_reproduced")
    if execution_failed or any(row.outcome == "not_assessable_execution_failure" for row in comparisons):
        status = "not_assessable_execution_failure"
        survivors = ()
    elif not baseline:
        status = "not_in_baseline"
    elif survivors:
        status = "survives_via_other_evidence"
    else:
        status = "not_reached_without_held_out_row"
    return Atad2Comparison(
        hit="Plate 4 B5", target_domain_id=target, status=status,
        baseline_conclusion_ids=tuple(row.identity.conclusion_id for row in baseline),
        surviving_conclusion_ids=tuple(row.identity.conclusion_id for row in survivors),
        exact_subject_conclusion_ids=tuple(
            row.identity.conclusion_id for row in survivors
            if row.identity.route_kind == "exact_subject"
        ),
        analogue_conclusion_ids=tuple(
            row.identity.conclusion_id for row in survivors
            if row.identity.route_kind == "analogue_context"
        ),
    )


__all__ = [
    "ComparisonError", "ExtractedConclusion", "compare_atad2", "compare_conclusions",
    "extract_conclusions",
]
