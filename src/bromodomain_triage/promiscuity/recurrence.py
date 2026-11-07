"""Distinct observed-bound class/group recurrence, separate from entry count."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from .observations import observation_provenance_ref, validate_observations

LIABILITY_THRESHOLD = 3


@dataclass(frozen=True)
class RecurrenceAssessment:
    compound_id: str
    pdb_entry_count: int
    observed_class_count: int
    unrelated_group_count: int
    target_classes: tuple[str, ...]
    unrelated_groups: tuple[str, ...]
    observation_ids: tuple[str, ...]
    evidence_refs: tuple[dict, ...]
    promiscuity_liability: bool

    @property
    def liability_text(self) -> str:
        if not self.promiscuity_liability:
            return ""
        return "≥3 unrelated observed-bound target groups: " + "; ".join(self.unrelated_groups)


def _refs(selected: Sequence[Mapping[str, object]]) -> tuple[dict, ...]:
    return tuple({
        "evidence_type": "structural_pose",
        "provenance_kind": "pdb_id",
        "provenance_ref": observation_provenance_ref(record),
        "compound_id": str(record["compound_id"]),
        "target_domain_id": str(record["target_domain_id"]),
    } for record in selected)


def assess_recurrence(
    compound_id: str,
    records: Sequence[Mapping[str, object]],
) -> RecurrenceAssessment:
    selected = sorted(
        (record for record in records if record.get("compound_id") == compound_id),
        key=lambda record: (str(record["pdb_id"]), str(record["observation_id"])),
    )
    errors = validate_observations(selected)
    if errors:
        from .models import PromiscuityValidationError
        raise PromiscuityValidationError("recurrence observation validation failed:\n" + "\n".join(errors))
    classes = {str(record["target_class_id"]): str(record["target_class_name"]) for record in selected}
    groups = {str(record["unrelated_group_id"]): str(record["unrelated_group_name"]) for record in selected}
    return RecurrenceAssessment(
        compound_id=compound_id,
        pdb_entry_count=len({str(record["pdb_id"]) for record in selected}),
        observed_class_count=len(classes),
        unrelated_group_count=len(groups),
        target_classes=tuple(classes[key] for key in sorted(classes)),
        unrelated_groups=tuple(groups[key] for key in sorted(groups)),
        observation_ids=tuple(str(record["observation_id"]) for record in selected),
        evidence_refs=_refs(selected),
        promiscuity_liability=len(groups) >= LIABILITY_THRESHOLD,
    )


__all__ = ["LIABILITY_THRESHOLD", "RecurrenceAssessment", "assess_recurrence"]
