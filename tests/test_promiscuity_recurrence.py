"""Class/group recurrence boundaries and contradictory-taxonomy handling."""

from __future__ import annotations

from copy import deepcopy

import pytest

from bromodomain_triage.promiscuity.models import PromiscuityValidationError
from bromodomain_triage.promiscuity.observations import finalise_observation, read_observations
from bromodomain_triage.promiscuity.recurrence import assess_recurrence

F8_ID = "CTDFBRMMEMHBEO-UHFFFAOYSA-N"


@pytest.fixture(scope="module")
def observations():
    return read_observations()


@pytest.fixture(scope="module")
def f8(observations):
    return sorted(
        (record for record in observations if record["compound_id"] == F8_ID),
        key=lambda record: record["pdb_id"],
    )


@pytest.mark.parametrize(
    "count, expected_entries, expected_classes, expected_groups, liable",
    [
        (0, 0, 0, 0, False),
        (1, 1, 1, 1, False),
        (2, 2, 2, 2, False),
        (3, 3, 3, 3, True),
        (5, 5, 5, 5, True),
    ],
)
def test_recurrence_counts_and_liability_boundaries(
    f8, count, expected_entries, expected_classes, expected_groups, liable
):
    result = assess_recurrence(F8_ID, f8[:count])
    assert result.pdb_entry_count == expected_entries
    assert result.observed_class_count == expected_classes
    assert result.unrelated_group_count == expected_groups
    assert len(result.target_classes) == expected_classes
    assert len(result.unrelated_groups) == expected_groups
    assert len(result.observation_ids) == len(result.evidence_refs) == expected_entries
    assert result.promiscuity_liability is liable
    assert bool(result.liability_text) is liable


def test_repeated_entries_of_one_class_collapse_to_one_group(f8):
    first = deepcopy(f8[-1])  # Viral nucleoprotein: 7IMS.
    second = deepcopy(first)
    second["pdb_id"] = "7IM4"
    second["nonpolymer_entity_id"] = first["nonpolymer_entity_id"].replace("7IMS_", "7IM4_")
    second["polymer_entity_id"] = first["polymer_entity_id"].replace("7IMS_", "7IM4_")
    second = finalise_observation(second)

    result = assess_recurrence(F8_ID, [first, second])
    assert result.pdb_entry_count == 2
    assert result.observed_class_count == result.unrelated_group_count == 1
    assert result.target_classes == ("Viral nucleoprotein",)
    assert not result.promiscuity_liability
    assert len({ref["provenance_ref"] for ref in result.evidence_refs}) == 2


def test_zero_recurrence_for_compound_without_observations(observations):
    result = assess_recurrence("AAAAAAAAAAAAAA-AAAAAAAAAA-A", observations)
    assert result.pdb_entry_count == 0
    assert result.observed_class_count == result.unrelated_group_count == 0
    assert result.target_classes == result.unrelated_groups == ()
    assert result.evidence_refs == ()
    assert not result.promiscuity_liability


def test_contradictory_class_mapping_fails_closed(f8):
    contradictory = finalise_observation({
        **deepcopy(f8[0]),
        "unrelated_group_name": "contradictory group alias",
    })
    with pytest.raises(PromiscuityValidationError, match="contradictory taxonomy mapping"):
        assess_recurrence(F8_ID, [contradictory])
