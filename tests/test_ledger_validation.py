"""Tests for validate_row — each spec violation is named (tasks 2.1–2.2)."""

import pytest

from bromodomain_triage.ledger import validate_row
from conftest import CABDF1_BD2


def test_valid_row_passes(make_row):
    assert validate_row(make_row()) == []


def test_valid_inferred_row_passes(make_row):
    row = make_row(
        target_domain_id="Q9Y243:981-1108",
        measured_on=CABDF1_BD2,
        evidence_type="inferred_by_homology",
        transfer_distance="62% sequence identity over the BD fold",
    )
    assert validate_row(row) == []


def test_valid_library_implied_inactive_row_passes_without_observable(make_row):
    row = make_row(evidence_type="library_implied_inactive", outcome="inactive")
    for field in ("value", "units", "threshold_value", "threshold_comparator"):
        del row[field]
    assert validate_row(row) == []


# -- provenance / identity are mandatory (spec: "Provenance is mandatory") --


@pytest.mark.parametrize(
    "field", ["provenance_kind", "provenance_ref", "agent", "run_id"]
)
def test_missing_provenance_or_writing_agent_is_rejected(make_row, field):
    row = make_row()
    del row[field]
    violations = validate_row(row)
    assert len(violations) == 1
    assert field in violations[0]
    assert "missing required field" in violations[0]


@pytest.mark.parametrize("field", ["provenance_kind", "provenance_ref", "agent"])
def test_blank_provenance_or_agent_is_rejected(make_row, field):
    violations = validate_row(make_row(**{field: "   "}))
    assert any(field in v for v in violations)


# -- enum vocabularies ------------------------------------------------------


@pytest.mark.parametrize(
    "field, bad",
    [
        ("outcome", "hit"),
        ("evidence_type", "measurement"),
        ("provenance_kind", "doi-something"),
        ("threshold_comparator", "above"),
    ],
)
def test_bad_enum_value_is_rejected_with_allowed_values(make_row, field, bad):
    violations = validate_row(make_row(**{field: bad}))
    assert len(violations) == 1
    assert field in violations[0]
    assert bad in violations[0]


# -- identifier formats -----------------------------------------------------


@pytest.mark.parametrize(
    "bad",
    [
        "Q9Y243",  # no boundaries
        "Q9Y243:981",  # no end
        "Q9Y243:981-",  # no end
        "q9y243:981-1108",  # lowercase accession
        "Q9Y243:1108-981",  # start > end
        "Q9Y243:0-981",  # start < 1
        "981-1108",  # no accession
    ],
)
def test_bad_target_domain_id_is_rejected(make_row, bad):
    violations = validate_row(make_row(target_domain_id=bad))
    assert len(violations) == 1
    assert "target_domain_id" in violations[0]


@pytest.mark.parametrize(
    "bad",
    [
        "CaBdf1-BD2",  # a name, not a <UniProt>:<start>-<end> identity
        "Q59UU0",  # no boundaries
        "Q59UU0:361-",  # no end
        "q59uu0:361-471",  # lowercase accession
        "Q59UU0:471-361",  # start > end
        "Q59UU0:0-471",  # start < 1
    ],
)
def test_bad_measured_on_is_rejected(make_row, bad):
    """measured_on names the domain actually assayed — a target-domain
    identity on the same <UniProt>:<start>-<end> key as target_domain_id,
    so measurement-side provenance joins back on the same key (spec
    scenario, project.md target identity)."""
    violations = validate_row(make_row(measured_on=bad))
    assert len(violations) == 1
    assert "measured_on" in violations[0]


@pytest.mark.parametrize(
    "bad",
    [
        "BSYNRYMUTXBXSQ-UHFFFAOYSA",  # too short (no flag letter)
        "BSYNRYMUTXBXSQUHFFFAOYSA-N",  # missing hyphen
        "bsynrymutxbxsq-uhfffaoysa-n",  # lowercase
        "BSYNRYMUTXBXSQ-UHFFFAOYSA-NN",  # flag must be one letter
        "not-an-inchIkey",
    ],
)
def test_bad_inchikey_is_rejected_without_rdkit(make_row, bad):
    violations = validate_row(make_row(compound_id=bad))
    assert len(violations) == 1
    assert "compound_id" in violations[0]


def test_target_sequence_must_be_amino_acid_letters(make_row):
    violations = validate_row(make_row(target_sequence="ACD EFG*123"))
    assert len(violations) == 1
    assert "target_sequence" in violations[0]


# -- continuous observables are preserved -----------------------------------


def test_binary_only_nmr_row_is_rejected(make_row):
    """An NMR screen hit call without its stored CSP value is not storable."""
    row = make_row(outcome="active")
    for field in ("value", "units", "threshold_value", "threshold_comparator"):
        del row[field]
    violations = validate_row(row)
    # Both the continuous observable and the threshold in force are missing.
    assert len(violations) == 2
    binary_violation = next(v for v in violations if "binary" in v)
    assert "value" in binary_violation
    assert "units" in binary_violation


def test_direct_measurement_inactive_still_requires_observable(make_row):
    """'Tested and did not bind' is a measurement: the value is required."""
    row = make_row(outcome="inactive", value=None)
    violations = validate_row(row)
    assert any("value" in v and "units" in v for v in violations)


def test_value_without_units_is_rejected(make_row):
    row = make_row()
    del row["units"]
    violations = validate_row(row)
    assert any("value" in v and "units" in v for v in violations)


def test_threshold_call_requires_threshold_in_force(make_row):
    """The threshold in force must be recorded with a thresholded call."""
    row = make_row(outcome="active")
    del row["threshold_value"]
    del row["threshold_comparator"]
    violations = validate_row(row)
    assert len(violations) == 1
    assert "threshold_value" in violations[0]
    assert "threshold_comparator" in violations[0]


def test_threshold_value_and_comparator_are_a_pair(make_row):
    row = make_row()
    del row["threshold_comparator"]
    violations = validate_row(row)
    assert any("threshold_value" in v and "threshold_comparator" in v for v in violations)


def test_non_finite_numeric_is_rejected(make_row):
    violations = validate_row(make_row(value=float("nan")))
    assert len(violations) == 1
    assert "value" in violations[0]


def test_bool_is_not_a_numeric_value(make_row):
    violations = validate_row(make_row(value=True))
    assert any("value" in v for v in violations)


# -- inference is distinguishable from measurement ---------------------------


def test_inferred_row_requires_transfer_distance(make_row):
    row = make_row(
        measured_on=CABDF1_BD2,
        evidence_type="inferred_by_homology",
    )
    violations = validate_row(row)
    assert len(violations) == 1
    assert "transfer_distance" in violations[0]


# -- canonical schema is closed ----------------------------------------------


def test_unknown_fields_are_rejected(make_row):
    violations = validate_row(make_row(notes="analyst comment", superseded_by="abc123"))
    assert violations == ["unknown field(s): notes, superseded_by"]


def test_row_must_be_a_mapping():
    assert validate_row("not a row") == ["row must be a mapping of canonical fields"]


def test_multiple_violations_are_all_reported(make_row):
    row = make_row(outcome="hit", evidence_type="measurement")
    del row["provenance_ref"]
    violations = validate_row(row)
    assert len(violations) == 3
    joined = "\n".join(violations)
    assert "outcome" in joined
    assert "evidence_type" in joined
    assert "provenance_ref" in joined
