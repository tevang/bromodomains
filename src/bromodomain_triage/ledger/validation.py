"""Write-path validation of canonical evidence rows (design decision #5).

``validate_row`` is a pure function returning a list of human-readable
violations (empty list means valid). ``Ledger.append`` and
``Ledger.supersede`` collect the violations for the whole batch and raise
:class:`~bromodomain_triage.ledger.errors.LedgerValidationError`, so every
write fails atomically listing all violations (spec: "Provenance is
mandatory").

Only writer-supplied canonical fields are accepted; ``id``, ``created_at``
and ``superseded_by`` are assigned by the ledger itself, so supplying them
is an "unknown field" violation.

Validation enforces:

- presence of every canonical field (compound_id, target_domain_id,
  target_sequence, assay method + observable, outcome, measured_on,
  evidence_type, confidence reason, provenance kind + ref, agent, run_id);
- enum vocabularies for ``outcome``, ``evidence_type``, ``provenance_kind``
  and ``threshold_comparator``;
- ``target_domain_id`` format ``<UniProt>:<start>-<end>`` with
  ``1 <= start <= end``; ``measured_on`` (the domain actually assayed) uses
  the same identity format so measurement-side provenance joins back on
  the same key (project.md target identity; spec scenario);
- InChIKey format of ``compound_id`` by fixed format check only — never by
  RDKit (design decision #1);
- continuous-observable preservation: ``value`` and ``units`` are a pair,
  and ``direct_measurement`` rows must carry them — a binary-only NMR hit
  call is rejected (spec: "Continuous observables are preserved");
- the threshold in force: ``threshold_value``/``threshold_comparator`` are a
  pair, and ``direct_measurement`` rows with a definitive call
  (outcome active/inactive) must record them;
- homology inferences carry ``transfer_distance`` so inference is always
  distinguishable from measurement (spec scenario).
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping

from .schema import (
    EVIDENCE_TYPES,
    OUTCOMES,
    PROVENANCE_KINDS,
    THRESHOLD_COMPARATORS,
)

#: InChIKey fixed format: 14-char molecular-skeleton hash, hyphen, 10-char
#: stereo/protonation hash, hyphen, single flag letter (27 chars total).
INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")

#: ``<UniProt>:<start>-<end>`` with integer boundaries.
TARGET_DOMAIN_ID_RE = re.compile(
    r"^(?P<uniprot>[A-Z0-9]+):(?P<start>[0-9]+)-(?P<end>[0-9]+)$"
)

#: Domain sequence: amino-acid letters only.
SEQUENCE_RE = re.compile(r"^[A-Z]+$")

#: ``provenance_ref`` formats of the provenance kinds introduced by
#: ``add-bioactivity-db-mining`` (evidence-ledger MODIFIED requirement
#: "Provenance is mandatory"; identifiers are fixed-format checked the
#: same way ``chembl_activity_id``-style refs always were). PubChem assay
#: IDs are the bare numeric AID; BindingDB identifiers are the entry's
#: BDBM monomer ID with an optional ``#<token>`` discriminator carrying
#: the affinity type and/or the publication reference (``#doi:…`` /
#: ``#pmid:…``) so distinct reports of the same compound stay distinct.
_PROVENANCE_REF_FORMATS = {
    "pubchem_aid": re.compile(r"^[0-9]+$"),
    "bindingdb_id": re.compile(r"^BDBM[0-9]+([#:]\S+)?$"),
}

#: Required non-empty string fields present on every row.
_REQUIRED_STR_FIELDS = (
    "compound_id",
    "target_domain_id",
    "target_sequence",
    "assay_method",
    "assay_observable",
    "outcome",
    "measured_on",
    "evidence_type",
    "confidence_reason",
    "provenance_kind",
    "provenance_ref",
    "agent",
    "run_id",
)

#: Optional string fields (run-record metadata and row annotations).
_OPTIONAL_STR_FIELDS = (
    "units",
    "transfer_distance",
    "infra_note",
    "started_at",
    "config_hash",
    "code_version",
    "threshold_comparator",
)

#: Optional numeric fields.
_NUMERIC_FIELDS = ("value", "confidence_value", "threshold_value")

#: Controlled-vocabulary string fields and their allowed values.
_ENUM_FIELDS = {
    "outcome": OUTCOMES,
    "evidence_type": EVIDENCE_TYPES,
    "provenance_kind": PROVENANCE_KINDS,
    "threshold_comparator": THRESHOLD_COMPARATORS,
}

#: Every field a writer may supply. Anything else is rejected as unknown so
#: the schema stays canonical.
KNOWN_FIELDS = frozenset(
    _REQUIRED_STR_FIELDS + _OPTIONAL_STR_FIELDS + _NUMERIC_FIELDS
)

#: Outcomes that represent a definitive (thresholded) call.
_DEFINITIVE_OUTCOMES = frozenset({"active", "inactive"})


def _is_nonempty_str(value: object) -> bool:
    return isinstance(value, str) and bool(value.strip())


def _is_number(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def validate_row(row: Mapping[str, object]) -> list[str]:
    """Validate one writer-supplied evidence-row dict.

    Returns a list of violation messages, each naming the offending
    field(s); an empty list means the row is valid and may be appended.
    """
    violations: list[str] = []
    if not isinstance(row, Mapping):
        return ["row must be a mapping of canonical fields"]

    unknown = sorted(set(row) - KNOWN_FIELDS)
    if unknown:
        violations.append(f"unknown field(s): {', '.join(unknown)}")

    missing = [f for f in _REQUIRED_STR_FIELDS if not _is_nonempty_str(row.get(f))]
    if missing:
        violations.append(f"missing required field(s): {', '.join(missing)}")

    # Controlled vocabularies.
    for field, allowed in _ENUM_FIELDS.items():
        value = row.get(field)
        if value is None:
            continue
        if not _is_nonempty_str(value) or value not in allowed:
            violations.append(
                f"{field}: invalid value {value!r}; allowed values: {', '.join(allowed)}"
            )

    # provenance_ref: fixed-format checks for the kinds whose identifier
    # formats are recorded (the bioactivity-mining kinds; legacy kinds
    # stay non-empty-only, unchanged — MODIFIED requirement wording).
    provenance_kind = row.get("provenance_kind")
    provenance_ref = row.get("provenance_ref")
    if (
        provenance_kind in _PROVENANCE_REF_FORMATS
        and _is_nonempty_str(provenance_ref)
        and not _PROVENANCE_REF_FORMATS[provenance_kind].match(provenance_ref)
    ):
        violations.append(
            f"provenance_ref: invalid {provenance_kind} format"
            f" {provenance_ref!r} (expected"
            f" { _PROVENANCE_REF_FORMATS[provenance_kind].pattern})"
        )

    # compound_id: InChIKey fixed format check (no RDKit, design decision #1).
    compound_id = row.get("compound_id")
    if _is_nonempty_str(compound_id) and not INCHIKEY_RE.match(compound_id):
        violations.append(
            f"compound_id: invalid InChIKey format {compound_id!r}"
            " (expected 14-10-1 uppercase blocks)"
        )

    # target_domain_id: `<UniProt>:<start>-<end>` with 1 <= start <= end.
    target_domain_id = row.get("target_domain_id")
    if _is_nonempty_str(target_domain_id):
        match = TARGET_DOMAIN_ID_RE.match(target_domain_id)
        if match is None:
            violations.append(
                f"target_domain_id: invalid format {target_domain_id!r}"
                " (expected <UniProt>:<start>-<end>)"
            )
        elif not (1 <= int(match.group("start")) <= int(match.group("end"))):
            violations.append(
                f"target_domain_id: invalid boundaries {target_domain_id!r}"
                " (expected 1 <= start <= end)"
            )

    # measured_on: the domain actually assayed — a target-domain identity on
    # the same <UniProt>:<start>-<end> key as target_domain_id (project.md
    # target identity), so measurement-side provenance and queries join back
    # on the same key (spec scenario: "measured_on names the CaBdf1-BD2
    # domain", stored as Q59UU0:361-471).
    measured_on = row.get("measured_on")
    if _is_nonempty_str(measured_on):
        match = TARGET_DOMAIN_ID_RE.match(measured_on)
        if match is None:
            violations.append(
                f"measured_on: invalid format {measured_on!r}"
                " (expected <UniProt>:<start>-<end>, the same identity format"
                " as target_domain_id)"
            )
        elif not (1 <= int(match.group("start")) <= int(match.group("end"))):
            violations.append(
                f"measured_on: invalid boundaries {measured_on!r}"
                " (expected 1 <= start <= end)"
            )

    # target_sequence: amino-acid letters only.
    target_sequence = row.get("target_sequence")
    if _is_nonempty_str(target_sequence) and not SEQUENCE_RE.match(target_sequence):
        violations.append("target_sequence: must contain amino-acid letters only")

    # Optional string fields must be strings when present.
    for field in _OPTIONAL_STR_FIELDS:
        value = row.get(field)
        if value is not None and not isinstance(value, str):
            violations.append(f"{field}: must be a string, got {type(value).__name__}")

    # Optional numeric fields must be finite real numbers.
    for field in _NUMERIC_FIELDS:
        value = row.get(field)
        if value is not None and not (_is_number(value) and math.isfinite(value)):
            violations.append(
                f"{field}: must be a finite number, got {value!r}"
            )

    # Continuous observable: value and units come as a pair.
    has_value = row.get("value") is not None
    has_units = _is_nonempty_str(row.get("units"))
    if has_value != has_units:
        violations.append(
            "value/units: the continuous observable requires both fields"
            f" (value={'present' if has_value else 'missing'},"
            f" units={'present' if has_units else 'missing'})"
        )

    # Threshold in force: threshold_value and threshold_comparator come as a pair.
    has_threshold_value = row.get("threshold_value") is not None
    has_threshold_comparator = _is_nonempty_str(row.get("threshold_comparator"))
    if has_threshold_value != has_threshold_comparator:
        violations.append(
            "threshold_value/threshold_comparator: the threshold in force"
            " requires both fields"
            f" (threshold_value={'present' if has_threshold_value else 'missing'},"
            f" threshold_comparator={'present' if has_threshold_comparator else 'missing'})"
        )

    evidence_type = row.get("evidence_type")
    outcome = row.get("outcome")

    # Binary-only NMR hit calls are not storable: a direct measurement must
    # carry its continuous observable (spec: "Continuous observables are
    # preserved"; design.md risk section).
    if evidence_type == "direct_measurement" and not (has_value and has_units):
        violations.append(
            "value/units: direct_measurement rows must carry the continuous"
            " observable; a binary-only hit call (e.g. an NMR screen result"
            " without its CSP value) is rejected"
        )

    # The threshold in force at the time of the call must be recorded with a
    # definitive (thresholded) direct-measurement call.
    if (
        evidence_type == "direct_measurement"
        and outcome in _DEFINITIVE_OUTCOMES
        and not (has_threshold_value and has_threshold_comparator)
    ):
        violations.append(
            f"threshold_value/threshold_comparator: outcome {outcome!r} on a"
            " direct_measurement requires the threshold in force at the time"
            " of the call"
        )

    # Inferences must carry how far the evidence was transferred so they stay
    # distinguishable from measurements (spec scenario).
    if evidence_type == "inferred_by_homology" and not _is_nonempty_str(
        row.get("transfer_distance")
    ):
        violations.append(
            "transfer_distance: inferred_by_homology rows must record the"
            " transfer distance from the measured domain"
        )

    return violations
