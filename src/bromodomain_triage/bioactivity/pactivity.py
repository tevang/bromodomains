"""Pure pActivity normalisation (design decision 5, versioned).

pActivity = −log10(molar activity). This module is the capability's
single conversion table: pure, table-driven, and separately testable,
with every unresolvable input REJECTED with a machine-readable reason
— never guessed (spec: "Unit and value normalisation"; the spec
scenario "Unresolvable unit" is the normative offline anchor of this
change).

Rules (design decision 5):

- standard value/unit pairs with a molar unit in :data:`MOLAR_SCALE`
  convert by the table; the reported type is not gate-kept beyond the
  incompatibility list below — the unit is the resolvable quantity —
  EXCEPT a patently conflicting type/unit pair (a p-typed value with a
  molar unit, or an intrinsically non-molar observable class paired
  with a molar unit), which is rejected as ``conflicting_type_unit``;
- pre-normalised p-typed values (pChEMBL, pIC50/pKi/pKd/pEC50, …) are
  accepted as-is with ``basis="pre_normalised"`` (unit must be absent);
- relations ``= < > ≤ ≥ ~`` are preserved verbatim by callers and carry
  bound semantics: ``<``/``≤`` bound the concentration from above, so
  potency is at LEAST the point value (``active`` can be certified but
  never ``inactive``); ``>``/``≥`` bound it from below, so potency is
  at MOST the point value (a ``> 100 µM`` record certifies
  ``inactive`` versus the standard call rule — never an active call);
- rejections: ``missing_value`` (classification-only record),
  ``missing_unit`` (value without a unit — the spec scenario),
  ``unparsable_value``, ``unknown_relation``, ``non_molar_unit``
  (% alone, ratio, counts, temperatures…), ``conflicting_type_unit``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

#: Version token of this normalisation rule table (baked into every
#: store record's rule-fingerprint; design decision 5).
PACTIVITY_RULES_VERSION = "pactivity_v1"

#: Unit → molar multiplier (µM accepts both the micro sign and the
#: Greek mu, uM the ASCII form; all three appear in source data).
MOLAR_SCALE = {
    "M": 1.0,
    "mM": 1e-3,
    "uM": 1e-6,
    "µM": 1e-6,
    "μM": 1e-6,
    "nM": 1e-9,
    "pM": 1e-12,
    "fM": 1e-15,
}

#: p-typed observables (already a −log10 scale): accepted verbatim
#: with ``basis="pre_normalised"`` when they carry no molar unit.
PRE_NORMALISED_TYPES = frozenset(
    {
        "pchembl",
        "pic50",
        "pki",
        "pkd",
        "pec50",
        "pac50",
        "pactivity",
        "plogki",
        "plogic50",
        "-log(ic50)",
        "-log(ki)",
        "-log(kd)",
    }
)

#: Observable classes that are intrinsically NON-molar: paired with a
#: molar unit the pair is contradictory → ``conflicting_type_unit``
#: (their own legit units — %, degrees C, ratios — already reject as
#: ``non_molar_unit``; being explicit here keeps both directions
#: unguessable). Matched exactly (casefolded) so near-miss names are
#: never caught by accident.
NON_MOLAR_TYPES = frozenset(
    {
        "delta tm",
        "δtm",
        "tm",
        "inhibition",
        "activity",
        "ratio",
        "ratio ki",
        "rumax",
        "efficacy",
        "emax",
        "counts",
        "% inhibition",
        "% activity",
    }
)

#: Reported relation semantics on the CONCENTRATION (bound from above
#: means potency is at least / at most the point value). The Unicode
#: forms ``≤``/``≥`` are accepted verbatim (design decision 5 lists them)
#: and NORMALISED to their ASCII equivalents for the bound semantics in
#: :func:`outcome_call` — the store preserves the reported glyph.
POINT_RELATIONS = frozenset({"=", "~"})
LOWER_BOUND_RELATIONS = frozenset({"<", "<="})
UPPER_BOUND_RELATIONS = frozenset({">", ">="})
RELATIONS = (
    POINT_RELATIONS | LOWER_BOUND_RELATIONS | UPPER_BOUND_RELATIONS | {"≤", "≥"}
)

#: Verbatim Unicode relation glyphs → their ASCII bound-semantics
#: equivalents (design decision 5, review round 1 F11).
_RELATION_NORMALISED = {"≤": "<=", "≥": ">="}

#: The call rule in force for ledger direct_measurement outcomes
#: (design decision 4, "default pActivity >= 6.0, recorded per
#: retrieval config").
DEFAULT_CALL_THRESHOLD = 6.0
DEFAULT_CALL_COMPARATOR = ">="


@dataclass(frozen=True)
class Normalisation:
    """Result of one normalisation attempt.

    ``pactivity`` is ``None`` iff ``rejection`` is set (one of the
    machine-readable reasons named in the module docstring); the two
    are mutually exclusive.
    """

    pactivity: float | None
    basis: str | None  # "molar_conversion" | "pre_normalised" | None
    rejection: str | None


def _normalise_type(reported_type: str | None) -> str:
    return (reported_type or "").strip().casefold()


def normalise_pactivity(
    reported_value: str | float | None,
    reported_units: str | None,
    reported_type: str | None = None,
    reported_relation: str | None = None,
) -> Normalisation:
    """Normalise one reported (value, units[, type[, relation]]).

    Pure. ``reported_value``/``reported_units`` are the VERBATIM source
    strings (or floats already parsed by the client); relation is not
    needed for the point value but is validated here so an unknown
    relation is rejected as early as any other unresolvable field
    (bound semantics are applied by :func:`outcome_call` at write time).
    """
    if reported_relation is not None:
        relation = str(reported_relation).strip()
        if relation and relation not in RELATIONS:
            return Normalisation(
                None, None, f"unknown_relation:{relation}"
            )

    if reported_value is None or (
        isinstance(reported_value, str) and not reported_value.strip()
    ):
        return Normalisation(None, None, "missing_value")
    try:
        value = float(reported_value)
    except (TypeError, ValueError):
        return Normalisation(
            None, None, f"unparsable_value:{str(reported_value)[:40]}"
        )
    if not math.isfinite(value):
        return Normalisation(
            None, None, f"unparsable_value:{str(reported_value)[:40]}"
        )

    type_ = _normalise_type(reported_type)
    units = (reported_units or "").strip()

    if type_ in PRE_NORMALISED_TYPES:
        if units:
            return Normalisation(
                None,
                None,
                f"conflicting_type_unit:{reported_type}/{units}",
            )
        if value <= 0:
            return Normalisation(
                None, None, f"unparsable_value:{reported_value!s}"
            )
        return Normalisation(value, "pre_normalised", None)

    if not units:
        return Normalisation(None, None, "missing_unit")

    scale = MOLAR_SCALE.get(units)
    if scale is not None:
        if any(
            type_ == p or type_.startswith(p + " ") for p in NON_MOLAR_TYPES
        ):
            return Normalisation(
                None, None, f"conflicting_type_unit:{reported_type}/{units}"
            )
        if value <= 0:
            # log is undefined for non-positive activities — an upstream
            # data problem, rejected rather than clamped (never guessed).
            return Normalisation(
                None, None, f"unparsable_value:{str(reported_value)[:40]}"
            )
        return Normalisation(-math.log10(value * scale), "molar_conversion", None)
    return Normalisation(None, None, f"non_molar_unit:{units}")


def outcome_call(
    pactivity: float | None,
    reported_relation: str | None,
    classification: str | None,
    *,
    threshold: float = DEFAULT_CALL_THRESHOLD,
) -> str:
    """The ledger outcome under the call rule in force (decision 4).

    - an explicitly inactive-classified record is ``inactive`` (the
      source's own call stands on the record);
    - otherwise the call rule fires on the reported activity with the
      relation's bound semantics: point values decide both ways;
      ``<``/``≤``-bounds can only certify ``active``; ``>``/``≥``-bounds
      can only certify ``inactive`` (a ``> 100 µM`` record is inactive
      versus ``threshold=6.0``, never active);
    - everything else is ``inconclusive``.
    """
    if classification == "inactive":
        return "inactive"
    if pactivity is None:
        return "inconclusive"
    relation = (reported_relation or "=").strip() or "="
    # Unicode bound glyphs carry the ASCII semantics (design decision 5).
    relation = _RELATION_NORMALISED.get(relation, relation)
    if relation in POINT_RELATIONS:
        return "active" if pactivity >= threshold else "inactive"
    if relation in LOWER_BOUND_RELATIONS:
        return "active" if pactivity >= threshold else "inconclusive"
    if relation in UPPER_BOUND_RELATIONS:
        return "inactive" if pactivity < threshold else "inconclusive"
    return "inconclusive"
