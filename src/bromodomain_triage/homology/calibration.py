"""Observed paired-screen calibration; never synthesise missing observations."""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

from bromodomain_triage.ledger.validation import INCHIKEY_RE

from .artefacts import (
    CALIBRATION_RULE_VERSION,
    CALIBRATION_STATUS_SCHEMA_VERSION,
    awaiting_calibration_status,
    canonical_json,
    sha256_text,
    validate_calibration_status,
    write_json,
)
from .errors import CalibrationError

ORGANISMS = ("Candida albicans", "Candida auris")
COMPARATORS = {
    ">=": lambda value, threshold: value >= threshold,
    ">": lambda value, threshold: value > threshold,
    "<=": lambda value, threshold: value <= threshold,
    "<": lambda value, threshold: value < threshold,
    "==": lambda value, threshold: value == threshold,
}


def _finite_number(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _required_nonempty(row: Mapping[str, object], field: str) -> str:
    value = row.get(field)
    if not isinstance(value, str) or not value:
        raise CalibrationError(f"observation {field} must be a non-empty string")
    return value


def derive_hit_call(observation: Mapping[str, object]) -> tuple[str | None, str | None]:
    """Derive active/inactive solely from a definitive continuous observation.

    Returns ``(hit_call, exclusion_reason)``. Only one is non-null. Missing
    observations and threshold pairs remain separate, never become inactive.
    """
    eligible = observation.get("definitive_call_eligible")
    if not isinstance(eligible, bool):
        raise CalibrationError("definitive_call_eligible must be explicitly true or false")
    value = observation.get("value")
    units = observation.get("units")
    if not eligible or not _finite_number(value) or not isinstance(units, str) or not units:
        return None, "inconclusive"
    threshold = observation.get("threshold_value")
    comparator = observation.get("threshold_comparator")
    if threshold is None and comparator is None:
        return None, "threshold_missing"
    if not _finite_number(threshold) or not isinstance(comparator, str) or not comparator:
        return None, "threshold_missing"
    if comparator not in COMPARATORS:
        raise CalibrationError(f"unsupported threshold comparator: {comparator!r}")
    return ("active" if COMPARATORS[comparator](float(value), float(threshold)) else "inactive"), None


def summarize_paired_screen(
    *,
    pair_id: str,
    similarity: float,
    library_id: str,
    source_target_domain_id: str,
    claimed_target_domain_id: str,
    observations: Iterable[Mapping[str, object]],
    whole_domain_context: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Paired hit-call agreement and all exclusion/2×2 counts for one candidate."""
    if not pair_id:
        raise CalibrationError("calibration candidate requires a stable pair_id")
    if not _finite_number(similarity) or not 0.0 <= similarity <= 1.0:
        raise CalibrationError("candidate transfer similarity must be finite in [0,1]")
    for label, value in (
        ("library_id", library_id),
        ("source_target_domain_id", source_target_domain_id),
        ("claimed_target_domain_id", claimed_target_domain_id),
    ):
        if not isinstance(value, str) or not value:
            raise CalibrationError(f"candidate {label} must be a non-empty string")

    indexed: dict[str, dict[str, Mapping[str, object]]] = {}
    calls: dict[str, dict[str, tuple[str | None, str | None]]] = {}
    excluded_scope = {"mismatched_library": set(), "mismatched_domain": set()}
    observed_row_count = 0
    seen_rows = set()
    for observation in observations:
        observed_row_count += 1
        compound_id = _required_nonempty(observation, "compound_id")
        if INCHIKEY_RE.fullmatch(compound_id) is None:
            raise CalibrationError(f"compound_id is not a standardised InChIKey: {compound_id!r}")
        organism = _required_nonempty(observation, "organism")
        if organism not in ORGANISMS:
            raise CalibrationError(f"paired screen organism must be one of {ORGANISMS}: {organism!r}")
        row_library = _required_nonempty(observation, "library_id")
        row_source = _required_nonempty(observation, "source_target_domain_id")
        row_claimed = _required_nonempty(observation, "claimed_target_domain_id")
        key = (compound_id, organism, row_library, row_source, row_claimed)
        if key in seen_rows:
            raise CalibrationError(f"duplicate paired-screen observation identity: {key}")
        seen_rows.add(key)
        call, exclusion = derive_hit_call(observation)
        if row_library != library_id:
            excluded_scope["mismatched_library"].add(key)
        if (row_source, row_claimed) != (source_target_domain_id, claimed_target_domain_id):
            excluded_scope["mismatched_domain"].add(key)
        if row_library != library_id or (row_source, row_claimed) != (
            source_target_domain_id, claimed_target_domain_id,
        ):
            continue
        indexed.setdefault(compound_id, {})[organism] = observation
        calls.setdefault(compound_id, {})[organism] = (call, exclusion)

    both_active = both_inactive = 0
    source_active_target_inactive = source_inactive_target_active = 0
    paired_inconclusive: set[str] = set()
    threshold_missing: set[str] = set()
    unpaired: set[str] = set()
    definitive_compounds = []
    albicans_active = albicans_inactive = auris_active = auris_inactive = 0
    for compound_id in sorted(indexed):
        organisms = indexed[compound_id]
        if set(organisms) != set(ORGANISMS):
            unpaired.add(compound_id)
            continue
        albicans_call, albicans_exclusion = calls[compound_id][ORGANISMS[0]]
        auris_call, auris_exclusion = calls[compound_id][ORGANISMS[1]]
        exclusions = {albicans_exclusion, auris_exclusion}
        if "inconclusive" in exclusions:
            paired_inconclusive.add(compound_id)
        if "threshold_missing" in exclusions:
            threshold_missing.add(compound_id)
        if exclusions != {None}:
            continue
        if albicans_call is None or auris_call is None:
            raise CalibrationError("derived hit-call exclusion is not classified")
        definitive_compounds.append(compound_id)
        if albicans_call == "active":
            albicans_active += 1
        else:
            albicans_inactive += 1
        if auris_call == "active":
            auris_active += 1
        else:
            auris_inactive += 1
        if albicans_call == auris_call == "active":
            both_active += 1
        elif albicans_call == auris_call == "inactive":
            both_inactive += 1
        elif albicans_call == "active":
            source_active_target_inactive += 1
        else:
            source_inactive_target_active += 1

    numerator = both_active + both_inactive
    denominator = len(definitive_compounds)
    one_active_one_inactive = source_active_target_inactive + source_inactive_target_active
    if numerator + one_active_one_inactive != denominator:
        raise CalibrationError("internal paired 2x2 count does not equal its denominator")
    return {
        "pair_id": pair_id,
        "similarity": similarity,
        "library_id": library_id,
        "source_target_domain_id": source_target_domain_id,
        "claimed_target_domain_id": claimed_target_domain_id,
        "organisms": list(ORGANISMS),
        "observed_row_count": observed_row_count,
        "paired_definitive_count": denominator,
        "agreement_numerator": numerator,
        "agreement": numerator / denominator if denominator else None,
        "both_active": both_active,
        "both_inactive": both_inactive,
        "source_active_target_inactive": source_active_target_inactive,
        "source_inactive_target_active": source_inactive_target_active,
        "one_active_one_inactive": one_active_one_inactive,
        "Candida albicans_active": albicans_active,
        "Candida albicans_inactive": albicans_inactive,
        "Candida auris_active": auris_active,
        "Candida auris_inactive": auris_inactive,
        "unpaired_compound_count": len(unpaired),
        "unpaired_compound_ids": sorted(unpaired),
        "paired_inconclusive_compound_count": len(paired_inconclusive),
        "paired_inconclusive_compound_ids": sorted(paired_inconclusive),
        "threshold_missing_compound_count": len(threshold_missing),
        "threshold_missing_compound_ids": sorted(threshold_missing),
        "mismatched_library_observation_count": len(excluded_scope["mismatched_library"]),
        "mismatched_domain_observation_count": len(excluded_scope["mismatched_domain"]),
        "paired_definitive_compound_ids": definitive_compounds,
        "whole_domain_context": dict(whole_domain_context) if whole_domain_context is not None else None,
    }


def build_calibration_status(candidates: Iterable[Mapping[str, Any]]) -> dict[str, Any]:
    """Select the highest-similarity real observed anchor deterministically."""
    rows = [dict(row) for row in candidates]
    if not rows:
        return awaiting_calibration_status()
    pair_ids = [row.get("pair_id") for row in rows]
    if len(pair_ids) != len(set(pair_ids)) or any(not isinstance(value, str) or not value for value in pair_ids):
        raise CalibrationError("calibration candidates require unique stable pair_id values")
    rows.sort(key=lambda row: row["pair_id"])
    eligible = [
        row for row in rows
        if _finite_number(row.get("similarity"))
        and 0.0 < row["similarity"] <= 1.0
        and isinstance(row.get("paired_definitive_count"), int)
        and row["paired_definitive_count"] > 0
        and _finite_number(row.get("agreement"))
    ]
    if not eligible:
        raise CalibrationError(
            "calibration_anchor_unavailable:no candidate has similarity>0 and nonzero denominator"
        )
    anchor = dict(min(eligible, key=lambda row: (-row["similarity"], row["pair_id"])))
    anchor["anchor_numerator"] = anchor["agreement_numerator"]
    anchor["anchor_denominator"] = anchor["paired_definitive_count"]
    anchor["formula_version"] = CALIBRATION_RULE_VERSION
    calibration_id = "paired-orthologue-one-anchor-v1:" + sha256_text(canonical_json({
        "rule_version": CALIBRATION_RULE_VERSION,
        "candidates": rows,
    }))
    document = {
        "schema_version": CALIBRATION_STATUS_SCHEMA_VERSION,
        "status": "calibrated",
        "rule_version": CALIBRATION_RULE_VERSION,
        "reason": "observed paired Candida albicans/Candida auris hit-call agreement",
        "organisms": list(ORGANISMS),
        "calibration_id": calibration_id,
        "anchor": anchor,
        "candidates": rows,
    }
    validate_calibration_status(document)
    return document


def scale_confidence(status: Mapping[str, Any], similarity: float) -> dict[str, Any]:
    """Conservative ``A0*S/S0`` below the anchor, capped at ``A0`` above it."""
    validate_calibration_status(status)
    if status["status"] != "calibrated":
        raise CalibrationError("no observed calibration anchor is available while awaiting_paired_screen")
    if not _finite_number(similarity) or not 0.0 <= similarity <= 1.0:
        raise CalibrationError("similarity to scale must be finite in [0,1]")
    anchor = status["anchor"]
    anchor_similarity = anchor["similarity"]
    agreement = anchor["agreement"]
    if (
        not _finite_number(anchor_similarity)
        or not 0.0 < anchor_similarity <= 1.0
        or not _finite_number(agreement)
        or not 0.0 <= agreement <= 1.0
    ):
        raise CalibrationError("observed calibration anchor is invalid")
    value = (
        agreement if similarity >= anchor_similarity
        else agreement * similarity / anchor_similarity
    )
    return {
        "calibration_id": status["calibration_id"],
        "confidence_value": value,
        "similarity": similarity,
        "anchor_pair_id": anchor["pair_id"],
        "anchor_similarity": anchor_similarity,
        "anchor_agreement": agreement,
        "anchor_numerator": anchor.get("agreement_numerator", anchor.get("anchor_numerator")),
        "anchor_denominator": anchor.get(
            "paired_definitive_count", anchor.get("anchor_denominator"),
        ),
        "formula_version": CALIBRATION_RULE_VERSION,
        "formula": "A0 if S>=S0 else A0*S/S0",
        "library_id": anchor["library_id"],
        "source_target_domain_id": anchor["source_target_domain_id"],
        "claimed_target_domain_id": anchor["claimed_target_domain_id"],
    }


def write_calibration_status(
    document: Mapping[str, Any],
    path: str | Path = "data/homology/calibration_status.json",
) -> bytes:
    return write_json(path, document, validate_calibration_status)
