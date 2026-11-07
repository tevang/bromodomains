"""Typed growth-vector analogue availability and strict offline replay."""

from __future__ import annotations

import json
import os
import re
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from bromodomain_triage.chemistry.standardise import INCHIKEY_RE

from .models import PromiscuityValidationError, fingerprint, without_fields

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_AVAILABILITY_PATH = REPO_ROOT / "data" / "promiscuity" / "zinc_availability.json"
AVAILABILITY_SCHEMA_VERSION = 1
AVAILABILITY_RULE_VERSION = "zinc22-cartblanche22-parent-offer-counts-v1"
SPACES = ("catalogue", "make_on_demand")
STATES = ("not_configured", "cache_miss", "failed", "incomplete", "complete")
AVAILABILITY_TOKEN_MAP = {
    "catalogue": "catalogue",
    "physical": "catalogue",
    "make_on_demand": "make_on_demand",
    "on_demand": "make_on_demand",
    "not_purchasable": "not_purchasable",
}
_BLOCKED_COMMITTED_KEYS = {
    "smiles", "source_smiles", "source_form", "parent_smiles", "molblock",
    "query_smiles", "query_variable", "query_structure", "structure",
    "in_house_alias", "internal_plate_well",
}
_RECORD_FIELDS = {
    "schema_version", "availability_record_id", "growth_vector_id", "state",
    "query", "request_hash", "response_hash", "source", "response", "counts",
    "failure_reason",
}


def growth_vector_id(context: Mapping[str, object]) -> str:
    """Stable identity over public vector context, never a confidential query."""

    _reject_blocked_keys(context, committed=True)
    required = {"kind", "seed_compound_id", "analogue_set"}
    if not required <= set(context):
        raise ValueError(f"growth-vector context requires {sorted(required)}")
    if not INCHIKEY_RE.match(str(context["seed_compound_id"])):
        raise ValueError("growth-vector public seed must be a full compound InChIKey")
    kind = context["kind"]
    if kind == "mmp":
        needed = {"binder_compound_id", "binder_variable", "transform_hash", "attachment"}
        if not needed <= set(context) or context["attachment"] != "[*:1]":
            raise ValueError("MMP vector requires public binder/transform/[*:1] context")
        if context["binder_compound_id"] != context["seed_compound_id"]:
            raise ValueError("MMP public binder and similarity seed differ")
    elif kind == "fallback":
        needed = {"nearest_analogue_compound_id", "no_mmp_reason"}
        if not needed <= set(context):
            raise ValueError("fallback vector requires public nearest analogue and no-MMP reason")
        if context["nearest_analogue_compound_id"] != context["seed_compound_id"]:
            raise ValueError("fallback analogue and similarity seed differ")
    else:
        raise ValueError("unknown growth-vector kind")
    return f"growth-{fingerprint(dict(context))[:24]}"


def make_query(
    context: Mapping[str, object],
    *,
    similarity: Mapping[str, object] | None = None,
    source_visibility: str = "public_fixture",
) -> dict:
    return {
        "growth_vector_context": deepcopy(dict(context)),
        "seed_compound_id": context["seed_compound_id"],
        "seed_source_visibility": source_visibility,
        "similarity": deepcopy(dict(similarity)) if similarity is not None else None,
        "requested_spaces": list(SPACES),
    }


def _base_record(
    context: Mapping[str, object],
    *,
    similarity: Mapping[str, object] | None,
    source_visibility: str,
) -> dict:
    query = make_query(context, similarity=similarity, source_visibility=source_visibility)
    request_hash = fingerprint(query)
    return {
        "schema_version": AVAILABILITY_SCHEMA_VERSION,
        "availability_record_id": f"availability-{request_hash[:24]}",
        "growth_vector_id": growth_vector_id(context),
        "query": query,
        "request_hash": request_hash,
    }


def unavailable_record(
    context: Mapping[str, object],
    *,
    reason: str = "mcp-zinc not configured",
    state: str = "not_configured",
    source_visibility: str = "public_fixture",
) -> dict:
    if state not in {"not_configured", "cache_miss", "failed", "incomplete"}:
        raise ValueError("unavailable_record requires an unavailable/incomplete state")
    record = _base_record(
        context, similarity=None, source_visibility=source_visibility
    )
    record.update({
        "state": state,
        "response_hash": None,
        "source": {
            "service": "mcp-zinc",
            "product": None,
            "server": None,
            "operations": None,
            "retrieved_at": None,
            "egress_decision": "offline; no service invocation",
            "terms": "No live response; ZINC22/CartBlanche22 provider terms not retrieved.",
        },
        "response": None,
        "counts": None,
        "failure_reason": reason,
    })
    return record


def _validate_similarity(config: object) -> list[str]:
    errors: list[str] = []
    if not isinstance(config, Mapping):
        return ["similarity must be an explicit configuration mapping for complete records"]
    for field in ("algorithm", "request_schema_version", "response_schema_version"):
        if not isinstance(config.get(field), str) or not str(config[field]).strip():
            errors.append(f"similarity.{field} is required")
    threshold = config.get("threshold")
    if not isinstance(threshold, (int, float)) or isinstance(threshold, bool) or not 0 <= threshold <= 1:
        errors.append("similarity.threshold must be a number between 0 and 1")
    for field in ("result_limit", "page_limit"):
        if not isinstance(config.get(field), int) or isinstance(config.get(field), bool) or config[field] < 1:
            errors.append(f"similarity.{field} must be a positive integer")
    return errors


def _valid_timestamp(value: object) -> bool:
    if not isinstance(value, str) or not value.strip():
        return False
    try:
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return False
    return parsed.tzinfo is not None and parsed.utcoffset() is not None


def _reject_blocked_keys(value: object, *, committed: bool) -> None:
    if isinstance(value, Mapping):
        for key, item in value.items():
            if committed and str(key) in _BLOCKED_COMMITTED_KEYS:
                raise PromiscuityValidationError(f"committed availability artifact contains confidential/structure key {key!r}")
            _reject_blocked_keys(item, committed=committed)
    elif isinstance(value, (list, tuple)):
        for item in value:
            _reject_blocked_keys(item, committed=committed)


def compute_availability_counts(
    response: Mapping[str, object],
    *,
    seed_compound_id: str,
) -> dict:
    """Recompute standardised-parent counts and suppliers independently."""

    by_parent_space: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    suppliers: dict[str, set[str]] = {"catalogue": set(), "make_on_demand": set()}
    seen_candidate_parents: dict[str, str] = {}
    for candidate in response.get("candidates", []):
        candidate_id = str(candidate["candidate_id"])
        parent = candidate.get("parent_compound_id")
        if not isinstance(parent, str) or not INCHIKEY_RE.match(parent):
            raise PromiscuityValidationError(f"{candidate_id}: unresolved candidate parent")
        if seen_candidate_parents.setdefault(candidate_id, parent) != parent:
            raise PromiscuityValidationError(f"{candidate_id}: contradictory candidate parent identities")
        if candidate.get("supplier_resolution_terminal") is not True:
            raise PromiscuityValidationError(f"{candidate_id}: supplier resolution is nonterminal")
        for offer in candidate.get("offers", []):
            availability = offer.get("availability")
            if availability not in {*SPACES, "not_purchasable"}:
                raise PromiscuityValidationError(f"{candidate_id}: unknown availability token {availability!r}")
            if offer.get("terminal") is not True:
                raise PromiscuityValidationError(f"{candidate_id}: nonterminal supplier offer")
            if not isinstance(offer.get("current"), bool):
                raise PromiscuityValidationError(f"{candidate_id}: supplier offer current flag must be boolean")
            supplier = offer.get("supplier_id")
            offer_id = offer.get("offer_id")
            if not isinstance(supplier, str) or not supplier.strip() or not isinstance(offer_id, str) or not offer_id.strip():
                raise PromiscuityValidationError(f"{candidate_id}: supplier offer needs supplier/offer identifiers")
            if availability not in SPACES or offer.get("current") is not True or parent == seed_compound_id:
                continue
            by_parent_space[parent][availability].add(supplier)
            suppliers[availability].add(supplier)
    catalogue = {parent for parent, spaces in by_parent_space.items() if spaces["catalogue"]}
    on_demand = {parent for parent, spaces in by_parent_space.items() if spaces["make_on_demand"]}
    union = catalogue | on_demand
    overlap = catalogue & on_demand
    return {
        "catalogue_count": len(catalogue),
        "make_on_demand_count": len(on_demand),
        "overlap_count": len(overlap),
        "distinct_union_count": len(union),
        "catalogue_parent_ids": sorted(catalogue),
        "make_on_demand_parent_ids": sorted(on_demand),
        "overlap_parent_ids": sorted(overlap),
        "distinct_union_parent_ids": sorted(union),
        "catalogue_supplier_ids": sorted(suppliers["catalogue"]),
        "make_on_demand_supplier_ids": sorted(suppliers["make_on_demand"]),
        "count_rule_version": AVAILABILITY_RULE_VERSION,
    }


def validate_availability_record(
    record: Mapping[str, object],
    *,
    committed: bool = True,
) -> list[str]:
    errors: list[str] = []
    if not isinstance(record, Mapping):
        return ["record must be a mapping"]
    unknown = set(record) - _RECORD_FIELDS
    if unknown:
        errors.append(f"unknown record field(s): {sorted(unknown)}")
    if record.get("schema_version") != AVAILABILITY_SCHEMA_VERSION:
        errors.append(f"schema_version must be {AVAILABILITY_SCHEMA_VERSION}")
    if record.get("state") not in STATES:
        errors.append(f"unsupported availability state {record.get('state')!r}")
    state = str(record.get("state"))
    query = record.get("query")
    if not isinstance(query, Mapping):
        return errors + ["query must be a mapping"]
    try:
        _reject_blocked_keys(record, committed=committed)
        context = query["growth_vector_context"]
        expected_growth = growth_vector_id(context)
        if record.get("growth_vector_id") != expected_growth:
            errors.append("growth_vector_id does not match public vector context")
        if query.get("seed_compound_id") != context.get("seed_compound_id"):
            errors.append("query seed differs from vector context")
        if query.get("requested_spaces") != list(SPACES):
            errors.append("requested_spaces must cover catalogue and make_on_demand")
        expected_request_hash = fingerprint(query)
        if record.get("request_hash") != expected_request_hash:
            errors.append("request_hash drift or query/vector mismatch")
        expected_id = f"availability-{expected_request_hash[:24]}"
        if record.get("availability_record_id") != expected_id:
            errors.append("availability_record_id does not match request fingerprint")
    except (KeyError, TypeError, ValueError, PromiscuityValidationError) as exc:
        errors.append(f"query validation failed: {exc}")
        context = {}
    visibility = query.get("seed_source_visibility")
    if visibility not in {"public_fixture", "synthetic", "private"}:
        errors.append("seed_source_visibility must be public_fixture, synthetic or private")
    if committed and visibility != "public_fixture":
        errors.append("committed availability records require public_fixture seed provenance")
    source = record.get("source")
    if not isinstance(source, Mapping):
        errors.append("source provenance is required")
        source = {}
    if source.get("service") != "mcp-zinc":
        errors.append("source.service must be mcp-zinc")
    for field in ("egress_decision", "terms"):
        if not isinstance(source.get(field), str) or not source[field].strip():
            errors.append(f"source.{field} provenance is required")
    response = record.get("response")
    response_hash = record.get("response_hash")
    if response is None:
        if response_hash is not None:
            errors.append("response_hash must be null without a response")
    elif not isinstance(response, Mapping):
        errors.append("response must be a mapping or null")
    elif response_hash != fingerprint(response):
        errors.append("response_hash drift")
    counts = record.get("counts")
    if state == "complete":
        if record.get("failure_reason") is not None:
            errors.append("complete record cannot carry a failure reason")
        errors.extend(_validate_similarity(query.get("similarity")))
        if source.get("product") != "ZINC22/CartBlanche22":
            errors.append("complete source product must be ZINC22/CartBlanche22")
        if not isinstance(source.get("server"), str) or not source["server"].strip():
            errors.append("complete source server is required")
        if not _valid_timestamp(source.get("retrieved_at")):
            errors.append("complete source retrieval timestamp must be timezone-aware ISO-8601")
        operations = source.get("operations")
        if not isinstance(operations, Mapping) or set(operations) != {"similarity", "supplier"}:
            errors.append("complete source operations require similarity and supplier metadata")
        else:
            for name, operation in operations.items():
                if not isinstance(operation, Mapping) or any(not isinstance(operation.get(field), str) or not operation[field].strip() for field in ("name", "version", "request_schema_version", "response_schema_version")):
                    errors.append(f"{name} operation needs explicit name/version/request/response schema")
            similarity_config = query.get("similarity")
            similarity_operation = operations.get("similarity")
            if isinstance(similarity_config, Mapping) and isinstance(similarity_operation, Mapping):
                for field in ("request_schema_version", "response_schema_version"):
                    if similarity_config.get(field) != similarity_operation.get(field):
                        errors.append(f"similarity {field} disagrees with source operation metadata")
        if not isinstance(response, Mapping):
            errors.append("complete response is required")
        else:
            if response.get("pages_complete") is not True or response.get("supplier_resolution_complete") is not True:
                errors.append("complete response requires terminal pages and supplier resolution")
            similarity_config = query.get("similarity")
            page_count = response.get("page_count")
            if (
                not isinstance(page_count, int) or isinstance(page_count, bool) or page_count < 1
                or not isinstance(similarity_config, Mapping)
                or not isinstance(similarity_config.get("page_limit"), int)
                or page_count > similarity_config["page_limit"]
            ):
                errors.append("complete response page_count is absent, invalid, or exceeds page_limit")
            candidates = response.get("candidates")
            if (
                not isinstance(candidates, list)
                or not isinstance(similarity_config, Mapping)
                or not isinstance(similarity_config.get("result_limit"), int)
                or len(candidates) > similarity_config["result_limit"]
            ):
                errors.append("complete response candidates are missing or exceed result_limit")
            try:
                recomputed = compute_availability_counts(response, seed_compound_id=str(context["seed_compound_id"]))
                if counts != recomputed:
                    errors.append("counts drift from recomputed candidate parent/supplier maps")
            except (KeyError, TypeError, ValueError, PromiscuityValidationError) as exc:
                errors.append(f"complete response invalid: {exc}")
    else:
        if counts is not None:
            errors.append("unavailable/incomplete states must have null counts")
        if not isinstance(record.get("failure_reason"), str) or not str(record["failure_reason"]).strip():
            errors.append("unavailable/incomplete state needs a failure reason")
        if query.get("similarity") is not None:
            errors.extend(_validate_similarity(query.get("similarity")))
        if state in {"not_configured", "cache_miss"} and response is not None:
            errors.append("not-configured/cache-miss records cannot carry a service response")
        if state in {"failed", "incomplete"} and query.get("similarity") is not None:
            if source.get("product") != "ZINC22/CartBlanche22":
                errors.append("service failure/incomplete source product must be ZINC22/CartBlanche22")
            if not isinstance(source.get("server"), str) or not source["server"].strip():
                errors.append("service failure/incomplete source server is required")
            if not _valid_timestamp(source.get("retrieved_at")):
                errors.append("service failure/incomplete retrieval timestamp must be timezone-aware ISO-8601")
            operations = source.get("operations")
            if not isinstance(operations, Mapping) or set(operations) != {"similarity", "supplier"}:
                errors.append("service failure/incomplete source operations require similarity and supplier metadata")
        if isinstance(response, Mapping):
            # Partial diagnostics are allowed but can never acquire counts silently.
            if not isinstance(response.get("candidates", []), list):
                errors.append("partial response candidates must be a list")
    return errors


def complete_record(
    context: Mapping[str, object],
    *,
    similarity: Mapping[str, object],
    source: Mapping[str, object],
    response: Mapping[str, object],
    source_visibility: str = "synthetic",
) -> dict:
    record = _base_record(
        context, similarity=similarity, source_visibility=source_visibility
    )
    response_copy = deepcopy(dict(response))
    record.update({
        "state": "complete",
        "response_hash": fingerprint(response_copy),
        "source": deepcopy(dict(source)),
        "response": response_copy,
        "counts": compute_availability_counts(
            response_copy, seed_compound_id=str(context["seed_compound_id"])
        ),
        "failure_reason": None,
    })
    return record


def failed_record(
    context: Mapping[str, object],
    *,
    similarity: Mapping[str, object],
    source: Mapping[str, object],
    reason: str,
    state: str = "failed",
    response: Mapping[str, object] | None = None,
    source_visibility: str = "synthetic",
) -> dict:
    if state not in {"failed", "incomplete"}:
        raise ValueError("failed_record state must be failed or incomplete")
    record = _base_record(context, similarity=similarity, source_visibility=source_visibility)
    response_copy = deepcopy(dict(response)) if response is not None else None
    record.update({
        "state": state,
        "response_hash": fingerprint(response_copy) if response_copy is not None else None,
        "source": deepcopy(dict(source)),
        "response": response_copy,
        "counts": None,
        "failure_reason": reason,
    })
    return record


@dataclass(frozen=True)
class GrowthVectorAvailability:
    growth_vector_id: str
    availability_record_id: str
    state: str
    status: str
    failure_reason: str | None
    catalogue_count: int | None
    make_on_demand_count: int | None
    overlap_count: int | None
    distinct_union_count: int | None
    catalogue_supplier_ids: tuple[str, ...]
    make_on_demand_supplier_ids: tuple[str, ...]
    source_record: Mapping[str, object]

    @classmethod
    def from_record(cls, record: Mapping[str, object]) -> GrowthVectorAvailability:
        committed = record.get("query", {}).get("seed_source_visibility") == "public_fixture"
        errors = validate_availability_record(record, committed=committed)
        if errors:
            raise PromiscuityValidationError("availability record rejected:\n" + "\n".join(errors))
        state = str(record["state"])
        reason = str(record["failure_reason"]) if record["failure_reason"] is not None else None
        counts = record["counts"] if record["state"] == "complete" else None
        if state == "complete":
            status = "available" if counts["distinct_union_count"] > 0 else "synthesis-required"
        elif state == "incomplete":
            status = f"availability-incomplete: {reason}"
        else:
            status = f"availability-unavailable: {reason}"
        return cls(
            growth_vector_id=str(record["growth_vector_id"]),
            availability_record_id=str(record["availability_record_id"]),
            state=state,
            status=status,
            failure_reason=reason,
            catalogue_count=None if counts is None else counts["catalogue_count"],
            make_on_demand_count=None if counts is None else counts["make_on_demand_count"],
            overlap_count=None if counts is None else counts["overlap_count"],
            distinct_union_count=None if counts is None else counts["distinct_union_count"],
            catalogue_supplier_ids=() if counts is None else tuple(counts["catalogue_supplier_ids"]),
            make_on_demand_supplier_ids=() if counts is None else tuple(counts["make_on_demand_supplier_ids"]),
            source_record=deepcopy(dict(record)),
        )


def validate_rendered_availability(availability: GrowthVectorAvailability) -> None:
    expected = GrowthVectorAvailability.from_record(availability.source_record)
    if expected != availability:
        raise PromiscuityValidationError("rendered availability contradicts its validated source record")


def _read_document(path: str | Path) -> dict:
    try:
        document = json.loads(Path(path).read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise PromiscuityValidationError(f"{path}: malformed availability JSON") from exc
    if not isinstance(document, dict):
        raise PromiscuityValidationError("availability store root must be an object")
    if document.get("schema_version") != AVAILABILITY_SCHEMA_VERSION or set(document) != {"schema_version", "records"}:
        raise PromiscuityValidationError("unsupported availability store schema")
    if not isinstance(document["records"], dict):
        raise PromiscuityValidationError("availability records must be keyed by record ID")
    return document


def read_availability_store(
    path: str | Path = DEFAULT_AVAILABILITY_PATH,
    *,
    committed: bool = True,
) -> dict[str, dict]:
    document = _read_document(path)
    records: dict[str, dict] = {}
    errors: list[str] = []
    for key, record in document["records"].items():
        if not isinstance(record, dict):
            errors.append(f"{key}: record must be an object")
            continue
        errors.extend(f"{key}: {error}" for error in validate_availability_record(record, committed=committed))
        if key != record.get("availability_record_id"):
            errors.append(f"{key}: key differs from availability_record_id")
        if key in records:
            errors.append(f"duplicate record {key}")
        records[key] = record
    if errors:
        raise PromiscuityValidationError("availability store rejected:\n" + "\n".join(errors))
    return records


def write_availability_store(
    records: Iterable[Mapping[str, object]],
    path: str | Path = DEFAULT_AVAILABILITY_PATH,
    *,
    committed: bool = True,
) -> dict[str, dict]:
    keyed: dict[str, dict] = {}
    errors: list[str] = []
    for index, record in enumerate(records):
        if not isinstance(record, Mapping):
            errors.append(f"record {index}: record must be a mapping")
            continue
        errors.extend(validate_availability_record(record, committed=committed))
        key = str(record.get("availability_record_id"))
        if key in keyed:
            errors.append(f"duplicate availability_record_id {key}")
        keyed[key] = deepcopy(dict(record))
    if errors:
        raise PromiscuityValidationError("availability write rejected; nothing written:\n" + "\n".join(errors))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps({"schema_version": AVAILABILITY_SCHEMA_VERSION, "records": {key: keyed[key] for key in sorted(keyed)}}, indent=2, sort_keys=True) + "\n"
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
        os.chmod(temporary, 0o644)
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise
    return keyed


def availability_for_context(
    records: Mapping[str, Mapping[str, object]],
    context: Mapping[str, object],
) -> GrowthVectorAvailability:
    vector_id = growth_vector_id(context)
    matches = [record for record in records.values() if record.get("growth_vector_id") == vector_id]
    if not matches:
        return GrowthVectorAvailability.from_record(unavailable_record(
            context,
            state="cache_miss",
            reason="mcp-zinc cache miss",
            source_visibility=str(context.get("source_visibility", "public_fixture")),
        ))
    if len(matches) != 1:
        raise PromiscuityValidationError(f"{vector_id}: ambiguous availability records")
    record = matches[0]
    query = record.get("query", {})
    if query.get("growth_vector_context") != dict(context):
        raise PromiscuityValidationError("availability query/vector context mismatch")
    return GrowthVectorAvailability.from_record(record)


__all__ = [
    "AVAILABILITY_RULE_VERSION", "AVAILABILITY_SCHEMA_VERSION", "AVAILABILITY_TOKEN_MAP",
    "DEFAULT_AVAILABILITY_PATH", "GrowthVectorAvailability", "SPACES", "STATES",
    "availability_for_context", "complete_record", "compute_availability_counts",
    "failed_record", "growth_vector_id", "make_query", "read_availability_store", "unavailable_record",
    "validate_availability_record", "validate_rendered_availability",
    "write_availability_store",
]
