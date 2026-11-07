"""Injected, versioned ``mcp-zinc`` boundary; no guessed REST/MCP operations.

Default triage code never constructs this adapter's client. Live operations,
schemas and version metadata must be supplied by an actually configured or
discovered client. Serialized/injected responses in tests are synthetic.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Protocol

from bromodomain_triage.chemistry.errors import StandardisationError
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.ingest.confidential import assert_egress_allowed
from bromodomain_triage.chemistry import CompoundRegistry

from .availability import (
    AVAILABILITY_TOKEN_MAP,
    SPACES,
    complete_record,
    failed_record,
    growth_vector_id,
)
from .models import PromiscuityValidationError


@dataclass(frozen=True)
class SimilarityConfig:
    algorithm: str
    threshold: float
    result_limit: int
    page_limit: int

    def as_dict(self, config: MCPZincConfig) -> dict:
        if not self.algorithm.strip():
            raise ValueError("similarity algorithm is required")
        if not 0 <= self.threshold <= 1:
            raise ValueError("similarity threshold must be between zero and one")
        if min(self.result_limit, self.page_limit) < 1:
            raise ValueError("similarity result/page limits must be positive")
        return {
            "algorithm": self.algorithm,
            "threshold": self.threshold,
            "result_limit": self.result_limit,
            "page_limit": self.page_limit,
            "request_schema_version": config.similarity_request_schema_version,
            "response_schema_version": config.similarity_response_schema_version,
        }


@dataclass(frozen=True)
class MCPZincConfig:
    """Discovery/supplied operation metadata; there are no built-in names."""

    server: str
    service_version: str
    similarity_operation: str
    supplier_operation: str
    similarity_request_schema_version: str
    similarity_response_schema_version: str
    supplier_request_schema_version: str
    supplier_response_schema_version: str

    def validate(self) -> None:
        for value in (
            self.server, self.service_version, self.similarity_operation,
            self.supplier_operation, self.similarity_request_schema_version,
            self.similarity_response_schema_version, self.supplier_request_schema_version,
            self.supplier_response_schema_version,
        ):
            if not isinstance(value, str) or not value.strip():
                raise ValueError("configured mcp-zinc operation/version metadata cannot be empty")

    def source(self, *, retrieved_at: str, egress_decision: str, terms: str) -> dict:
        self.validate()
        return {
            "service": "mcp-zinc",
            "product": "ZINC22/CartBlanche22",
            "server": self.server,
            "operations": {
                "similarity": {
                    "name": self.similarity_operation,
                    "version": self.service_version,
                    "request_schema_version": self.similarity_request_schema_version,
                    "response_schema_version": self.similarity_response_schema_version,
                },
                "supplier": {
                    "name": self.supplier_operation,
                    "version": self.service_version,
                    "request_schema_version": self.supplier_request_schema_version,
                    "response_schema_version": self.supplier_response_schema_version,
                },
            },
            "retrieved_at": retrieved_at,
            "egress_decision": egress_decision,
            "terms": terms,
        }


class ZincClient(Protocol):
    """Narrow injected operation invoker, not an advertised host resource."""

    def invoke(
        self,
        operation: str,
        request: Mapping[str, object],
        *,
        request_schema_version: str,
        response_schema_version: str,
    ) -> Mapping[str, object]: ...


@dataclass(frozen=True)
class LiveZincQuery:
    context: Mapping[str, object]
    seed_structure_or_id: str
    # Private is the safe live default; committed stores reject this visibility.
    source_visibility: str = "private"


class IncompleteZincResponse(ValueError):
    pass


def _require_schema(response: Mapping[str, object], expected: str) -> None:
    if response.get("schema_version") != expected:
        raise IncompleteZincResponse(
            f"response schema {response.get('schema_version')!r} != {expected!r}"
        )


def _normalise_candidates(
    response: Mapping[str, object],
    config: MCPZincConfig,
    similarity: SimilarityConfig,
) -> tuple[list[dict], int]:
    _require_schema(response, config.similarity_response_schema_version)
    if response.get("truncated") is True:
        raise IncompleteZincResponse("similarity result is truncated")
    pages = response.get("pages")
    if not isinstance(pages, list) or not pages or len(pages) > similarity.page_limit:
        raise IncompleteZincResponse("similarity pages are missing or exceed page_limit")
    by_candidate: dict[str, dict] = {}
    for index, page in enumerate(pages):
        if not isinstance(page, Mapping) or page.get("page_index") != index:
            raise IncompleteZincResponse("similarity page indices are not contiguous from zero")
        expected_terminal = index == len(pages) - 1
        if page.get("terminal") is not expected_terminal:
            raise IncompleteZincResponse("only the final similarity page may be terminal, and it must terminate")
        candidates = page.get("candidates")
        if not isinstance(candidates, list):
            raise IncompleteZincResponse("similarity page candidates are missing")
        for raw in candidates:
            if not isinstance(raw, Mapping) or not isinstance(raw.get("candidate_id"), str) or not raw["candidate_id"].strip():
                raise IncompleteZincResponse("candidate public identifier is missing")
            candidate_id = raw["candidate_id"]
            try:
                parent = standardise_structure(str(raw["source_smiles"]))
            except (StandardisationError, TypeError, ValueError) as exc:
                raise IncompleteZincResponse(f"{candidate_id}: candidate structure cannot be standardised") from exc
            existing = by_candidate.get(candidate_id)
            normalized = {
                "candidate_id": candidate_id,
                "parent_compound_id": parent.inchikey,
            }
            if existing is not None and existing != normalized:
                raise IncompleteZincResponse(f"{candidate_id}: duplicate candidate identity differs")
            by_candidate[candidate_id] = normalized
    if len(by_candidate) > similarity.result_limit:
        raise IncompleteZincResponse("similarity candidates exceed result_limit")
    return [by_candidate[key] for key in sorted(by_candidate)], len(pages)


def _normalise_suppliers(
    response: Mapping[str, object],
    config: MCPZincConfig,
    candidates: Sequence[Mapping[str, object]],
) -> list[dict]:
    _require_schema(response, config.supplier_response_schema_version)
    if response.get("terminal") is not True or response.get("unresolved_candidate_ids"):
        raise IncompleteZincResponse("supplier resolution is nonterminal or unresolved")
    results = response.get("results")
    if not isinstance(results, list):
        raise IncompleteZincResponse("supplier results are missing")
    expected_ids = {str(candidate["candidate_id"]) for candidate in candidates}
    result_ids: set[str] = set()
    merged: dict[str, dict] = {
        str(candidate["candidate_id"]): {
            **dict(candidate),
            "offers": [],
            "supplier_resolution_terminal": True,
        }
        for candidate in candidates
    }
    for raw in results:
        if not isinstance(raw, Mapping) or raw.get("candidate_id") not in expected_ids:
            raise IncompleteZincResponse("supplier result has an unknown candidate ID")
        candidate_id = str(raw["candidate_id"])
        result_ids.add(candidate_id)
        offers = raw.get("offers")
        if not isinstance(offers, list):
            raise IncompleteZincResponse(f"{candidate_id}: supplier offers are malformed")
        for offer in offers:
            if not isinstance(offer, Mapping):
                raise IncompleteZincResponse(f"{candidate_id}: malformed supplier offer")
            token = offer.get("availability")
            if token not in AVAILABILITY_TOKEN_MAP:
                raise IncompleteZincResponse(f"{candidate_id}: unknown availability token {token!r}")
            availability = AVAILABILITY_TOKEN_MAP[str(token)]
            supplier = offer.get("supplier_id")
            offer_id = offer.get("offer_id")
            current = offer.get("current")
            terminal = offer.get("terminal")
            if not isinstance(supplier, str) or not supplier.strip() or not isinstance(offer_id, str) or not offer_id.strip() or not isinstance(current, bool) or terminal is not True:
                raise IncompleteZincResponse(f"{candidate_id}: qualifying supplier/offer/current/terminal fields are malformed")
            merged[candidate_id]["offers"].append({
                "supplier_id": supplier,
                "offer_id": offer_id,
                "availability": availability,
                "current": current,
                "terminal": True,
            })
    if result_ids != expected_ids:
        raise IncompleteZincResponse("supplier results do not resolve every candidate exactly")
    output = []
    for candidate_id in sorted(merged):
        candidate = merged[candidate_id]
        unique = {
            (offer["supplier_id"], offer["offer_id"], offer["availability"], offer["current"]): offer
            for offer in candidate["offers"]
        }
        candidate["offers"] = [unique[key] for key in sorted(unique)]
        output.append(candidate)
    return output


def refresh_zinc_availability(
    queries: Sequence[LiveZincQuery],
    registry: CompoundRegistry,
    *,
    client: ZincClient,
    service_config: MCPZincConfig,
    similarity_config: SimilarityConfig,
    allow_external_egress: bool = False,
    retrieved_at: str | None = None,
    provider_terms: str = "ZINC22/CartBlanche22 provider terms supplied by the configured discovery record.",
) -> list[dict]:
    """Guard a whole batch, then query through supplied operations only.

    Any refused seed aborts before the first client invocation and creates no
    returned record. Service/normalisation errors become failure/incomplete
    records with null counts; they are never empty completed responses.
    """

    service_config.validate()
    similarity = similarity_config.as_dict(service_config)
    queries = list(queries)
    guarded: list[tuple[LiveZincQuery, str]] = []
    # All-or-nothing confidentiality gate. No transport, search or supplier
    # invocation can occur until every structure/full-id/skeleton has passed.
    for query in queries:
        growth_vector_id(query.context)
        resolved = assert_egress_allowed(
            query.seed_structure_or_id,
            registry,
            allow_external_egress=allow_external_egress,
        )
        seed = str(query.context["seed_compound_id"])
        if resolved != seed and not (len(resolved) == 14 and seed.startswith(resolved + "-")):
            raise ValueError("ZINC query seed identity differs from growth-vector public seed")
        guarded.append((query, resolved))
    timestamp = retrieved_at or datetime.now(timezone.utc).isoformat()
    egress = f"explicit, allow_external_egress={'true' if allow_external_egress else 'false'}"
    source = service_config.source(
        retrieved_at=timestamp, egress_decision=egress, terms=provider_terms
    )
    output: list[dict] = []
    for query, _resolved in guarded:
        context = query.context
        visibility = query.source_visibility
        try:
            search = client.invoke(
                service_config.similarity_operation,
                {
                    "seed_compound_id": context["seed_compound_id"],
                    **similarity,
                    "requested_spaces": list(SPACES),
                },
                request_schema_version=service_config.similarity_request_schema_version,
                response_schema_version=service_config.similarity_response_schema_version,
            )
            if not isinstance(search, Mapping):
                raise IncompleteZincResponse("similarity response is not a mapping")
            candidates, page_count = _normalise_candidates(search, service_config, similarity_config)
            supplier = client.invoke(
                service_config.supplier_operation,
                {"candidate_ids": [candidate["candidate_id"] for candidate in candidates], "requested_spaces": list(SPACES)},
                request_schema_version=service_config.supplier_request_schema_version,
                response_schema_version=service_config.supplier_response_schema_version,
            )
            if not isinstance(supplier, Mapping):
                raise IncompleteZincResponse("supplier response is not a mapping")
            resolved_candidates = _normalise_suppliers(supplier, service_config, candidates)
            response = {
                "candidates": resolved_candidates,
                "pages_complete": True,
                "supplier_resolution_complete": True,
                "page_count": page_count,
            }
            record = complete_record(
                context,
                similarity=similarity,
                source=source,
                response=response,
                source_visibility=visibility,
            )
        except (TimeoutError, ConnectionError, RuntimeError, KeyError) as exc:
            record = failed_record(
                context,
                similarity=similarity,
                source=source,
                reason=f"mcp-zinc service failure: {exc}",
                state="failed",
                source_visibility=visibility,
            )
        except (IncompleteZincResponse, StandardisationError, TypeError, ValueError, PromiscuityValidationError) as exc:
            record = failed_record(
                context,
                similarity=similarity,
                source=source,
                reason=f"mcp-zinc incomplete response: {exc}",
                state="incomplete",
                source_visibility=visibility,
            )
        output.append(record)
    return output


__all__ = [
    "IncompleteZincResponse", "LiveZincQuery", "MCPZincConfig", "SimilarityConfig",
    "ZincClient", "refresh_zinc_availability",
]
