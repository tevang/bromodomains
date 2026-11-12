"""Curated support-gap routing and independently bounded loop counters."""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.ingest import assert_egress_allowed
from bromodomain_triage.ingest.errors import EgressRefused

from .errors import AuthorizationError, CapReachedError, ContractError
from .models import (
    ChemotypeSupport,
    CoverageRecord,
    DomainGroupMap,
    QueryScope,
    RequeryRequest,
    TargetScope,
    canonical_json,
    fingerprint,
)
from .persistence import RunStore

SUPPORTED_REQUERY_SOURCES = frozenset({"chembl", "pubchem", "bindingdb", "pdb"})


def authorize_requery_egress(
    request: RequeryRequest,
    query_scope: QueryScope,
    registry: CompoundRegistry,
    *,
    allow_external_egress: bool = False,
) -> dict[str, object]:
    """Check the whole query before any acquisition client is invoked.

    Existing compound guards cover structures, full identifiers and connectivity
    skeletons. Nonpublic query/target scopes additionally require the explicit
    run-level authorization; the returned record contains hashes and counts only.
    """
    if not query_scope.public and not allow_external_egress:
        raise AuthorizationError("nonpublic re-query scope refused before transport")
    identifiers = list(query_scope.compound_ids)
    identifiers.extend(str(row["compound_id"]) for row in request.support_rows)
    try:
        # This loop deliberately completes before the caller can create a client
        # or transport a single scoped record (whole-batch fail-closed behavior).
        for identifier in identifiers:
            assert_egress_allowed(
                identifier, registry, allow_external_egress=allow_external_egress,
            )
    except EgressRefused as exc:
        raise AuthorizationError("confidential re-query compound refused before transport") from exc
    return {
        "authorization": "explicit" if allow_external_egress else "public-only",
        "public_query_scope": query_scope.public,
        "query_scope_id": query_scope.scope_id,
        "compound_count": len(set(identifiers)),
        "target_scope_fingerprint": fingerprint(request.target_scope.public_dict()),
        "support_row_count": len(request.support_rows),
    }


@dataclass(frozen=True)
class FeedbackPlan:
    requests: tuple[RequeryRequest, ...]
    notes: tuple[dict[str, object], ...]


def plan_targeted_requeries(
    claims: Sequence[ChemotypeSupport],
    coverage: Sequence[CoverageRecord],
    *,
    group_map: DomainGroupMap,
    group_scopes: Mapping[str, TargetScope],
    query_scope: QueryScope,
    iteration: int = 1,
    supported_sources: frozenset[str] = SUPPORTED_REQUERY_SOURCES,
    allow_external_egress: bool = False,
) -> FeedbackPlan:
    """Select only A-supported/B-proven-empty public source/group gaps.

    Every non-routing state receives a distinguishing local reason. Empty
    ledger content is never inspected as a substitute for acquisition coverage.
    """
    notes: list[dict[str, object]] = []
    requests: dict[str, RequeryRequest] = {}
    gaps: dict[tuple[str, str], CoverageRecord] = {}
    for record in sorted(coverage, key=lambda item: item.coverage_id):
        group = record.domain_group
        mapped = {
            group_map.group_for(target.target_domain_id)
            for target in record.target_scope.targets
        }
        if group is None or not record.target_scope.targets or mapped != {group}:
            notes.append({"coverage_id": record.coverage_id, "reason": "unmapped_or_inconsistent_domain_group"})
            continue
        if group not in group_map.groups:
            notes.append({"coverage_id": record.coverage_id, "reason": "domain_group_absent_from_versioned_map"})
            continue
        proven_scope = group_scopes.get(group)
        if proven_scope is None:
            notes.append({"coverage_id": record.coverage_id, "reason": "missing_curated_target_scope"})
            continue
        expected = {target.target_domain_id for target in proven_scope.targets}
        covered = {target.target_domain_id for target in record.target_scope.targets}
        if not covered or covered != expected:
            notes.append({"coverage_id": record.coverage_id, "reason": "coverage_scope_is_not_the_curated_group_scope"})
            continue
        if record.source not in supported_sources:
            notes.append({"coverage_id": record.coverage_id, "reason": "unsupported_source"})
            continue
        if record.status != "completed_empty" or record.record_count != 0 or not record.coverage_proof:
            reason = record.status if record.status != "completed_empty" else "completed_empty_without_coverage_proof"
            notes.append({"coverage_id": record.coverage_id, "reason": reason})
            continue
        key = group, record.source
        if key in gaps:
            notes.append({"coverage_id": record.coverage_id, "reason": "duplicate_coverage_scope"})
            continue
        gaps[key] = record

    for claim in sorted(claims, key=lambda item: (item.chemotype_id, item.target_domain_id, item.chemotype_version)):
        support_group = group_map.group_for(claim.target_domain_id)
        if support_group is None:
            notes.append({"chemotype_id": claim.chemotype_id, "reason": "support_target_is_unmapped"})
            continue
        if any(row.get("target_domain_id") != claim.target_domain_id for row in claim.support_rows):
            notes.append({"chemotype_id": claim.chemotype_id, "reason": "support_row_scope_mismatch"})
            continue
        for (gap_group, source), record in sorted(gaps.items()):
            if gap_group == support_group:
                continue
            scope = group_scopes[gap_group]
            if not query_scope.public and not allow_external_egress:
                notes.append({
                    "chemotype_id": claim.chemotype_id, "coverage_id": record.coverage_id,
                    "reason": "nonpublic_query_scope_requires_explicit_egress_authorization",
                })
                continue
            request = RequeryRequest(
                request_id="pending", chemotype_id=claim.chemotype_id,
                chemotype_version=claim.chemotype_version,
                motif_library_version=claim.motif_library_version,
                support_rows=claim.support_rows, source=source, domain_group=gap_group,
                target_scope=scope, reason=(
                    f"curated support in {support_group}; completed-empty {source} coverage in {gap_group}"
                ), iteration=iteration,
            )
            request = replace(request, request_id="requery-" + request.deduplication_key[:24])
            key = canonical_json(request.safe_summary())
            if request.deduplication_key not in requests:
                requests[request.deduplication_key] = request
            else:
                notes.append({"request_id": request.request_id, "reason": "duplicate_request", "deduplication_key": request.deduplication_key})
    return FeedbackPlan(tuple(requests[key] for key in sorted(requests)), tuple(notes))


@dataclass(frozen=True)
class IssuedRequest:
    request: RequeryRequest
    status: str
    consumed: bool
    result: object = None
    error: str | None = None


class FeedbackController:
    """Durable run-global counters; no capacity is borrowed between loop types."""

    def __init__(self, store: RunStore, *, issued_request_keys: Sequence[str] = ()) -> None:
        self.store = store
        self.spec = store.spec
        self._issued = set(issued_request_keys)
        self._issued.update(request.deduplication_key for request in store.manifest.requests)
        self._terminal = store.manifest.status == "cap_reached"

    @property
    def issued_request_keys(self) -> tuple[str, ...]:
        return tuple(sorted(self._issued))

    def issue_requery(
        self,
        request: RequeryRequest,
        transport: Callable[[RequeryRequest], object],
        *,
        egress_guard: Callable[[RequeryRequest], object] | None = None,
        request_checkpoint: Callable[[RequeryRequest], object] | None = None,
    ) -> IssuedRequest:
        key = request.deduplication_key
        if self._terminal:
            raise CapReachedError("run has already reached a feedback cap")
        if key in self._issued:
            return IssuedRequest(request, "deduplicated", False)
        used = self.store.manifest.requery_used
        if used >= self.spec.requery_cap:
            attempted = request.safe_summary()
            self.store.update_manifest(
                status="cap_reached", exhausted_counter="requery",
                attempted_next_operation={
                    "operation": "targeted_requery", "request": attempted,
                    "used": used, "cap": self.spec.requery_cap,
                    "independent_inference_reruns_used": self.store.manifest.inference_reruns_used,
                },
                refusals=(*self.store.manifest.refusals, {
                    "kind": "cap_reached", "counter": "requery",
                    "request_fingerprint": fingerprint(attempted),
                }),
            )
            self._terminal = True
            raise CapReachedError("third or subsequent distinct re-query exceeds its configured cap")
        if egress_guard is not None:
            try:
                egress_guard(request)
            except AuthorizationError:
                refusal = fingerprint({
                    "kind": "egress_refused", "request": request.deduplication_key,
                })
                self.store.update_manifest(
                    status="failed",
                    refusals=(*self.store.manifest.refusals, {
                        "kind": "egress_refused", "request_fingerprint": refusal,
                    }),
                )
                return IssuedRequest(
                    request, "refused", False, error="egress refused before transport",
                )
        iteration = used + 1
        issued = replace(request, iteration=iteration)
        self._issued.add(key)
        self.store.update_manifest(
            requery_used=iteration,
            requests=(*self.store.manifest.requests, issued),
        )
        if request_checkpoint is not None:
            # Durable issued-request state precedes every driver/client entry.
            # An uncertain outcome is never silently transported a second time.
            request_checkpoint(issued)
        try:
            result = transport(issued)
        except BaseException as exc:
            # The request was genuinely issued before it failed, so the counter
            # intentionally remains consumed and is retained by checkpoints.
            return IssuedRequest(issued, "failed", True, error=f"{type(exc).__name__}: {exc}")
        if isinstance(result, Mapping):
            status = result.get("status", "completed")
        else:
            status = getattr(result, "status", "completed")
        return IssuedRequest(issued, str(status), True, result=result)

    def begin_inference_rerun(
        self, *, evidence_changed: bool = False, initial: bool = False,
        request_key: str | None = None,
    ) -> int | None:
        """Reserve a rerun slot immediately before its first worker starts.

        Returns ``0`` for the initial pass, ``None`` when no evidence changed,
        or the positive rerun iteration. No operation is started on cap refusal.
        """
        if initial:
            return 0
        if not evidence_changed or self.store.manifest.status == "completed":
            return None
        if self._terminal:
            raise CapReachedError("run has already reached a feedback cap")
        used = self.store.manifest.inference_reruns_used
        if used >= self.spec.inference_rerun_cap:
            self.store.update_manifest(
                status="cap_reached", exhausted_counter="inference_rerun",
                attempted_next_operation={
                    "operation": "inference_rerun", "used": used,
                    "cap": self.spec.inference_rerun_cap,
                    "independent_requeries_used": self.store.manifest.requery_used,
                },
                refusals=(*self.store.manifest.refusals, {
                    "kind": "cap_reached", "counter": "inference_rerun",
                }),
            )
            self._terminal = True
            raise CapReachedError("a newly committed evidence change exceeds the inference-rerun cap")
        changes: dict[str, object] = {
            "inference_reruns_used": used + 1,
            "inference_publications_committed": False,
            "feedback_terminal": False,
        }
        if request_key is not None:
            if self.store.manifest.pending_requery_key != request_key:
                raise ContractError("inference rerun lacks its committed re-query evidence key")
            changes["pending_requery_iteration"] = used + 1
        self.store.update_manifest(**changes)
        return used + 1


__all__ = [
    "FeedbackController", "FeedbackPlan", "IssuedRequest",
    "SUPPORTED_REQUERY_SOURCES", "authorize_requery_egress", "plan_targeted_requeries",
]
