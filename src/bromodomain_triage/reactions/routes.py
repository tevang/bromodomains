"""Bounded, provenance-preserving reconstruction from admitted corpus records.

Each output route is one combination of upstream producer choices. Reactants,
not agents, are expanded. The index is queried only by full standardized key.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import islice

from bromodomain_triage.orchestration.models import fingerprint
from .matching import LigandMatch, StandardizedReaction
from .product_index import ProductIndex


@dataclass(frozen=True)
class DocumentedLink:
    """An explicit assertion of primary-source route order, with citation/location."""
    downstream_record_id: str
    upstream_record_id: str
    evidence: str

    def __post_init__(self) -> None:
        if not all((self.downstream_record_id, self.upstream_record_id, self.evidence.strip())):
            raise ValueError("documented links require both records and primary evidence")


@dataclass(frozen=True)
class RouteStep:
    record: StandardizedReaction
    position: int
    parent_product: str
    product_participant_index: int


@dataclass(frozen=True)
class RouteLink:
    downstream_record_id: str
    upstream_record_id: str
    parent_product: str
    basis: str
    evidence: str | None = None


@dataclass(frozen=True)
class Terminus:
    state: str
    downstream_record_id: str
    participant_index: int | None
    precursor_inchikey: str | None


@dataclass(frozen=True)
class Route:
    route_id: str
    match: LigandMatch
    steps: tuple[RouteStep, ...]
    links: tuple[RouteLink, ...]
    termini: tuple[Terminus, ...]
    notes: tuple[str, ...]


@dataclass(frozen=True)
class RouteResult:
    routes: tuple[Route, ...]
    gap_count: int
    truncated: bool


@dataclass(frozen=True)
class _State:
    steps: tuple[RouteStep, ...] = ()
    links: tuple[RouteLink, ...] = ()
    termini: tuple[Terminus, ...] = ()


def reconstruct_routes(index: ProductIndex, match: LigandMatch, *, max_depth: int,
                       max_routes: int = 1000,
                       documented_links: tuple[DocumentedLink, ...] = ()) -> RouteResult:
    """Expand a ligand-matched product, returning bounded alternative route trees.

    Depth counts reaction steps, including the root. When more combinations exist
    than the route cap, ``branch_limited`` explicitly marks the incomplete result.
    Gap counts count emitted termini; coverage outcomes remain a separate report.
    """
    if type(max_depth) is not int or max_depth < 1 or type(max_routes) is not int or max_routes < 1:
        raise ValueError("max_depth and max_routes must be positive integers")
    root = index.get(match.record_id)
    if root is None or root.universe_digest != index.universe_digest:
        raise ValueError("matched root must exist in the index")
    if getattr(match, "universe_digest", index.universe_digest) != index.universe_digest:
        raise ValueError("match and index must use the same universe")
    if not 0 <= match.participant_index < len(root.participants):
        raise ValueError("matched product index is invalid")
    product = root.participants[match.participant_index]
    if (product.role != "products" or product.status != "standardized"
            or product.inchikey != match.product_inchikey
            or product.before_sha256 != match.before_sha256
            or product.after_sha256 != match.after_sha256):
        raise ValueError("match does not identify a root product")
    if (match.comparison == "full_inchikey" and match.product_inchikey != match.ligand_inchikey
            or match.comparison == "inchikey_block" and
            (match.product_inchikey == match.ligand_inchikey or
             match.product_inchikey[:14] != match.ligand_inchikey[:14])
            or match.comparison not in {"full_inchikey", "inchikey_block"}):
        raise ValueError("match comparison is inconsistent with its identifiers")
    evidence = {}
    for documented in documented_links:
        key = (documented.downstream_record_id, documented.upstream_record_id)
        if key in evidence and evidence[key] != documented.evidence:
            raise ValueError("conflicting primary evidence for documented link")
        evidence[key] = documented.evidence

    def add_terminus(state, kind, record, participant_index, key):
        return replace(state, termini=state.termini + (Terminus(kind, record.record_id, participant_index, key),))

    def expand(record, depth, ancestors, state):
        reactants = [(i, p) for i, p in enumerate(record.participants) if p.role == "reactants"]
        if not reactants:
            yield add_terminus(state, "precursor_unresolved", record, None, None)
            return

        def visit(at, current):
            if at == len(reactants):
                yield current
                return
            participant_index, participant = reactants[at]
            key = participant.inchikey
            if participant.status != "standardized" or key is None:
                yield from visit(at + 1, add_terminus(current, "precursor_unresolved", record, participant_index, key))
                return
            if depth >= max_depth:
                yield from visit(at + 1, add_terminus(current, "depth_limited", record, participant_index, key))
                return
            found = False
            prior_id = None
            for producer, product_index in index.producers(key):
                if producer.record_id == prior_id:
                    continue
                prior_id = producer.record_id
                found = True
                if producer.record_id in ancestors:
                    next_state = add_terminus(current, "cycle_detected", record, participant_index, key)
                    yield from visit(at + 1, next_state)
                    continue
                link_evidence = evidence.get((record.record_id, producer.record_id))
                link = RouteLink(record.record_id, producer.record_id, key,
                                 "documented_route_order" if link_evidence else "corpus_derived", link_evidence)
                next_state = replace(current, links=current.links + (link,))
                if any(step.record.record_id == producer.record_id for step in current.steps):
                    yield from visit(at + 1, next_state)
                    continue
                step = RouteStep(producer, len(current.steps) + 1, key, product_index)
                next_state = replace(next_state, steps=next_state.steps + (step,))
                for expanded in expand(producer, depth + 1, ancestors | {producer.record_id}, next_state):
                    yield from visit(at + 1, expanded)
            if not found:
                yield from visit(at + 1, add_terminus(current, "precursor_unresolved", record, participant_index, key))
        yield from visit(0, state)

    initial = _State(steps=(RouteStep(root, 1, product.inchikey, match.participant_index),))
    states = list(islice(expand(root, 1, {root.record_id}, initial), max_routes + 1))
    truncated = len(states) > max_routes
    states = states[:max_routes]
    if truncated:
        states[-1] = add_terminus(states[-1], "branch_limited", root, None, product.inchikey)
    routes = []
    for state in states:
        notes = tuple(sorted({end.state for end in state.termini if end.state == "cycle_detected"}))
        step_ids = tuple((s.record.record_id, s.position, s.parent_product, s.product_participant_index)
                         for s in state.steps)
        route_id = fingerprint(("reaction-route-v1", match, step_ids, state.links, state.termini))
        routes.append(Route(route_id, match, state.steps, state.links, state.termini, notes))
    return RouteResult(tuple(routes), sum(len(route.termini) for route in routes), truncated)
