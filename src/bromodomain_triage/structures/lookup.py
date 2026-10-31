"""Exact-structure lookup across all targets (spec; design decisions 3, 8).

A graph-exact chemical query returns every PDB entry containing a given
compound, regardless of target class; each hit is labelled
``bromodomain``/``non-bromodomain`` by PF00439 membership of the mined set
(design decision 3, ``label_basis=pfam_membership``).

Egress discipline (design decision 8): the query transmits the
standardised structure (SMILES) of the queried compound to RCSB. Every
compound is routed through the ingest capability's
:func:`assert_egress_allowed` FIRST — confidential in-house hits (such as
Plate 4 B5, whose validating case the spec REQUIRES) are transmitted only
when the caller explicitly passes ``allow_external_egress=True``; the
egress decision is recorded in the cache provenance. The offline check
and all default pipeline runs read ONLY the committed cache
(:func:`read_exact_lookup`).
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from datetime import date, datetime, timezone
from pathlib import Path

from bromodomain_triage.chemistry import (
    CompoundRegistry,
    StandardisationError,
    standardise_structure,
)
from bromodomain_triage.chemistry.standardise import INCHIKEY_RE
from bromodomain_triage.ingest.confidential import assert_egress_allowed

from . import rcsb
from .errors import EgressGuardError, RcsbError
from .store import (
    CACHE_SCHEMA_VERSION,
    DEFAULT_CACHE_PATH,
    update_cache,
)

#: Labelling basis recorded on every cache entry (design decision 3).
LABEL_BASIS = "pfam_membership"
LABEL_BROMODOMAIN = "bromodomain"
LABEL_NON_BROMODOMAIN = "non-bromodomain"


def _standardise_parent_smiles(structure: str) -> tuple[str, str]:
    """``(compound_id, parent_smiles)`` of the standardised structure."""
    result = standardise_structure(structure)
    return (result.inchikey, result.parent_smiles)


def refresh_exact_lookup(
    compounds: Iterable[Mapping[str, str]],
    registry: CompoundRegistry,
    *,
    allow_external_egress: bool = False,
    cache_path: str | Path = DEFAULT_CACHE_PATH,
    client=rcsb,
    pfam_entries: Iterable[str] | None = None,
    pfam_entries_source: str | None = None,
) -> dict:
    """Refresh the exact-lookup cache for ``compounds`` (ONLINE, guarded).

    ``compounds`` are mappings with a ``structure`` (SMILES/molblock — or
    a full InChIKey id of an already-registered compound, resolved to its
    parent SMILES through the registry) and an optional ``name`` echoed in
    provenance.

    Fail-closed BEFORE any network call (design decision 8): every
    compound is passed through
    :func:`~bromodomain_triage.ingest.confidential.assert_egress_allowed`
    up front; the first refusal raises :class:`EgressRefused` and NOTHING
    is transmitted. With ``allow_external_egress=True`` the explicit-flag
    refresh is the sanctioned path for confidential hits; the flag value
    and refresh timestamp are recorded in each lookup's ``egress``
    provenance.

    Labelling reuses the mined PF00439 membership set (design decision 3):
    ``pfam_entries`` (plus its provenance string) defaults to a live
    Search-API query. Returns the lookups written (keyed by compound_id).
    """
    compounds = list(compounds)

    # 1. Resolve + guard every compound up front — never transmit anything
    # for a batch containing a refused compound (fail-closed, decision 8).
    resolved: list[tuple[str, str, str]] = []  # (compound_id, smiles, name)
    for compound in compounds:
        structure = str(compound.get("structure", "")).strip()
        if not structure:
            raise EgressGuardError(f"empty structure in {compound!r}")
        if INCHIKEY_RE.match(structure):
            compound_id = structure
            record = registry.get_compound(compound_id)
            if record is None:
                raise EgressGuardError(
                    f"compound id {compound_id!r} is unknown to the registry;"
                    " pass a structure (SMILES/molblock) instead"
                )
            smiles = str(record["parent_smiles"])
        else:
            try:
                compound_id, smiles = _standardise_parent_smiles(structure)
            except StandardisationError as exc:
                raise EgressGuardError(
                    f"could not standardise {structure!r}: {exc}"
                ) from exc
        # The guard resolves a full id by identity skeleton; refusal raises.
        checked = assert_egress_allowed(
            compound_id, registry, allow_external_egress=allow_external_egress
        )
        resolved.append((checked, smiles, str(compound.get("name", ""))))

    # 2. The labelling membership set (mined PF00439 set, decision 3).
    retrieval_date = date.today().isoformat()
    refreshed_at = datetime.now(timezone.utc).isoformat()
    if pfam_entries is None:
        pfam_set = set(client.search_pfam_entries())
        source = (
            pfam_entries_source
            or f"rcsb_search_api:{rcsb.PFAM_BROMODOMAIN},retrieved {retrieval_date}"
        )
    else:
        pfam_set = {e.upper() for e in pfam_entries}
        source = pfam_entries_source or "mined_store"

    # 3. Query + label each compound; merge per-compound into the cache.
    egress_note = (
        f"explicit, allow_external_egress={'true' if allow_external_egress else 'false'},"
        f" refresh {refreshed_at}"
    )
    lookups: dict[str, dict] = {}
    for compound_id, smiles, name in resolved:
        entry_ids = client.search_exact_structure(smiles)
        entries = [
            {
                "pdb_id": pdb_id,
                "label": (
                    LABEL_BROMODOMAIN if pdb_id in pfam_set else LABEL_NON_BROMODOMAIN
                ),
                "label_basis": LABEL_BASIS,
            }
            for pdb_id in sorted(entry_ids)
        ]
        lookups[compound_id] = {
            "compound_id": compound_id,
            "smiles": smiles,
            "query": {
                "service": "chemical",
                "descriptor_type": "SMILES",
                "match_type": "graph-exact",
                **({"name": name} if name else {}),
            },
            "entries": entries,
            "label_basis": LABEL_BASIS,
            "pfam_entries_source": source,
            "pfam_entries_count": len(pfam_set),
            "egress": egress_note,
            "compounds_refused": None,
            "retrieval_date": retrieval_date,
            "refreshed_at": refreshed_at,
        }
    if lookups:
        update_cache(lookups, cache_path)
    return lookups


def read_exact_lookup(
    compound_id: str, cache_path: str | Path = DEFAULT_CACHE_PATH
) -> dict | None:
    """Offline cache read used by triage (task 5.2).

    Returns the cached labelled entries for a standardised compound id, or
    None on a cache miss / absent cache. Never touches the network — the
    offline check and default pipeline runs replay the committed cache
    only (design decision 8).
    """
    from .store import read_exact_lookup as _read

    return _read(compound_id, cache_path)


__all__ = [
    "LABEL_BASIS",
    "LABEL_BROMODOMAIN",
    "LABEL_NON_BROMODOMAIN",
    "refresh_exact_lookup",
    "read_exact_lookup",
    "RcsbError",
]
