"""Online-only RCSB client layer (task 2.1, design adaptation note).

The ONLY network surface of the capability besides seed building: every
function here touches the public RCSB services over HTTPS —
``search.rcsb.org`` (Search API: PF00439 member entries, graph-exact
chemical queries), ``data.rcsb.org`` (Data API metadata) and
``files.rcsb.org`` (mmCIF coordinates, CCD descriptors). Nothing else in
the package imports the network; the offline check never runs this
module's fetchers (tests inject recorded responses instead, following the
seed-builder precedent).

Discipline: retry/backoff on transport failures and 5xx/429 with
jittered sleeps; HTTP 404 on file downloads is a deterministic "no
match" (:class:`RcsbNotFoundError`), never retried and never disguised
(same rule as ``seed_builder.NoMatchError``); response parsing is pinned
to the keys below so RCSB schema drift surfaces loudly (design risk
section) — the mining anchors then halt the run.
"""

from __future__ import annotations

import json
import random
import time
import urllib.error
import urllib.request
from collections.abc import Callable

from .errors import RcsbError, RcsbNotFoundError

SEARCH_API = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_API = "https://data.rcsb.org/rest/v1/core"
FILES_API = "https://files.rcsb.org"

#: Pfam family whose member entries carry a bromodomain (spec).
PFAM_BROMODOMAIN = "PF00439"

_USER_AGENT = "bromodomain-triage-structure-mining/0.1"
_TIMEOUT_S = 60
_RETRIES = 4

#: Search-API payload builders (pinned request shapes, adapted from the
#: live endpoints on 2026-10-31; the chemical service takes ``value`` +
#: ``match_type``, the Pfam membership query conjoins the annotation type
#: and id).
def _pfam_search_payload(pfam_id: str) -> dict:
    return {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_annotation.type",
                        "operator": "exact_match",
                        "value": "Pfam",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_annotation.annotation_id",
                        "operator": "exact_match",
                        "value": pfam_id,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": 10000},
            "results_content_type": ["experimental"],
        },
    }


def _chemical_search_payload(smiles: str) -> dict:
    return {
        "query": {
            "type": "terminal",
            "service": "chemical",
            "parameters": {
                "type": "descriptor",
                "descriptor_type": "SMILES",
                "match_type": "graph-exact",
                "value": smiles,
            },
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 1000}},
    }


def parse_search_response(body: dict) -> list[str]:
    """Entry identifiers of a Search API response (pinned parsing)."""
    if not isinstance(body, dict) or "result_set" not in body:
        raise RcsbError(f"search API response lacks result_set: {sorted(body)}")
    identifiers = [
        str(hit["identifier"])
        for hit in body.get("result_set", [])
        if isinstance(hit, dict) and "identifier" in hit
    ]
    total = body.get("total_count", len(identifiers))
    if total != len(identifiers):
        raise RcsbError(
            f"search API returned {len(identifiers)} of {total} hits;"
            " pagination handling would be needed at this size — refuse to"
            " truncate silently"
        )
    return sorted({i.upper() for i in identifiers})


def parse_ccd_smiles(text: str) -> str | None:
    """Preferred descriptor SMILES from a CCD mmCIF document.

    ``SMILES_CANONICAL`` descriptors are preferred over plain ``SMILES``
    (CACTVS first, then any other program); returns None when the
    component carries no SMILES descriptor (record keeps ``smiles=None``;
    the ledger writer then skips the row — no structure is guessed).
    """
    import gemmi  # local import: parsing helper, not a network surface

    try:
        block = gemmi.cif.read_string(text).sole_block()
    except Exception as exc:
        raise RcsbError(f"CCD mmCIF parse failed: {exc}") from exc
    table = block.find_mmcif_category("_pdbx_chem_comp_descriptor.")
    if not len(table):
        return None
    tags = {t.split(".")[1]: i for i, t in enumerate(table.tags)}
    ranked: dict[tuple[int, int], str] = {}
    for row in table:
        type_ = str(row[tags["type"]] or "")
        # gemmi table rows keep literal mmCIF quoting; strip it.
        descriptor = str(row[tags["descriptor"]] or "").strip().strip("\"'")
        if not descriptor or type_ not in ("SMILES_CANONICAL", "SMILES"):
            continue
        rank = (0 if type_ == "SMILES_CANONICAL" else 1, len(ranked))
        ranked.setdefault(rank, descriptor)
    return ranked[min(ranked)] if ranked else None


def _request(url: str, payload: dict | None) -> bytes:
    """GET/POST with retries + backoff (429/5xx/transients).

    HTTP 404 raises :class:`RcsbNotFoundError` immediately (never retried
    — the resource deterministically does not exist).
    """
    last: Exception | None = None
    for attempt in range(_RETRIES):
        try:
            data = json.dumps(payload).encode() if payload is not None else None
            request = urllib.request.Request(
                url,
                data=data,
                headers={
                    "User-Agent": _USER_AGENT,
                    **({"Content-Type": "application/json"} if data else {}),
                },
            )
            with urllib.request.urlopen(request, timeout=_TIMEOUT_S) as response:
                body = response.read()
                status = response.status
            if status == 204 and payload is not None:
                # The Search API answers POSTs with HTTP 204 (empty body)
                # for zero-match queries — a legitimate empty result set.
                # The sentinel ``{}`` MUST NOT be synthesised for any
                # other shape: a schema-drifted 200 body lacking
                # ``result_set`` raises in ``parse_search_response`` below
                # rather than being read as "no hits" (review round 1).
                return b"{}"
            if not body:
                raise RcsbError(f"empty response body from {url} (HTTP {status})")
            return body
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                raise RcsbNotFoundError(f"no match at {url} (HTTP 404)") from exc
            last = exc
        except (urllib.error.URLError, TimeoutError) as exc:
            last = exc
        time.sleep((1.5 * (attempt + 1)) + random.uniform(0, 0.75))
    raise RcsbError(f"failed to fetch {url}: {last}") from last


def search_pfam_entries(
    pfam_id: str = PFAM_BROMODOMAIN,
    *,
    request: Callable[[str, dict | None], bytes] | None = None,
) -> list[str]:
    """PDB entries whose polymer entities carry Pfam ``pfam_id``.

    Online (Search API). Returns the sorted entry-id set that defines
    bromodomain membership for the mined store and exact-lookup labels
    (design decision 3).
    """
    request = request or _request
    try:
        body = json.loads(request(SEARCH_API, _pfam_search_payload(pfam_id)))
    except json.JSONDecodeError as exc:
        raise RcsbError(f"search API returned malformed JSON: {exc}") from exc
    if body == {}:
        return []  # HTTP 204 zero-match sentinel from ``_request``
    # Any non-empty body lacking ``result_set`` is schema drift, not a
    # zero match — ``parse_search_response`` raises.
    return parse_search_response(body)


def search_exact_structure(
    smiles: str,
    *,
    request: Callable[[str, dict | None], bytes] | None = None,
) -> list[str]:
    """Graph-exact chemical query: every PDB entry containing the compound.

    Online (Search API chemical service; transmits the standardised
    structure — callers MUST have passed
    :func:`bromodomain_triage.ingest.confidential.assert_egress_allowed`
    first, design decision 8).
    """
    request = request or _request
    try:
        body = json.loads(request(SEARCH_API, _chemical_search_payload(smiles)))
    except json.JSONDecodeError as exc:
        raise RcsbError(f"search API returned malformed JSON: {exc}") from exc
    if body == {}:
        return []  # HTTP 204 zero-match sentinel from ``_request``
    # Any non-empty body lacking ``result_set`` is schema drift, not a
    # zero match — ``parse_search_response`` raises.
    return parse_search_response(body)


def download_mmcif(
    pdb_id: str, *, request: Callable[[str, dict | None], bytes] | None = None
) -> str:
    """Entry coordinates as mmCIF text (``files.rcsb.org``)."""
    request = request or _request
    return request(f"{FILES_API}/download/{pdb_id.upper()}.cif", None).decode("utf-8")


def download_ccd(
    comp_id: str, *, request: Callable[[str, dict | None], bytes] | None = None
) -> str:
    """CCD descriptor mmCIF for one component (source of record SMILES)."""
    request = request or _request
    comp_id = comp_id.strip().upper()
    return request(f"{FILES_API}/ligands/view/{comp_id}.cif", None).decode("utf-8")


def fetch_ccd_smiles(
    comp_id: str, *, request: Callable[[str, dict | None], bytes] | None = None
) -> str | None:
    """Preferred SMILES for a CCD component, or None when undescribed."""
    try:
        return parse_ccd_smiles(download_ccd(comp_id, request=request))
    except RcsbNotFoundError:
        return None
