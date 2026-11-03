"""Online-only BindingDB public REST API client (design decision 1).

The BindingDB network surface of the capability:
``www.bindingdb.org/rest/getLigandsByUniprots`` (the scheme-host must be
``www.bindingdb.org`` — the bare host redirects drop the query string,
verified live on 2026-10-31) — every affinity row served
for one UniProt accession (monomerid, SMILES, affinity type, affinity
value with any embedded relation, PMID and DOI). The endpoint is
documented with an OPTIONAL affinity cutoff; this client never passes
one, so retrieval is never restricted to actives (design decision 6).

Endpoint facts verified against the live service on 2026-10-31 (fixture
capture): the JSON document root key is the source's own spelling
``getLindsByUniprotsResponse``; an unmapped/ligand-free accession
answers HTTP 200 with ``"affinities": []`` — the legitimate empty case,
distinct from transport errors; affinity values are nM by the source's
documented convention (``rest`` service page, ``getLigandsByPDBs``
"affinity cutoff in nM"), with any relation embedded in the value
string (``"<10"``, ``">10000"``).

Discipline (mirrors ``structures.rcsb``): retry/backoff via
:mod:`.transport`; response parsing pinned below so service drift
raises instead of degrading to empty (design risk section).
"""

from __future__ import annotations

import json
from collections.abc import Callable

from .errors import SourceError
from .transport import get_bytes

BASE = "https://www.bindingdb.org/rest"

#: Pinned response shape (the source's own spelling, "Linds").
_RESPONSE_KEY = "getLindsByUniprotsResponse"
_AFFINITIES_KEY = "affinities"

#: Fields every affinity row must carry (null/empty values are data;
#: ABSENT keys are drift -> SourceError).
_AFFINITY_FIELDS = (
    "query",
    "monomerid",
    "smile",
    "affinity_type",
    "affinity",
    "pmid",
    "doi",
)

#: Units convention documented by the REST service page (nM); any
#: relation is embedded in the value string (``<``, ``>``).
DOCUMENTED_UNITS = "nM"


def _request(url: str) -> bytes:
    return get_bytes(url)


def parse_affinities(body: bytes, *, url: str = "<fixture>") -> list[dict]:
    """Affinity rows of a getLigandsByUniprots response (pinned parsing).

    Returns the raw row dicts; ``[]`` is the legitimate unmapped /
    ligand-free case (HTTP 200 with an empty affinities list).
    """
    try:
        document = json.loads(body)
    except json.JSONDecodeError as exc:
        raise SourceError(f"{url}: malformed JSON: {exc}") from exc
    response = document.get(_RESPONSE_KEY) if isinstance(document, dict) else None
    if response is None or not isinstance(response, dict):
        raise SourceError(
            f"{url}: response lacks '{_RESPONSE_KEY}'"
            f" (got {sorted(document) if isinstance(document, dict) else type(document).__name__})"
            " — BindingDB schema drift"
        )
    affinities = response.get(_AFFINITIES_KEY)
    if not isinstance(affinities, list):
        # An absent/non-list affinities member is drift: the documented
        # empty answer is an explicit empty list.
        raise SourceError(
            f"{url}: '{_AFFINITIES_KEY}' is not a list:"
            f" {affinities!r}"
        )
    for i, row in enumerate(affinities):
        if not isinstance(row, dict):
            raise SourceError(f"{url}: affinity row {i} is not an object")
        missing = [f for f in _AFFINITY_FIELDS if f not in row]
        if missing:
            raise SourceError(
                f"{url}: affinity row {i} lacks field(s)"
                f" {', '.join(missing)} (BindingDB schema drift)"
            )
    return affinities


def fetch_affinities(
    accession: str,
    *,
    request: Callable[[str], bytes] | None = None,
) -> list[dict]:
    """Every affinity row served for ``accession`` (online).

    Queried per-accession (never batched across accessions) so each
    row's target mapping is exact. No affinity cutoff is passed, so
    the pull is never restricted to actives (design decision 6); the
    source answers ``[]`` for accessions with no ligands — the
    legitimate unmapped/empty case.
    """
    request = request or _request
    url = (
        f"{BASE}/getLigandsByUniprots?uniprot={accession}"
        f"&response=application/json"
    )
    return parse_affinities(request(url), url=url)