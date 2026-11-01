"""Online-only ChEMBL web-services client (design decision 1).

The ChEMBL network surface of the capability: ``www.ebi.ac.uk/chembl/api/data``
— target lookup by UniProt accession (``target.json?
target_components__accession=...``, SINGLE PROTEIN targets only) and the
full activity table of a target (``activity.json?target_chembl_id=...``,
paged through ``page_meta.next``). Nothing else in the package touches
ChEMBL; the offline check never runs this module's fetchers (tests
inject recorded responses, following the structures/seed precedent).

Discipline (mirrors ``structures.rcsb``): retry/backoff via
:mod:`.transport`; response parsing pinned to the keys below so ChEMBL
schema drift surfaces loudly (design risk section); NO server-side
filter of any kind is ever applied (design decision 6 — retrieval is
never restricted to actives, so ``limit`` is the only query parameter
besides the target key). A target with no activities legitimately
answers ``activities: []`` — that is the empty-in-band case, distinct
from transport errors.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Iterator
from urllib.parse import urljoin

from .errors import SourceError
from .transport import get_bytes

BASE = "https://www.ebi.ac.uk/chembl/api/data"

#: Pinned response keys (schema-drift tripwires, design risk section).
_TARGET_COLLECTION = "targets"
_ACTIVITY_COLLECTION = "activities"
_PAGE_META_KEYS = ("limit", "next", "offset", "previous", "total_count")

#: Activity-record fields the miner reads (presence validated per record;
#: values may legitimately be null — null is data, absence is drift).
_ACTIVITY_FIELDS = (
    "activity_id",
    "assay_chembl_id",
    "assay_description",
    "assay_type",
    "canonical_smiles",
    "molecule_chembl_id",
    "pchembl_value",
    "standard_type",
    "standard_relation",
    "standard_value",
    "standard_units",
    "relation",
    "value",
    "units",
    "activity_comment",
    "data_validity_comment",
    "document_chembl_id",
    "document_journal",
    "document_year",
    "target_chembl_id",
    "target_organism",
    "target_pref_name",
)

_REQUEST_TIMEOUT_NOTE = "transport policy in .transport (retry/backoff)"


def _request(url: str) -> bytes:
    return get_bytes(url)


def _load_json(body: bytes, url: str):
    try:
        return json.loads(body)
    except json.JSONDecodeError as exc:
        raise SourceError(f"{url}: malformed JSON: {exc}") from exc


def _check_page_meta(document: dict, url: str) -> dict:
    meta = document.get("page_meta")
    if not isinstance(meta, dict) or any(k not in meta for k in _PAGE_META_KEYS):
        raise SourceError(
            f"{url}: response lacks a complete page_meta"
            f" {sorted(meta) if isinstance(meta, dict) else meta!r}"
            f" (expected keys {sorted(_PAGE_META_KEYS)})"
        )
    return meta


def parse_target_lookup(body: bytes | dict, *, url: str = "<fixture>") -> list[dict]:
    """Target documents of a target-lookup response (pinned parsing).

    Returns the raw list of target dicts; the caller selects the SINGLE
    PROTEIN mapping. An empty list is the legitimate "no mapping" case.
    """
    document = _load_json(body, url) if isinstance(body, (bytes, str)) else body
    if not isinstance(document, dict) or not isinstance(
        document.get(_TARGET_COLLECTION), list
    ):
        raise SourceError(
            f"{url}: target lookup response lacks a '{_TARGET_COLLECTION}'"
            f" list: {sorted(document) if isinstance(document, dict) else type(document).__name__}"
        )
    _check_page_meta(document, url)
    return document[_TARGET_COLLECTION]


def lookup_single_protein_target(
    accession: str,
    *,
    request: Callable[[str], bytes] | None = None,
) -> str | None:
    """ChEMBL target id of the SINGLE PROTEIN target for ``accession``.

    Online. Returns ``None`` when ChEMBL maps no single-protein target
    for the accession (the legitimate unmapped case, recorded as a
    mapping status by the miner — never an error). Raises
    :class:`SourceError` when MORE THAN ONE single-protein target is
    served (ambiguous mapping is loud, never guessed) or the response
    is truncated/schema-drifted.
    """
    request = request or _request
    url = (
        f"{BASE}/target.json?target_components__accession={accession}"
        f"&limit=1000"
    )
    targets = parse_target_lookup(request(url), url=url)
    single = [
        t
        for t in targets
        if t.get("target_type") == "SINGLE PROTEIN"
        and any(
            c.get("accession") == accession
            for c in t.get("target_components", [])
            if isinstance(c, dict)
        )
    ]
    if not single:
        return None
    ids = sorted({t["target_chembl_id"] for t in single})
    if len(ids) > 1:
        raise SourceError(
            f"{url}: accession {accession} maps to {len(ids)} SINGLE PROTEIN"
            f" ChEMBL targets {ids}; refusing to guess"
        )
    return ids[0]


def parse_activity_page(
    body: bytes, *, url: str = "<fixture>"
) -> tuple[list[dict], str | None, int]:
    """One activities page: ``(records, next_url, total_count)``.

    Pinned parsing: every record must carry the pinned field set (null
    values are data; ABSENT keys are schema drift → :class:`SourceError`).
    """
    document = _load_json(body, url)
    if not isinstance(document, dict) or not isinstance(
        document.get(_ACTIVITY_COLLECTION), list
    ):
        raise SourceError(
            f"{url}: activity response lacks an '{_ACTIVITY_COLLECTION}'"
            f" list: {sorted(document) if isinstance(document, dict) else type(document).__name__}"
        )
    meta = _check_page_meta(document, url)
    total_count = meta["total_count"]
    if not isinstance(total_count, int) or total_count < 0:
        raise SourceError(
            f"{url}: page_meta.total_count is not a non-negative integer:"
            f" {total_count!r}"
        )
    next_href = meta["next"]
    # ``next`` is host-absolute (``/chembl/api/data/activity.json?…``)
    # on the live API — urljoin handles that AND a full-URL form; a
    # naive prefix join doubled the path (live 2026-10-31: every target
    # with >1000 activities 404'd its second page).
    next_url = urljoin(BASE, next_href) if next_href else None
    records = document[_ACTIVITY_COLLECTION]
    for i, record in enumerate(records):
        if not isinstance(record, dict):
            raise SourceError(f"{url}: activity record {i} is not an object")
        missing = [f for f in _ACTIVITY_FIELDS if f not in record]
        if missing:
            raise SourceError(
                f"{url}: activity record {i} lacks field(s)"
                f" {', '.join(missing)} (ChEMBL schema drift)"
            )
    return records, next_url, total_count


def fetch_activities(
    target_chembl_id: str,
    *,
    request: Callable[[str], bytes] | None = None,
    page_limit: int = 1000,
    polite_sleep: Callable[[], None] | None = None,
) -> Iterator[dict]:
    """Yield EVERY activity record of one ChEMBL target (online, paged).

    Pagination follows ``page_meta.next`` to exhaustion — the run refuses
    to truncate silently: the aggregate served count is checked against
    the first page's ``total_count`` and any mismatch raises. No
    server-side filter is ever applied (design decision 6): actives and
    inactives are pulled alike.
    """
    request = request or _request
    first_url = (
        f"{BASE}/activity.json?target_chembl_id={target_chembl_id}"
        f"&limit={page_limit}"
    )
    url: str | None = first_url
    expected: int | None = None
    served = 0
    while url is not None:
        records, next_url, total = parse_activity_page(request(url), url=url)
        if expected is None:
            expected = total
        served += len(records)
        if next_url is not None and not records:
            # Defensive: a "next" page that serves nothing must not loop
            # forever — that is drift, surfaced loudly.
            raise SourceError(
                f"{url}: empty page with a 'next' link — refusing to"
                " loop or truncate"
            )
        for record in records:
            yield record
        url = next_url
        if url is not None and polite_sleep is not None:
            polite_sleep()
    if served != expected:
        raise SourceError(
            f"{first_url}: ChEMBL served {served} activity records but"
            f" page_meta.total_count promised {expected} — refusing to"
            " truncate silently"
        )
