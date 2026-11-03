"""Online-only PubChem PUG-REST client (design decision 1).

The PubChem network surface of the capability:
``pubchem.ncbi.nlm.nih.gov/rest/pug`` —

- ``assay/target/accession/{accession}/aids/JSON``: AIDs of the assays
  PubChem maps to a UniProt accession (a 404 whose fault body is
  ``PUGREST.NotFound`` = the legitimate unmapped case,
  :class:`SourceNotFoundError`; any OTHER sustained 404 — bare body,
  proxy page — is a counted FAILURE via :class:`SourceError`, never a
  silent unmapped, review round 1 F5);
- ``assay/aid/{aid}/concise/JSON``: the complete per-(SID × target)
  activity table of one assay (AID-level activity outcomes plus
  dose-response values where present, design decision 1);
- ``compound/cid/{cids}/property/ConnectivitySMILES,InChIKey/JSON``:
  batch compound identities for the tested samples.

Discipline (mirrors ``structures.rcsb``): retry/backoff via
:mod:`.transport` with ``Retry-After`` honoured (PUG-REST answers
429/503 when its rate budget is exceeded; the miner's politeness pacing
keeps us under the NCBI guideline of no more than ~3 requests/second,
recorded in openspec/project.md); response parsing pinned to the shapes
below — PUG-REST schema drift surfaces loudly (design risk section).
Nothing else in the package touches PubChem.
"""

from __future__ import annotations

import json
from collections.abc import Callable

from .errors import SourceError, SourceNotFoundError
from .transport import get_bytes

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

#: Pinned concise-table column set (schema-drift tripwire). The concise
#: endpoint serves exactly these columns, in this order, as of the
#: fixture capture on 2026-10-31.
CONCISE_COLUMNS = (
    "AID",
    "SID",
    "CID",
    "Activity Outcome",
    "Target Accession",
    "Target GeneID",
    "Activity Value [uM]",
    "Activity Name",
    "Assay Name",
    "Assay Type",
    "PubMed ID",
    "RNAi",
)

#: PubChem Activity Outcome vocabulary (PUG-REST documented values).
OUTCOME_VOCAB = ("Active", "Inactive", "Inconclusive", "Unspecified", "Probe")

#: Scale policy (design decision 11 / the run's recorded adaptation): an
#: AID whose summary SID count exceeds this bound is NOT pulled at all —
#: pulling a multi-hundred-MB single-CHTS concise table is unmanageable —
#: and the assay (id, name, SID count) is recorded verbatim in the run
#: report's truncation census, never silently subselected. Every other
#: AID is fetched COMPLETE (all concise rows, all targets).
PUBCHEM_MAX_ROWS_PER_AID = 50_000

#: Assay-summary fields the miner reads (pinned parsing; the summary
#: endpoint serves these keys per AID as of 2026-10-31).
_SUMMARY_COLLECTION = "AssaySummaries"
_SUMMARY_LIST = "AssaySummary"
_SUMMARY_FIELDS = ("AID", "Name", "SIDCountAll")


def _request(url: str) -> bytes:
    return get_bytes(url)


def _load_json(body: bytes, url: str):
    try:
        return json.loads(body)
    except json.JSONDecodeError as exc:
        raise SourceError(f"{url}: malformed JSON: {exc}") from exc


def parse_aid_list(body: bytes, *, url: str = "<fixture>") -> list[int]:
    """AID list of a target-accession query (pinned parsing).

    ``IdentifierList.AID`` must be a list of integer-like ids; the list
    IS the complete mapping for the accession (PUG-REST answers the
    unmapped case with 404, not with an empty list, so an empty list
    here is drift → :class:`SourceError`).
    """
    document = _load_json(body, url)
    aids = None
    if isinstance(document, dict):
        aids = document.get("IdentifierList", {}).get("AID")
    if not isinstance(aids, list) or not aids:
        raise SourceError(
            f"{url}: AID-list response lacks a non-empty"
            " IdentifierList.AID list (the unmapped case must be HTTP 404"
            " PUGREST.NotFound, not an empty list — drift?)"
        )
    try:
        return sorted({int(a) for a in aids})
    except (TypeError, ValueError) as exc:
        raise SourceError(f"{url}: non-integer AID in list: {exc}") from exc


def list_target_aids(
    accession: str,
    *,
    request: Callable[[str], bytes] | None = None,
) -> list[int] | None:
    """Every AID mapped to ``accession`` (online), or ``None`` (unmapped).

    ``None`` means PubChem answered 404 with an authoritative
    ``PUGREST.NotFound`` fault body — the legitimate no-assays case,
    recorded by the miner as the mapping status
    ``unmapped:no_target_aids`` (never an error). Any OTHER terminal 404
    (bare body, proxy page, a spurious burst outlasting the transport's
    retry budget) raises :class:`SourceError` — the miner counts it as
    ``failed:...`` in ``failed_queries`` and never silently records an
    unmapped status on a failure burst (review round 1, F5). Note the
    empty AID LIST is NOT a legitimate "no mapping" either — that would
    be drift and raises in :func:`parse_aid_list`.
    """
    request = request or _request
    url = f"{BASE}/assay/target/accession/{accession}/aids/JSON"
    try:
        return parse_aid_list(request(url), url=url)
    except SourceNotFoundError:
        return None


def parse_aid_summary(body: bytes, *, url: str = "<fixture>") -> dict:
    """One AID's summary record (pinned parsing).

    Returns ``{"aid": int, "name": str, "sid_count_all": int}`` — the
    document-count fields are the scale signal used by the truncation
    policy (the concise row count expands per (SID × target), but the
    SID count is the binding pre-fetch proxy).
    """
    document = _load_json(body, url)
    summaries = (
        document.get(_SUMMARY_COLLECTION, {}).get(_SUMMARY_LIST)
        if isinstance(document, dict)
        else None
    )
    if not isinstance(summaries, list) or len(summaries) != 1:
        raise SourceError(
            f"{url}: summary response lacks a single"
            f" {_SUMMARY_COLLECTION}.{_SUMMARY_LIST} entry:"
            f" {sorted(document) if isinstance(document, dict) else type(document).__name__}"
        )
    entry = summaries[0]
    missing = [f for f in _SUMMARY_FIELDS if f not in entry]
    if missing:
        raise SourceError(
            f"{url}: summary entry lacks field(s) {', '.join(missing)}"
            " (PUG-REST schema drift)"
        )
    try:
        return {
            "aid": int(entry["AID"]),
            "name": str(entry["Name"]),
            "sid_count_all": int(entry["SIDCountAll"]),
        }
    except (TypeError, ValueError) as exc:
        raise SourceError(f"{url}: non-integer summary field: {exc}") from exc


def fetch_aid_summary(
    aid: int,
    *,
    request: Callable[[str], bytes] | None = None,
) -> dict:
    """The assay-summary record of one AID (online).

    Queried BEFORE the concise table so the truncation policy can skip
    unmanageably large AIDs without downloading them; 404 propagates as
    :class:`SourceNotFoundError` (drift for an AID the source itself
    mapped — recorded loudly by the miner).
    """
    request = request or _request
    url = f"{BASE}/assay/aid/{aid}/summary/JSON"
    return parse_aid_summary(request(url), url=url)


def parse_concise_table(
    body: bytes, *, url: str = "<fixture>"
) -> list[dict[str, str]]:
    """One assay's complete concise table as row dicts (pinned parsing).

    Each returned dict is keyed by :data:`CONCISE_COLUMNS`; values are
    the verbatim cell strings (possibly empty). An assay with no data
    rows yields ``[]`` — a legitimate empty (the AID exists but serves
    no rows), distinct from transport errors.
    """
    document = _load_json(body, url)
    table = document.get("Table") if isinstance(document, dict) else None
    columns = None
    if isinstance(table, dict):
        columns = table.get("Columns", {}).get("Column")
    if not columns:
        raise SourceError(
            f"{url}: concise response lacks Table.Columns.Column"
            " (PUG-REST schema drift)"
        )
    if tuple(columns) != CONCISE_COLUMNS:
        raise SourceError(
            f"{url}: concise column set drifted: {columns!r}"
            f" (expected {list(CONCISE_COLUMNS)!r})"
        )
    rows = table.get("Row", [])
    out: list[dict[str, str]] = []
    for i, row in enumerate(rows):
        cells = row.get("Cell") if isinstance(row, dict) else None
        if not isinstance(cells, list) or len(cells) != len(CONCISE_COLUMNS):
            raise SourceError(
                f"{url}: row {i} does not match the column layout:"
                f" {row!r}"
            )
        out.append({name: str(value) for name, value in zip(columns, cells)})
    return out


def fetch_aid_rows(
    aid: int,
    *,
    request: Callable[[str], bytes] | None = None,
) -> list[dict[str, str]]:
    """The complete activity table of one AID (online, concise format).

    A 404 here is NOT a mapping case (the AID came from the source's own
    target mapping): it propagates as :class:`SourceNotFoundError` so the
    shard failure is recorded and loud.
    """
    request = request or _request
    url = f"{BASE}/assay/aid/{aid}/concise/JSON"
    return parse_concise_table(request(url), url=url)


def parse_compound_properties(
    body: bytes, *, url: str = "<fixture>"
) -> dict[int, dict[str, str]]:
    """CID → property dict of a compound-property response."""
    document = _load_json(body, url)
    properties = None
    if isinstance(document, dict):
        properties = document.get("PropertyTable", {}).get("Properties")
    if not isinstance(properties, list):
        raise SourceError(
            f"{url}: property response lacks PropertyTable.Properties"
            " (PUG-REST schema drift)"
        )
    out: dict[int, dict[str, str]] = {}
    for entry in properties:
        if not isinstance(entry, dict) or "CID" not in entry:
            raise SourceError(f"{url}: property entry lacks CID: {entry!r}")
        cid = int(entry["CID"])
        out[cid] = {
            key: str(value) for key, value in entry.items() if key != "CID"
        }
    return out


def fetch_cid_smiles(
    cids: list[int],
    *,
    request: Callable[[str], bytes] | None = None,
    batch_size: int = 200,
    polite_sleep: Callable[[], None] | None = None,
) -> dict[int, dict[str, str]]:
    """ConnectivitySMILES/InChIKey for CIDs (online, batched).

    Batches of ``batch_size`` per request (PUG-REST URL-length budget);
    CIDs served with no/empty ConnectivitySMILES are returned with an
    empty string — the miner treats them as ``skipped:no_smiles`` audit
    cases, never guessed structures.
    """
    request = request or _request
    merged: dict[int, dict[str, str]] = {}
    for i in range(0, len(cids), batch_size):
        batch = cids[i : i + batch_size]
        joined = ",".join(str(c) for c in batch)
        url = (
            f"{BASE}/compound/cid/{joined}/property/"
            "ConnectivitySMILES,InChIKey/JSON"
        )
        merged.update(parse_compound_properties(request(url), url=url))
        if polite_sleep is not None and i + batch_size < len(cids):
            polite_sleep()
    return merged
