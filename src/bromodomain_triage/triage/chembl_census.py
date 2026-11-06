"""Compound-level ChEMBL census for the eight PUBLIC disclosed fixture hits.

The only network entry point in :mod:`bromodomain_triage.triage` is
:func:`census_disclosed_hits_chembl`. It reads SMILES exclusively from the
committed public acceptance fixture (never the confidential in-house registry),
resolves their standardised parent structures against ChEMBL, and obtains the
all-target activity-record count from ChEMBL's ``page_meta.total_count``. The
result is pinned to a committed JSON cache for every offline consumer.

A production run verifies all eight normative anchors BEFORE writing the cache.
Any disagreement raises :class:`CensusAnchorError` with the complete observed and
expected mappings; it must never be repaired by hand-editing a result.
"""

from __future__ import annotations

import csv
import json
from collections.abc import Callable, Mapping
from datetime import date
from pathlib import Path
from urllib.parse import quote

from bromodomain_triage.bioactivity.errors import SourceError
from bromodomain_triage.bioactivity.store import LICENCES
from bromodomain_triage.bioactivity.transport import get_bytes
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.matches import FIXTURE_HITS_CSV

REPO_ROOT = Path(__file__).resolve().parents[3]
CHEMBL_LOOKUP_PATH = REPO_ROOT / "data" / "triage" / "disclosed_hit_chembl_lookup.json"
CHEMBL_API_BASE = "https://www.ebi.ac.uk/chembl/api/data"
CACHE_SCHEMA_VERSION = 1

CENSUS_ANCHORS: Mapping[str, tuple[str | None, int]] = {
    "Plate 4 B5": (None, 0),
    "Plate 4 E6": (None, 0),
    "Plate 5 F8": ("CHEMBL67676", 4),
    "Plate 1 E7": ("CHEMBL4547512", 6),
    "Plate 11 D6": (None, 0),
    "Plate 5 E9": (None, 0),
    "Plate 2 B8": (None, 0),
    "Plate 4 F6": (None, 0),
}


class CensusAnchorError(RuntimeError):
    """The live ChEMBL census contradicts a normative disclosed-hit anchor."""


def _json_document(body: bytes | str | Mapping[str, object], url: str) -> Mapping[str, object]:
    if isinstance(body, Mapping):
        return body
    try:
        document = json.loads(body)
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise SourceError(f"{url}: malformed JSON: {exc}") from exc
    if not isinstance(document, dict):
        raise SourceError(f"{url}: expected a JSON object")
    return document


def _molecule_candidates(document: Mapping[str, object], url: str) -> tuple[list[dict], int]:
    molecules = document.get("molecules")
    meta = document.get("page_meta")
    if not isinstance(molecules, list) or not isinstance(meta, dict):
        raise SourceError(f"{url}: molecule response lacks molecules/page_meta")
    total = meta.get("total_count")
    if not isinstance(total, int) or total < 0:
        raise SourceError(f"{url}: invalid page_meta.total_count {total!r}")
    # Refuse a truncated candidate list rather than guessing between exact ids.
    if len(molecules) != total:
        raise SourceError(
            f"{url}: served {len(molecules)} molecule candidates but total_count={total}; "
            "refusing a truncated exact-structure lookup"
        )
    if any(not isinstance(molecule, dict) for molecule in molecules):
        raise SourceError(f"{url}: molecule candidate is not an object")
    return molecules, total


def _activity_count(document: Mapping[str, object], url: str) -> int:
    activities = document.get("activities")
    meta = document.get("page_meta")
    if not isinstance(activities, list) or not isinstance(meta, dict):
        raise SourceError(f"{url}: activity response lacks activities/page_meta")
    total = meta.get("total_count")
    if not isinstance(total, int) or total < 0:
        raise SourceError(f"{url}: invalid page_meta.total_count {total!r}")
    # limit=1 is intentional: total_count is the complete all-target census;
    # activity values themselves are outside this compound-level lookup's scope.
    if total > 0 and len(activities) != 1:
        raise SourceError(f"{url}: expected one representative activity, got {len(activities)}")
    if total == 0 and activities:
        raise SourceError(f"{url}: non-empty activities with total_count=0")
    return total


def _lookup_exact_molecule(
    smiles: str,
    compound_id: str,
    request: Callable[[str], bytes],
) -> tuple[str | None, dict]:
    url = (
        f"{CHEMBL_API_BASE}/molecule.json?molecule_structures__canonical_smiles__exact="
        f"{quote(smiles, safe='')}&limit=100"
    )
    candidates, _ = _molecule_candidates(_json_document(request(url), url), url)
    candidate_ids = sorted(
        str(molecule.get("molecule_chembl_id"))
        for molecule in candidates
        if molecule.get("molecule_chembl_id") is not None
    )
    exact_ids: set[str] = set()
    for molecule in candidates:
        chembl_id = molecule.get("molecule_chembl_id")
        structures = molecule.get("molecule_structures")
        candidate_smiles = structures.get("canonical_smiles") if isinstance(structures, dict) else None
        if not chembl_id or not candidate_smiles:
            continue
        try:
            candidate_id = standardise_structure(str(candidate_smiles)).inchikey
        except Exception as exc:
            raise SourceError(
                f"{url}: cannot standardise returned molecule {chembl_id}: {exc}"
            ) from exc
        if candidate_id == compound_id:
            exact_ids.add(str(chembl_id))
    if len(exact_ids) > 1:
        raise SourceError(
            f"{url}: exact standardised structure maps ambiguously to {sorted(exact_ids)}"
        )
    chembl_id = next(iter(exact_ids)) if exact_ids else None
    status = "matched" if chembl_id else "no_exact_standardised_parent_match"
    return chembl_id, {
        "match_status": status,
        "candidate_molecule_chembl_ids": candidate_ids,
        "molecule_query_url": url,
    }


def _observed_anchors(lookups: Mapping[str, Mapping[str, object]]) -> dict[str, list[object]]:
    return {
        hit: [lookup["chembl_id"], lookup["chembl_activity_records"]]
        for hit, lookup in sorted(lookups.items())
    }


def verify_census_anchors(lookups: Mapping[str, Mapping[str, object]]) -> None:
    """Fail hard on any missing, additional, or contradictory disclosed-hit result."""

    observed = _observed_anchors(lookups)
    expected = {hit: [chembl_id, count] for hit, (chembl_id, count) in sorted(CENSUS_ANCHORS.items())}
    if observed != expected:
        raise CensusAnchorError(
            "live ChEMBL census contradicts normative anchors; no cache written\n"
            f"observed={json.dumps(observed, sort_keys=True)}\n"
            f"expected={json.dumps(expected, sort_keys=True)}"
        )


def census_disclosed_hits_chembl(
    *,
    out_path: str | Path | None = CHEMBL_LOOKUP_PATH,
    request: Callable[[str], bytes] | None = None,
    retrieval_date: str | None = None,
) -> dict:
    """Run the explicit ONLINE disclosed-hit census and optionally commit its cache.

    There is deliberately no fixture-path parameter: egress-safe public SMILES
    come only from ``fragment_hit_evidence_dossier.csv``. Tests inject ``request``
    to replay transport responses without network I/O. Offline pipeline code uses
    :func:`load_chembl_lookup` instead and therefore cannot reach this function
    inadvertently.
    """

    request = request or get_bytes
    with FIXTURE_HITS_CSV.open(newline="", encoding="utf-8") as handle:
        fixture_rows = list(csv.DictReader(handle))
    if {row["hit"] for row in fixture_rows} != set(CENSUS_ANCHORS) or len(fixture_rows) != 8:
        raise CensusAnchorError("public fixture hit identities differ from the census anchors")

    lookups: dict[str, dict] = {}
    for row in fixture_rows:
        standardised = standardise_structure(row["smiles"])
        chembl_id, audit = _lookup_exact_molecule(
            standardised.parent_smiles, standardised.inchikey, request
        )
        count = 0
        if chembl_id is not None:
            activity_url = (
                f"{CHEMBL_API_BASE}/activity.json?molecule_chembl_id={quote(chembl_id)}"
                "&limit=1"
            )
            count = _activity_count(_json_document(request(activity_url), activity_url), activity_url)
        lookups[row["hit"]] = {
            "compound_id": standardised.inchikey,
            "query_smiles": standardised.parent_smiles,
            "chembl_id": chembl_id,
            "chembl_activity_records": count,
            "match_audit": audit,
        }

    verify_census_anchors(lookups)
    document = {
        "schema_version": CACHE_SCHEMA_VERSION,
        "fixture": "bromodomain_openspec_prompts/fixtures/fragment_hit_evidence_dossier.csv",
        "scope": "exact standardised-parent molecule identity; all ChEMBL activity records on any target",
        "retrieval_date": retrieval_date or date.today().isoformat(),
        "licence": LICENCES["chembl"],
        "lookups": lookups,
        "no_match_hits": sorted(hit for hit, lookup in lookups.items() if lookup["chembl_id"] is None),
    }
    if out_path is not None:
        path = Path(out_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(path.suffix + ".tmp")
        temporary.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        temporary.replace(path)
    return document


def load_chembl_lookup(path: str | Path = CHEMBL_LOOKUP_PATH) -> dict:
    """Load and structurally validate the committed census cache (OFFLINE only)."""

    document = json.loads(Path(path).read_text(encoding="utf-8"))
    if document.get("schema_version") != CACHE_SCHEMA_VERSION:
        raise ValueError("unsupported disclosed-hit ChEMBL census cache schema")
    if not document.get("retrieval_date") or not document.get("licence"):
        raise ValueError("ChEMBL census cache lacks retrieval date or licence")
    lookups = document.get("lookups")
    if not isinstance(lookups, dict):
        raise ValueError("ChEMBL census cache lacks a lookups object")
    verify_census_anchors(lookups)
    for hit, lookup in lookups.items():
        if not lookup.get("compound_id") or not lookup.get("query_smiles"):
            raise ValueError(f"ChEMBL census cache entry {hit} lacks compound/query identity")
        audit = lookup.get("match_audit")
        if not isinstance(audit, dict) or not audit.get("match_status"):
            raise ValueError(f"ChEMBL census cache entry {hit} lacks its match audit")
        if lookup["chembl_id"] is None and lookup["chembl_activity_records"] != 0:
            raise ValueError(f"no-match ChEMBL census entry {hit} has activity records")
    return document


__all__ = [
    "CENSUS_ANCHORS",
    "CHEMBL_LOOKUP_PATH",
    "CensusAnchorError",
    "census_disclosed_hits_chembl",
    "load_chembl_lookup",
    "verify_census_anchors",
]
