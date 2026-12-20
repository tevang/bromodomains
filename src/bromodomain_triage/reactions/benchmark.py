"""Audit the archival bromodomain benchmark without granting it source rights.

The legacy bundle contains ten reaction rows. Nine are compound-specific steps
supported by the Hewings and Fish papers; B3alt is a series-level instantiation.
The article XMLs identify ACS AuthorChoice terms. Archived copies of the cited
terms permit noncommercial research and educational reuse. Production records
are independently reviewed against the sources, outside this archive audit.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any


COMPOUND_SPECIFIC_IDS = ("A1", "A2", "A3", "A4", "A5", "A6", "B1", "B2", "B3")
COMPATIBILITY_FILENAMES = ("bromodomain_routes.json", "bromodomain_ground_truth_routes.csv")
ACS_TERMS_URL = "http://pubs.acs.org/page/policy/authorchoice_termsofuse.html"
ACS_TERMS_STATUS = "verified_archived_noncommercial_terms"
ACS_TERMS_EVIDENCE = {
    "canonical_url": ACS_TERMS_URL,
    "direct_retrieval_status": "unavailable_http_403",
    "scope": "Noncommercial research and education under section 2",
    "adaptation_notice": (
        "This is an unofficial adaptation of an article that appeared in an ACS publication. "
        "ACS has not endorsed the content of this adaptation or the context of its use."
    ),
    "captures": [
        {
            "uri": "https://web.archive.org/web/20150906193527id_/" + ACS_TERMS_URL,
            "sha256": "3034e7a1695e67ecd29ce48557e67c0a40ed07a8aa2ba808263c59228df06b81",
        },
        {
            "uri": "https://web.archive.org/web/20250827190026id_/" + ACS_TERMS_URL,
            "sha256": "bddbda03bf1f8071c08eed436378c7adaa6611b241644569a2316e249dbcf579",
        },
    ],
}
ACS_ARTICLES = {
    "hewings_2011": {
        "doi": "10.1021/jm200640v",
        "pmcid": "PMC3188285",
        "license_statement": "ACS AuthorChoice Terms & Conditions",
        "terms_url": ACS_TERMS_URL,
        "pmc_oai_sha256": "4b09630909edb26f6b8e1524301f9061e4218357a0ca15905df296de152ba103",
        "crossref_metadata_sha256": "302a96172c8b9d2b8a1654613a46c06fba3ce07e3b0b9570afe24a1c7e66ac60",
    },
    "fish_2012": {
        "doi": "10.1021/jm3010515",
        "pmcid": "PMC3506127",
        "license_statement": "ACS AuthorChoice Terms & Conditions",
        "terms_url": ACS_TERMS_URL,
        "pmc_oai_sha256": "c4deb68738fdf13952a61e0f33c0d695e14937f34557d7e1e86f6cc6b8b786b2",
        "crossref_metadata_sha256": "5e4ed2460c4ea4bab06543932a6bcd2d0bc83fc4773b4225138364248b3dc8a4",
    },
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[3]


def _routes(path: Path) -> dict[str, Any]:
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError("benchmark route document must be an object")
    return document


def compound_specific_candidates(route_document: dict[str, Any]) -> tuple[dict[str, Any], ...]:
    """Return the nine source-backed candidates, excluding series-level B3alt.

    Each item preserves source fields verbatim and labels the actual evidence
    basis. The legacy copies are ineligible for direct admission to the store.
    """
    rows: list[dict[str, Any]] = []
    for route_id, route in route_document.items():
        for step in route.get("steps", []):
            if step.get("id") in COMPOUND_SPECIFIC_IDS:
                rows.append({
                    "route_id": route_id,
                    **step,
                    "evidence_kind": "scheme_only" if step.get("id") == "B1" else step.get("source_basis"),
                    "procedure_reported": step.get("id") != "B1",
                    "curation_status": "archived_evidence_candidate",
                    "source_terms_status": ACS_TERMS_STATUS,
                    "record_eligible": False,
                })
        alternative = route.get("alternative_last_step")
        if alternative and alternative.get("id") == "B3alt":
            rows.append({
                "route_id": route_id,
                **alternative,
                "curation_status": "benchmark_compatibility_only",
                "source_terms_status": ACS_TERMS_STATUS,
                "record_eligible": False,
            })
    return tuple(rows)


def benchmark_audit(root: Path | None = None) -> dict[str, Any]:
    """Build a deterministic audit summary from the committed archival JSON."""
    root = root or _repo_root()
    legacy = root / "public_chemical_reaction_data/published_routes/bromodomain_routes.json"
    document = _routes(legacy)
    candidates = compound_specific_candidates(document)
    steps = {item["id"]: item for item in candidates}
    if set(steps) != {*COMPOUND_SPECIFIC_IDS, "B3alt"}:
        raise ValueError("archival benchmark must contain the expected ten step identifiers")
    b1 = steps["B1"]
    if b1.get("source_basis") != "reaction scheme and reported resynthesis" or b1.get("yield_pct") is not None:
        raise ValueError("B1 must remain scheme evidence with no reported yield")
    b3alt = steps["B3alt"]
    if b3alt.get("source_basis") != "series-level alternate route":
        raise ValueError("B3alt must retain series-level source basis")
    a6 = steps["A6"]
    return {
        "schema_version": 1,
        "compatibility_record_count": 10,
        "compound_specific_candidate_count": 9,
        "licensed_curated_record_count": 0,
        "curation_candidates": [
            {"route_id": row["route_id"], "step_id": row["id"],
             "source_basis": row["source_basis"], "evidence_kind": row["evidence_kind"],
             "procedure_reported": row["procedure_reported"],
             "source_terms_status": row["source_terms_status"],
             "record_eligible": row["record_eligible"]}
            for row in candidates if row["id"] != "B3alt"
        ],
        "compatibility_only": [{"step_id": "B3alt", "reason":
            "series-level benchmark instantiation without independent compound-specific evidence"}],
        "source_terms": ACS_ARTICLES,
        "source_terms_evidence": ACS_TERMS_EVIDENCE,
        "a6_identity_audit": {
            "comparison": "inchikey_block",
            "product_inchikey": "AONNGYBECNOVTK-UHFFFAOYSA-N",
            "structure_ligand_inchikey": "AONNGYBECNOVTK-SNVBAGLBSA-N",
            "exact_match": False,
            "candidate_only": True,
            "pdb_id": "3SVG",
        },
        "b3_identity_audit": {
            "comparison": "full_inchikey",
            "ligand_inchikey": "TXZPMHLMPKIUGK-UHFFFAOYSA-N",
            "pdb_id": "4E96",
        },
        "a6_source_basis": a6["source_basis"],
    }


def verify_compatibility_artifact(root: Path | None = None) -> None:
    """Require byte-for-byte copies of the ten archival route exports."""
    root = root or _repo_root()
    source_dir = root / "public_chemical_reaction_data/published_routes"
    compatibility_dir = root / "public_chemical_reaction_data/benchmark_compatibility"
    for name in COMPATIBILITY_FILENAMES:
        if (source_dir / name).read_bytes() != (compatibility_dir / name).read_bytes():
            raise ValueError(f"benchmark compatibility artifact differs from archive: {name}")
    with (compatibility_dir / "bromodomain_ground_truth_routes.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 10 or {row["step_id"] for row in rows} != {*COMPOUND_SPECIFIC_IDS, "B3alt"}:
        raise ValueError("compatibility CSV must preserve exactly the ten archival steps")


def write_benchmark_audit(path: Path, root: Path | None = None) -> None:
    """Write the audit snapshot without materializing reaction rows."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(benchmark_audit(root), indent=2, sort_keys=True) + "\n", encoding="utf-8")
