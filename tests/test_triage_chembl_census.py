"""Offline transport/cache contracts for the disclosed-hit ChEMBL census."""

from __future__ import annotations

import csv
import json
from copy import deepcopy
from urllib.parse import parse_qs, unquote, urlsplit

import pytest

from bromodomain_triage.bioactivity.errors import SourceError
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.matches import FIXTURE_HITS_CSV
from bromodomain_triage.triage.chembl_census import (
    CENSUS_ANCHORS,
    CensusAnchorError,
    _activity_count,
    _lookup_exact_molecule,
    _molecule_candidates,
    census_disclosed_hits_chembl,
    load_chembl_lookup,
    verify_census_anchors,
)


def _json(value: object) -> bytes:
    return json.dumps(value).encode()


def _molecule(smiles: str, chembl_id: str) -> dict:
    return {
        "molecule_chembl_id": chembl_id,
        "molecule_structures": {"canonical_smiles": smiles},
    }


def _recorded_request(url: str) -> bytes:
    """Replay the eight normative live responses from the public fixture only."""

    query = parse_qs(urlsplit(url).query)
    if "/molecule.json" in url:
        smiles = query["molecule_structures__canonical_smiles__exact"][0]
        matches = [
            (row["hit"], chembl_id)
            for row in csv.DictReader(FIXTURE_HITS_CSV.open(newline="", encoding="utf-8"))
            if standardise_structure(row["smiles"]).parent_smiles == smiles
            for chembl_id, _ in [CENSUS_ANCHORS[row["hit"]]]
            if chembl_id is not None
        ]
        molecules = [_molecule(smiles, chembl_id) for _, chembl_id in matches]
        return _json({"molecules": molecules, "page_meta": {"total_count": len(molecules)}})
    assert "/activity.json" in url
    chembl_id = query["molecule_chembl_id"][0]
    count = next(count for cid, count in CENSUS_ANCHORS.values() if cid == chembl_id)
    return _json({
        "activities": [{"molecule_chembl_id": chembl_id}] if count else [],
        "page_meta": {"total_count": count},
    })


def test_census_replays_all_anchors_and_writes_cache(tmp_path):
    path = tmp_path / "lookup.json"
    document = census_disclosed_hits_chembl(
        out_path=path, request=_recorded_request, retrieval_date="2026-11-06"
    )
    assert path.exists()
    assert document["retrieval_date"] == "2026-11-06"
    assert document["licence"]
    assert len(document["lookups"]) == 8
    assert document["lookups"]["Plate 5 F8"]["chembl_activity_records"] == 4
    assert document["lookups"]["Plate 1 E7"]["chembl_id"] == "CHEMBL4547512"
    assert len(document["no_match_hits"]) == 6
    assert load_chembl_lookup(path) == document


def test_census_anchor_contradiction_writes_nothing(tmp_path):
    path = tmp_path / "lookup.json"

    def drifted(url: str) -> bytes:
        body = json.loads(_recorded_request(url))
        if "/activity.json" in url and "CHEMBL67676" in url:
            body["page_meta"]["total_count"] = 5
        return _json(body)

    with pytest.raises(CensusAnchorError, match=r"observed=.*CHEMBL67676"):
        census_disclosed_hits_chembl(out_path=path, request=drifted)
    assert not path.exists()
    assert not path.with_suffix(".json.tmp").exists()


def test_molecule_lookup_no_match_has_auditable_empty_candidate_list():
    smiles = "CC(=O)Nc1ccccc1"
    compound_id = standardise_structure(smiles).inchikey
    seen: list[str] = []

    def request(url: str) -> bytes:
        seen.append(url)
        return _json({"molecules": [], "page_meta": {"total_count": 0}})

    chembl_id, audit = _lookup_exact_molecule(smiles, compound_id, request)
    assert chembl_id is None
    assert audit["match_status"] == "no_exact_standardised_parent_match"
    assert audit["candidate_molecule_chembl_ids"] == []
    assert unquote(seen[0]).endswith(f"{smiles}&limit=100")


def test_molecule_lookup_requires_exact_standardised_identity():
    standardised = standardise_structure("CC(=O)Nc1ccccc1")
    body = _json({
        "molecules": [_molecule("CCO", "CHEMBL1")],
        "page_meta": {"total_count": 1},
    })
    chembl_id, audit = _lookup_exact_molecule(
        standardised.parent_smiles, standardised.inchikey, lambda _: body
    )
    assert chembl_id is None
    assert audit["candidate_molecule_chembl_ids"] == ["CHEMBL1"]


def test_molecule_lookup_rejects_ambiguous_exact_ids():
    standardised = standardise_structure("CC(=O)Nc1ccccc1")
    smiles = standardised.parent_smiles
    body = _json({
        "molecules": [_molecule(smiles, "CHEMBL2"), _molecule(smiles, "CHEMBL1")],
        "page_meta": {"total_count": 2},
    })
    with pytest.raises(SourceError, match="ambiguously.*CHEMBL1.*CHEMBL2"):
        _lookup_exact_molecule(smiles, standardised.inchikey, lambda _: body)


@pytest.mark.parametrize(
    "body, message",
    [
        ({"molecules": []}, "page_meta"),
        ({"molecules": [], "page_meta": {"total_count": 1}}, "truncated"),
        ({"molecules": [None], "page_meta": {"total_count": 1}}, "not an object"),
    ],
)
def test_molecule_payload_schema_drift_raises(body, message):
    with pytest.raises(SourceError, match=message):
        _molecule_candidates(body, "test://molecule")


@pytest.mark.parametrize(
    "body, message",
    [
        ({"activities": [], "page_meta": {}}, "total_count"),
        ({"activities": [], "page_meta": {"total_count": 1}}, "representative"),
        ({"activities": [{}], "page_meta": {"total_count": 0}}, "non-empty"),
    ],
)
def test_activity_count_schema_drift_raises(body, message):
    with pytest.raises(SourceError, match=message):
        _activity_count(body, "test://activity")


def test_malformed_json_is_not_an_empty_match():
    with pytest.raises(SourceError, match="malformed JSON"):
        _molecule_candidates(
            __import__("bromodomain_triage.triage.chembl_census", fromlist=["_json_document"])
            ._json_document(b"not-json", "test://molecule"),
            "test://molecule",
        )


def test_cache_loader_rejects_structure_and_anchor_drift(tmp_path):
    path = tmp_path / "lookup.json"
    document = census_disclosed_hits_chembl(
        out_path=None, request=_recorded_request, retrieval_date="2026-11-06"
    )
    damaged = deepcopy(document)
    del damaged["lookups"]["Plate 4 B5"]["match_audit"]
    path.write_text(json.dumps(damaged), encoding="utf-8")
    with pytest.raises(ValueError, match="match audit"):
        load_chembl_lookup(path)

    damaged = deepcopy(document)
    damaged["lookups"]["Plate 4 B5"]["chembl_activity_records"] = 1
    path.write_text(json.dumps(damaged), encoding="utf-8")
    with pytest.raises(CensusAnchorError):
        load_chembl_lookup(path)


def test_direct_anchor_verifier_rejects_missing_and_additional_hits():
    lookups = census_disclosed_hits_chembl(
        out_path=None, request=_recorded_request, retrieval_date="2026-11-06"
    )["lookups"]
    verify_census_anchors(lookups)
    with pytest.raises(CensusAnchorError):
        verify_census_anchors({key: value for key, value in lookups.items() if key != "Plate 4 B5"})
    additional = dict(lookups)
    additional["extra"] = {"chembl_id": None, "chembl_activity_records": 0}
    with pytest.raises(CensusAnchorError):
        verify_census_anchors(additional)
