"""Offline transport/cache contracts for the disclosed-hit ChEMBL census."""

from __future__ import annotations

import json
from copy import deepcopy
from urllib.parse import parse_qs, unquote, urlsplit

import pytest

from bromodomain_triage.bioactivity.errors import SourceError
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.triage.chembl_census import (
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


# Explicit structural transport fixtures, deliberately independent of CENSUS_ANCHORS.
# Both positive molecules are recovered only by full InChIKey: a SMILES-filter miss
# must not be interpreted as ChEMBL absence.
_INCHIKEY_RESPONSES = {
    "OLFVKJUZBCQROA-UHFFFAOYSA-N": _molecule(
        "CN(C)S(=O)(=O)c1ccc(N)nc1", "CHEMBL4547512"
    ),
    "CTDFBRMMEMHBEO-UHFFFAOYSA-N": _molecule(
        "CNC(=O)c1ccc(S(N)(=O)=O)cc1", "CHEMBL67676"
    ),
}
_ACTIVITY_TOTALS = {"CHEMBL4547512": 6, "CHEMBL67676": 4}


def _recorded_request(url: str) -> bytes:
    """Replay structural ChEMBL responses without consulting the expected anchors."""

    query = parse_qs(urlsplit(url).query)
    if "/molecule.json" in url:
        if "molecule_structures__canonical_smiles__exact" in query:
            molecules = []
        else:
            inchikey = query["molecule_structures__standard_inchi_key"][0]
            molecule = _INCHIKEY_RESPONSES.get(inchikey)
            molecules = [deepcopy(molecule)] if molecule is not None else []
        return _json({"molecules": molecules, "page_meta": {"total_count": len(molecules)}})
    assert "/activity.json" in url
    chembl_id = query["molecule_chembl_id"][0]
    count = _ACTIVITY_TOTALS[chembl_id]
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
    for hit, lookup in document["lookups"].items():
        queries = lookup["match_audit"]["queries"]
        assert set(queries) == {"canonical_smiles_exact", "standard_inchikey"}
        assert queries["canonical_smiles_exact"]["match_status"] == (
            "no_exact_standardised_parent_match"
        )
        assert queries["canonical_smiles_exact"]["candidate_molecule_chembl_ids"] == []
        expected_hit = hit in {"Plate 5 F8", "Plate 1 E7"}
        assert queries["standard_inchikey"]["match_status"] == (
            "exact_standardised_parent_match" if expected_hit else "no_exact_standardised_parent_match"
        )
        assert lookup["match_audit"]["matched_by"] == (
            ["standard_inchikey"] if expected_hit else []
        )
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


def test_molecule_lookup_dual_empty_queries_prove_audited_absence():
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
    assert audit["matched_by"] == []
    assert all(query["candidate_molecule_chembl_ids"] == [] for query in audit["queries"].values())
    assert unquote(seen[0]).endswith(f"{smiles}&limit=100")
    assert unquote(seen[1]).endswith(f"{compound_id}&limit=100")


def test_molecule_lookup_recovers_smiles_miss_by_full_inchikey():
    standardised = standardise_structure("CC(=O)Nc1ccccc1")

    def request(url: str) -> bytes:
        query = parse_qs(urlsplit(url).query)
        molecules = (
            [_molecule(standardised.parent_smiles, "CHEMBL-INCHIKEY")]
            if "molecule_structures__standard_inchi_key" in query
            else []
        )
        return _json({"molecules": molecules, "page_meta": {"total_count": len(molecules)}})

    chembl_id, audit = _lookup_exact_molecule(
        standardised.parent_smiles, standardised.inchikey, request
    )
    assert chembl_id == "CHEMBL-INCHIKEY"
    assert audit["matched_by"] == ["standard_inchikey"]
    assert audit["queries"]["canonical_smiles_exact"]["candidate_molecule_chembl_ids"] == []
    assert audit["candidate_molecule_chembl_ids"] == ["CHEMBL-INCHIKEY"]


def test_molecule_lookup_unifies_duplicate_ids_before_local_verification():
    standardised = standardise_structure("CC(=O)Nc1ccccc1")
    body = _json({
        "molecules": [_molecule(standardised.parent_smiles, "CHEMBL1")],
        "page_meta": {"total_count": 1},
    })
    chembl_id, audit = _lookup_exact_molecule(
        standardised.parent_smiles, standardised.inchikey, lambda _: body
    )
    assert chembl_id == "CHEMBL1"
    assert audit["candidate_molecule_chembl_ids"] == ["CHEMBL1"]
    assert audit["matched_by"] == ["canonical_smiles_exact", "standard_inchikey"]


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


@pytest.mark.parametrize("failure", ["http", "json"])
def test_second_query_transport_or_json_error_never_becomes_absence(failure):
    standardised = standardise_structure("CC(=O)Nc1ccccc1")

    def request(url: str) -> bytes:
        if "molecule_structures__standard_inchi_key=" in url:
            if failure == "http":
                raise SourceError("test://inchikey HTTP 503")
            return b"not-json"
        return _json({"molecules": [], "page_meta": {"total_count": 0}})

    with pytest.raises(SourceError, match="HTTP 503" if failure == "http" else "malformed JSON"):
        _lookup_exact_molecule(standardised.parent_smiles, standardised.inchikey, request)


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
    del damaged["lookups"]["Plate 4 B5"]["match_audit"]["queries"]["standard_inchikey"]
    path.write_text(json.dumps(damaged), encoding="utf-8")
    with pytest.raises(ValueError, match="dual-query audit"):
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
