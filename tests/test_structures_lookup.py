"""Exact-structure lookup: cache read API and refresh with the egress
guard (tasks 5.1-5.3, offline halves). Network seams are injected fakes;
the only online tests live in test_structures_online.py.
"""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.ingest import EgressRefused
from bromodomain_triage.structures.lookup import (
    read_exact_lookup,
    refresh_exact_lookup,
)
from bromodomain_triage.structures import rcsb

B5_SMILES = "COCC(=O)NC1=CC=CC(NC(C)=O)=C1"
B5_ENTRIES = ["5QIA", "5QRT", "5R4Z", "5RB0", "7H2R"]


class FakeClient:
    """Injectable stand-in for the online client module."""

    def __init__(self, entry_ids=B5_ENTRIES, pfam_ids=("5R4Z",)):
        self.requested: list[str] = []
        self._entry_ids = entry_ids
        self._pfam_ids = pfam_ids

    def search_exact_structure(self, smiles: str) -> list[str]:
        self.requested.append(smiles)
        return list(self._entry_ids)

    def search_pfam_entries(self, pfam_id: str = rcsb.PFAM_BROMODOMAIN) -> list[str]:
        return list(self._pfam_ids)


@pytest.fixture
def registry(tmp_path):
    path = tmp_path / "compounds.sqlite"
    init_registry(path)
    with CompoundRegistry(path) as registry_:
        yield registry_


def _register_inhouse(registry):
    return registry.curate(
        B5_SMILES,
        source_kind="in_house",
        library_or_catalogue="DSI-poised library",
        plate="Plate 4",
        well="B5",
    )


def test_refresh_labels_by_pfam_membership(tmp_path, registry):
    cache = tmp_path / "cache.json"
    lookups = refresh_exact_lookup(
        [{"structure": B5_SMILES, "name": "Plate 4 B5"}],
        registry,
        allow_external_egress=True,
        cache_path=cache,
        client=FakeClient(),
        pfam_entries=["5R4Z"],
        pfam_entries_source="mined_store:test",
    )
    (lookup,) = lookups.values()
    labels = {e["pdb_id"]: e["label"] for e in lookup["entries"]}
    assert labels == {
        "5R4Z": "bromodomain",
        "5QIA": "non-bromodomain",
        "5QRT": "non-bromodomain",
        "5RB0": "non-bromodomain",
        "7H2R": "non-bromodomain",
    }
    assert lookup["label_basis"] == "pfam_membership"
    assert lookup["pfam_entries_count"] == 1
    assert "allow_external_egress=true" in lookup["egress"]
    assert lookup["retrieval_date"]
    compound_id = registry.curate(
        B5_SMILES, source_kind="vendor", library_or_catalogue="public"
    )
    cached = read_exact_lookup(compound_id, cache)
    assert cached["entries"] == lookup["entries"]


def test_refresh_refuses_confidential_compound_without_egress_flag(tmp_path, registry):
    _register_inhouse(registry)
    client = FakeClient()
    with pytest.raises(EgressRefused):
        refresh_exact_lookup(
            [{"structure": B5_SMILES, "name": "Plate 4 B5"}],
            registry,
            client=client,
            cache_path=tmp_path / "cache.json",
        )
    assert client.requested == []  # nothing transmitted (fail-closed)
    assert not (tmp_path / "cache.json").exists()


def test_refresh_enforces_guard_before_any_network(tmp_path, registry):
    _register_inhouse(registry)
    client = FakeClient()
    with pytest.raises(EgressRefused):
        refresh_exact_lookup(
            [
                {"structure": "CCO", "name": "public"},
                {"structure": B5_SMILES, "name": "Plate 4 B5"},
            ],
            registry,
            client=client,
            cache_path=tmp_path / "cache.json",
        )
    assert client.requested == []  # batch refused BEFORE any transmission


def test_explicit_egress_flag_is_the_sanctioned_path(tmp_path, registry):
    _register_inhouse(registry)
    client = FakeClient()
    lookups = refresh_exact_lookup(
        [{"structure": B5_SMILES, "name": "Plate 4 B5"}],
        registry,
        allow_external_egress=True,
        client=client,
        cache_path=tmp_path / "cache.json",
    )
    assert client.requested  # transmission happened...
    assert "allow_external_egress=true" in next(iter(lookups.values()))["egress"]


def test_refresh_uses_live_pfam_search_when_no_set_given(tmp_path, registry):
    client = FakeClient()
    lookups = refresh_exact_lookup(
        [{"structure": "CCO", "name": "public ethanol"}],
        registry,
        client=client,
        cache_path=tmp_path / "cache.json",
    )
    (lookup,) = lookups.values()
    assert lookup["pfam_entries_count"] == 1
    labels = {e["pdb_id"]: e["label"] for e in lookup["entries"]}
    assert labels["5R4Z"] == "bromodomain"
    assert labels["5QIA"] == "non-bromodomain"


def test_read_exact_lookup_miss(tmp_path):
    assert read_exact_lookup("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", tmp_path / "m.json") is None
