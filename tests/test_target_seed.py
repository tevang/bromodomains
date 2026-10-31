"""Offline tests for the committed curated seed table (task 1.4).

The seed is the authoritative, versioned target table; every normal
operation reads it offline. These tests never touch the network.
"""

from __future__ import annotations

import re

import pytest

from bromodomain_triage.targets import DEFAULT_SEED_PATH, DomainTarget, load_seed
from bromodomain_triage.targets.model import SEQUENCE_RE, TARGET_DOMAIN_ID_RE

HUMAN_ACCESSIONS_COUNT = 43
HUMAN_DOMAIN_COUNT = 59
FUNGAL_ACCESSIONS = {"Q5A4W8", "A0AAW0VEM6", "P35817"}


@pytest.fixture(scope="module")
def seed():
    return load_seed(DEFAULT_SEED_PATH)


def test_seed_loads_with_metadata_and_provenance(seed):
    assert seed.schema_version == 1
    assert seed.built_at and seed.retrieval_date
    # Provenance: every record names its source databases and retrieval date.
    for record in seed.records:
        assert "UniProt" in record.source and "InterPro" in record.source
        assert record.interpro_match_id == "IPR001487"
        assert record.retrieved_at == seed.retrieval_date


def test_seed_contains_one_record_per_domain_occurrence(seed):
    # The 43 reviewed human bromodomain proteins (59 domains) plus the
    # fungal targets; record counts must agree with the seed metadata.
    human = [r for r in seed.records if r.accession not in FUNGAL_ACCESSIONS]
    fungal = [r for r in seed.records if r.accession in FUNGAL_ACCESSIONS]
    assert len({r.accession for r in human}) == HUMAN_ACCESSIONS_COUNT
    assert len(human) == HUMAN_DOMAIN_COUNT
    assert len(fungal) == 6
    assert len(seed.records) == HUMAN_DOMAIN_COUNT + 6
    # No per-protein collapse of multi-domain proteins.
    counts: dict[str, int] = {}
    for record in seed.records:
        counts[record.accession] = counts.get(record.accession, 0) + 1
    assert counts["O60885"] == 2  # BRD4
    assert counts["Q86U86"] == 6  # PBRM1 polybromo
    assert len(counts) == len({r.accession for r in seed.records})
    ids = [r.target_domain_id for r in seed.records]
    assert len(ids) == len(set(ids))


def test_every_record_is_well_formed(seed):
    assert len(seed.records) > 0
    for record in seed.records:
        assert isinstance(record, DomainTarget)
        match = TARGET_DOMAIN_ID_RE.match(record.target_domain_id)
        assert match is not None, record.target_domain_id
        assert 1 <= record.start <= record.end
        assert SEQUENCE_RE.match(record.domain_sequence), record.target_domain_id
        assert len(record.domain_sequence) == record.end - record.start + 1
        assert record.organism.strip() and record.protein_name.strip()


def test_scenario_anchors_are_reproduced(seed):
    # Spec scenario "Two-domain protein": Q5A4W8 (CaBdf1) must yield
    # exactly 206-317 and 383-494, each carrying its own domain sequence.
    cabdf1 = [r for r in seed.records if r.accession == "Q5A4W8"]
    boundaries = sorted((r.start, r.end) for r in cabdf1)
    assert boundaries == [(206, 317), (383, 494)]
    ids = [r.target_domain_id for r in cabdf1]
    assert sorted(ids) == ["Q5A4W8:206-317", "Q5A4W8:383-494"]
    sequences = [r.domain_sequence for r in cabdf1]
    assert all(len(seq) == 112 for seq in sequences)
    assert len(set(sequences)) == 2  # each domain carries its OWN sequence


def test_fungal_targets_are_present_and_curated(seed):
    organisms = {r.accession: r.organism for r in seed.records if r.accession in FUNGAL_ACCESSIONS}
    assert "Candida albicans" in organisms["Q5A4W8"]
    assert "auris" in organisms["A0AAW0VEM6"].lower()
    assert "Saccharomyces cerevisiae" in organisms["P35817"]


def test_accession_mentions_are_unique_per_protein(seed):
    # An accession resolves to exactly one protein (ambiguity can only
    # arise across gene/protein mentions).
    by_accession: dict[str, set[str]] = {}
    for record in seed.records:
        by_accession.setdefault(record.accession, set()).add(record.organism)
    assert all(len(organisms) == 1 for organisms in by_accession.values())
    assert re.match(r"^[A-Z0-9]+$", "".join(by_accession)) is not None
