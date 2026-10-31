"""Resolution API tests (task 2.2)."""

from __future__ import annotations

import pytest

from bromodomain_triage.targets import (
    AmbiguousTargetError,
    TargetNotFoundError,
    load_seed,
    resolve,
)

CALB = "Candida albicans (strain SC5314 / ATCC MYA-2876)"
SCER = "Saccharomyces cerevisiae (strain ATCC 204508 / S288c)"


@pytest.fixture(scope="module")
def seed():
    return load_seed()


def test_accession_resolves_to_exactly_two_records_with_own_sequences(seed):
    # Spec scenario "Two-domain protein".
    records = resolve("Q5A4W8", seed=seed)
    assert sorted(r.target_domain_id for r in records) == [
        "Q5A4W8:206-317",
        "Q5A4W8:383-494",
    ]
    assert [len(r.domain_sequence) for r in records] == [112, 112]
    assert records[0].domain_sequence != records[1].domain_sequence


def test_accession_resolution_is_case_insensitive(seed):
    records = resolve("q5a4w8", seed=seed)
    assert {r.target_domain_id for r in records} == {
        "Q5A4W8:206-317",
        "Q5A4W8:383-494",
    }


def test_unqualified_multi_organism_mention_errors_with_candidates(seed):
    # "BDF1" names genes in C. albicans AND S. cerevisiae: never a guess.
    with pytest.raises(AmbiguousTargetError) as excinfo:
        resolve("BDF1", seed=seed)
    candidates = {acc for acc, _name, _org in excinfo.value.candidates}
    assert candidates == {"Q5A4W8", "P35817"}
    assert "organism" in str(excinfo.value).lower()


def test_protein_name_mention_is_ambiguous_across_organisms(seed):
    with pytest.raises(AmbiguousTargetError):
        resolve("Bromodomain-containing factor 1", seed=seed)


def test_organism_qualifier_disambiguates(seed):
    records = resolve("BDF1", organism=CALB, seed=seed)
    assert {r.target_domain_id for r in records} == {
        "Q5A4W8:206-317",
        "Q5A4W8:383-494",
    }
    records = resolve("BDF1", organism=SCER, seed=seed)
    assert {r.target_domain_id for r in records} == {
        "P35817:145-256",
        "P35817:312-423",
    }
    with pytest.raises(TargetNotFoundError):
        resolve("BDF1", organism="Homo sapiens", seed=seed)


def test_gene_and_synonym_resolution(seed):
    by_gene = resolve("BRD4", organism="Homo sapiens", seed=seed)
    assert len(by_gene) == 2
    assert {r.accession for r in by_gene} == {"O60885"}
    # Gene synonyms resolve too ("HUNK1" is a curated BRD4 synonym).
    by_synonym = resolve("hunk1", seed=seed)
    assert {r.accession for r in by_synonym} == {"O60885"}


def test_unreviewed_fungal_target_resolves_by_accession(seed):
    records = resolve("A0AAW0VEM6", seed=seed)
    assert len(records) == 2
    assert all(r.accession == "A0AAW0VEM6" for r in records)


def test_unknown_mention_raises_not_found(seed):
    with pytest.raises(TargetNotFoundError):
        resolve("NOT_A_PROTEIN", seed=seed)
    with pytest.raises(TargetNotFoundError):
        resolve("BRD42", seed=seed)


def test_empty_mention_is_an_error(seed):
    from bromodomain_triage.targets import TargetResolutionError

    with pytest.raises(TargetResolutionError):
        resolve("", seed=seed)
    with pytest.raises(TargetResolutionError):
        resolve("   ", seed=seed)
