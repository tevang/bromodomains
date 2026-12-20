from hashlib import sha256
import json

import pytest

from bromodomain_triage.orchestration.models import canonical_json, fingerprint
from bromodomain_triage.reactions.annotations import TaxonomyPin, build_annotations
from bromodomain_triage.reactions.universe import UniverseSnapshot
from bromodomain_triage.targets.seed import load_seed


LIGAND = "TXZPMHLMPKIUGK-UHFFFAOYSA-N"


def make_snapshot(tmp_path, members):
    document = {"members": members}
    return UniverseSnapshot(fingerprint(document), tmp_path / "snapshot.json", canonical_json(document))


def member(domain, row_id, evidence_type="structural_pose"):
    return {"compound_id": LIGAND, "target_domain_id": domain.target_domain_id,
            "target": domain.to_dict(), "evidence_type": evidence_type, "ledger_row_id": row_id,
            "assay_description": "binding to somebody else's rodent bromodomain"}


def taxonomy(domains, organism):
    accession = domains[0].accession
    sequence = ["X"] * max(domain.end for domain in domains)
    for domain in domains:
        sequence[domain.start - 1:domain.end] = domain.domain_sequence
    raw = json.dumps({"primaryAccession": accession, "sequence": {"value": "".join(sequence)},
                      "organism": organism}).encode()
    pin = TaxonomyPin(accession, f"https://rest.uniprot.org/uniprotkb/{accession}.json",
                      "2026-12-20", sha256(raw).hexdigest())
    return pin, raw


def test_retains_distinct_domains_organisms_and_evidence_types(tmp_path):
    seed = load_seed()
    human = sorted((domain for domain in seed.records if domain.accession == "O60885"),
                   key=lambda domain: domain.start)
    assert len(human) == 2
    fungal = next(domain for domain in seed.records if domain.organism.startswith("Candida albicans"))
    snapshot = make_snapshot(tmp_path, [member(human[0], "one"), member(human[0], "two"),
                                      member(human[0], "three", "direct_measurement"),
                                      member(human[1], "four"), member(fungal, "five")])
    pins = {human[0].accession: taxonomy(human, {"taxonId": 9606, "scientificName": "Homo sapiens"}),
            fungal.accession: taxonomy([fungal], {"taxonId": 237561, "scientificName": fungal.organism})}
    rows = build_annotations(snapshot, [LIGAND], pins)
    assert len(rows) == 4
    assert {row.target_domain_id for row in rows} == {domain.target_domain_id for domain in (*human, fungal)}
    assert {row.ncbi_taxon_id for row in rows} == {9606, 237561}
    one = next(row for row in rows if row.ledger_row_ids == ("one", "two"))
    assert one.domain_sequence == human[0].domain_sequence
    assert one.organism_scientific_name == "Homo sapiens"
    assert one.evidence_type == "structural_pose"
    assert one.taxonomy_source == pins[human[0].accession][0]
    assert all(row.universe_digest == snapshot.digest for row in rows)


def test_protein_id_and_tampered_taxonomy_fail_closed(tmp_path):
    domain = load_seed().records[0]
    valid = member(domain, "one")
    protein_only = {**valid, "target_domain_id": domain.accession}
    with pytest.raises(ValueError, match="curated domain identity"):
        build_annotations(make_snapshot(tmp_path, [protein_only]), [LIGAND], {})
    pin, raw = taxonomy([domain], {})
    with pytest.raises(ValueError, match="digest mismatch"):
        build_annotations(make_snapshot(tmp_path, [valid]), [LIGAND], {domain.accession: (pin, raw + b' ')})


def test_unresolved_organism_has_no_seed_or_assay_text_fallback(tmp_path):
    domain = load_seed().records[0]
    snapshot = make_snapshot(tmp_path, [member(domain, "one")])
    pin = taxonomy([domain], {"taxonId": 9606})
    row, = build_annotations(snapshot, [LIGAND], {domain.accession: pin})
    assert row.ncbi_taxon_id == 9606
    assert row.organism_scientific_name is None
    assert row.organism_resolution_status == "scientific_name_unavailable"
    row, = build_annotations(snapshot, [LIGAND], {})
    assert row.ncbi_taxon_id is None and row.organism_scientific_name is None
    assert row.organism_resolution_status == "uniprot_unavailable"
