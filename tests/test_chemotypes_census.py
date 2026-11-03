"""Offline tests for the prevalence census (task 3.2; design decision 2).

- small-fixture universe rules + deterministic byte-identical regeneration;
- stale-fingerprint refusal on the committed artefact;
- committed-census reconciliation against the committed stores (counts
  reproducible — the expensive full recompute);
- soft ordering sanity (acetamide-class ≫ dihydroquinazolinone-class in the
  ChEMBL set) is REPORTED, never asserted (normative anchor list, SOFT).
"""

from __future__ import annotations

import copy
import json
import warnings
from pathlib import Path

import pytest

from bromodomain_triage.bioactivity.store import LICENCES
from bromodomain_triage.chemotypes.census import (
    CENSUS_PATH,
    CHEMBL_UNIVERSE_RULE,
    PDB_UNIVERSE_RULE,
    StaleFingerprintError,
    compile_census,
    compute_fingerprint,
    load_census,
    write_census,
)
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, load_library

REPO_ROOT = Path(__file__).resolve().parents[1]


def _structure_record(**overrides) -> dict:
    record = {
        "schema_version": 1,
        "pdb_id": "9AAA",
        "ccd": "TST",
        "ligand_instance": "A/TST",
        "entity_id": "2",
        "retained": True,
        "exclusion_reason": None,
        "heavy_atom_count": 5,
        "smiles": "CC(N)=O",
        "title": "'fixture structure'",
        "campaign": None,
        "campaign_basis": None,
        "domain_chain": "A",
        "domain_chain_label": "bromodomain",
        "uniprot_accession": "O15164",
        "target_domain_id": "O15164:899-1006",
        "contact_residues": [980],
        "contact_count": 1,
        "contacts_kac_asn": True,
        "kac_asn_position": 980,
        "kac_asn_basis": "fixture",
        "skip_reason": None,
        "retrieval_date": "2026-10-31",
        "retrieved_at": "2026-10-31T00:00:00+00:00",
        "miner": "fixture",
    }
    record.update(overrides)
    return record


def _bioactivity_record(**overrides) -> dict:
    record = {
        "schema_version": 1,
        "source": "chembl",
        "source_record_id": "1",
        "retrieval_date": "2026-10-31",
        "retrieved_at": "2026-10-31T00:00:00+00:00",
        "licence": LICENCES["chembl"],
        "target_accession": "O15164",
        "organism": "Homo sapiens",
        "target_protein_name": "Tripartite motif-containing protein 24",
        "source_target_ref": "chembl:CHEMBL4523582",
        "assay_id": "CHEMBL321",
        "assay_type": "B",
        "assay_description": "fixture assay",
        "doc_ref": "10.0000/fixture",
        "compound_ref": "CHEMBL1",
        "smiles": "CC(N)=O",
        "reported_type": "IC50",
        "reported_value": "1.0",
        "reported_relation": "=",
        "reported_units": "uM",
        "reported_pchembl": "6.0",
        "reported_comment": None,
        "classification": "active",
        "normalised_pactivity": 6.0,
        "pactivity_basis": "molar_conversion",
        "rejection_reason": None,
        "ledger_status": "skipped:already_ledgered",
        "miner": "fixture",
    }
    record.update(overrides)
    return record


@pytest.fixture()
def fixture_universe(tmp_path: Path) -> dict:
    """A tiny but schema-valid universe: 3+1 structure records, 3 chembl rows."""

    structure_records = [
        _structure_record(),  # acetamide, in universe
        _structure_record(  # acetamide + n-methyl-amide, in universe
            pdb_id="9AAB", ccd="TS2", ligand_instance="A/TS2", smiles="CNC(C)=O"
        ),
        _structure_record(  # unparseable -> counted skip, dropped from universe
            pdb_id="9AAC", ccd="TS3", ligand_instance="A/TS3", smiles="not_a_smiles"
        ),
        _structure_record(  # no contacts -> OUT of the PDB universe
            pdb_id="9AAD",
            ccd="TS4",
            ligand_instance="A/TS4",
            smiles="CC(N)=O",
            contact_residues=[],
            contact_count=0,
            contacts_kac_asn=None,
            kac_asn_position=None,
            kac_asn_basis=None,
        ),
        _structure_record(  # excluded record -> OUT
            pdb_id="9AAE",
            ccd="GOL",
            ligand_instance="A/GOL",
            retained=False,
            exclusion_reason="list:GOL",
            smiles=None,
            domain_chain=None,
            domain_chain_label=None,
            uniprot_accession=None,
            target_domain_id=None,
            contact_residues=None,
            contact_count=None,
            contacts_kac_asn=None,
            kac_asn_position=None,
            kac_asn_basis=None,
        ),
    ]
    structure_path = tmp_path / "structure_evidence.jsonl"
    structure_path.write_text(
        "".join(json.dumps(r) + "\n" for r in structure_records)
    )

    chembl_records = [
        _bioactivity_record(),  # acetamide, ledgered active -> in universe
        _bioactivity_record(  # benzene, ledgered active -> in universe, no motifs
            source_record_id="2", smiles="c1ccccc1", ledger_status="written"
        ),
        _bioactivity_record(  # rejected inactive acetamide -> OUT
            source_record_id="3",
            classification="inactive",
            normalised_pactivity=4.0,
            ledger_status="skipped:already_ledgered",
        ),
        _bioactivity_record(  # active but NOT ledgered -> OUT
            source_record_id="4",
            smiles="CNC(C)=O",
            normalised_pactivity=None,
            pactivity_basis=None,
            rejection_reason="non_molar_unit:%",
            reported_value="50",
            reported_units="%",
            ledger_status="rejected:non_molar_unit:%",
        ),
    ]
    chembl_dir = tmp_path / "chembl"
    chembl_dir.mkdir()
    (chembl_dir / "O15164.jsonl").write_text(
        "".join(json.dumps(r) + "\n" for r in chembl_records)
    )
    (chembl_dir / "manifest.json").write_text(
        json.dumps(
            {
                "layout": "per-target-jsonl-v1",
                "max_shard_bytes": 67108864,
                "n_records": len(chembl_records),
                "n_targets": 1,
                "schema_version": 1,
                "sources": ["chembl"],
                "targets": {
                    "O15164": {
                        "files": ["O15164.jsonl"],
                        "n_records": len(chembl_records),
                        "retrieval_dates": ["2026-10-31"],
                    }
                },
            }
        )
    )

    seed_path = tmp_path / "targets_seed.json"
    seed_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "records": [{"accession": "O15164", "start": 899, "end": 1006}],
            }
        )
    )
    return {
        "structure": structure_path,
        "chembl": chembl_dir,
        "seed": seed_path,
    }


def _compile_fixture(fixture_universe):
    library = load_library(LIBRARY_PATH)
    return compile_census(
        library=library,
        structure_store_path=fixture_universe["structure"],
        chembl_dir=fixture_universe["chembl"],
        seed_path=fixture_universe["seed"],
    )


def _motif_counts(document: dict, motif_id: str) -> dict:
    return next(m for m in document["motifs"] if m["id"] == motif_id)


def test_fixture_universe_rules_and_counts(fixture_universe):
    document = _compile_fixture(fixture_universe)

    assert document["binder_set_universe"] == {
        "pdb": PDB_UNIVERSE_RULE,
        "chembl": CHEMBL_UNIVERSE_RULE,
    }
    assert document["date"] == "2026-10-31"
    assert document["sets"]["pdb"] == {
        "n_records": 3,  # excluded record and contact-free record dropped upstream
        "n_distinct_compounds": 2,  # acetamide + N-methylacetamide; 'not_a_smiles' skipped
        "n_skipped_unparseable": 1,
    }
    assert document["sets"]["chembl"] == {
        "n_records": 2,  # ledgered actives only (rejected/inactive dropped)
        "n_distinct_compounds": 2,
        "n_skipped_unparseable": 0,
    }

    acetamide = _motif_counts(document, "acetamide")
    assert acetamide["pdb"] == {"count": 2, "fraction": 1.0}
    assert acetamide["chembl"] == {"count": 1, "fraction": 0.5}
    nma = _motif_counts(document, "n-methyl-amide")
    assert nma["pdb"] == {"count": 1, "fraction": 0.5}
    assert nma["chembl"] == {"count": 0, "fraction": 0.0}
    for motif in document["motifs"]:
        if motif["id"] not in {"acetamide", "n-methyl-amide"}:
            assert motif["pdb"]["count"] == 0
            assert motif["chembl"]["count"] == 0


def test_fixture_census_regeneration_is_byte_identical(fixture_universe, tmp_path):
    first = _compile_fixture(fixture_universe)
    second = _compile_fixture(fixture_universe)
    assert json.dumps(first, indent=2) == json.dumps(second, indent=2)

    out = write_census(first, tmp_path / "motif_prevalence.json")
    assert out.read_text() == json.dumps(first, indent=2) + "\n"
    # load through the fingerprint gate
    reloaded = load_census(out, load_library(LIBRARY_PATH))
    assert reloaded == json.loads(out.read_text())


def test_stale_fingerprint_refusal(fixture_universe, tmp_path):
    document = _compile_fixture(fixture_universe)
    out = write_census(document, tmp_path / "motif_prevalence.json")
    library = load_library(LIBRARY_PATH)

    stale = copy.deepcopy(document)
    stale["fingerprint"] = "0" * 64
    bad = write_census(stale, tmp_path / "stale.json")
    with pytest.raises(StaleFingerprintError, match="fingerprint mismatch"):
        load_census(bad, library)

    stale2 = copy.deepcopy(document)
    stale2["library_version"] = "999"
    bad2 = write_census(stale2, tmp_path / "stale2.json")
    with pytest.raises(StaleFingerprintError, match="library_version"):
        load_census(bad2, library)


def test_fingerprint_changes_with_library_content(fixture_universe):
    library = load_library(LIBRARY_PATH)
    fingerprint = compute_fingerprint(library)
    assert fingerprint == _compile_fixture(fixture_universe)["fingerprint"]
    tampered = copy.deepcopy(library)
    object.__setattr__(tampered, "version", "999")
    assert compute_fingerprint(tampered) != fingerprint


def test_committed_census_reconciles_against_committed_stores():
    """Full recompute of the committed artefact: counts reproducible + byte-identical.

    Expensive (standardises both binder sets); the whole point of task 3.2.
    """

    library = load_library(LIBRARY_PATH)
    committed = load_census(CENSUS_PATH, library)  # fingerprint gate passes
    recomputed = compile_census(library=library)
    assert recomputed == committed
    assert CENSUS_PATH.read_text() == json.dumps(recomputed, indent=2) + "\n"

    # SOFT anchor (decision 9): reported, NEVER asserted.
    acetamide = _motif_counts(recomputed, "acetamide")["chembl"]["count"]
    dhqu = _motif_counts(recomputed, "dihydroquinazolinone")["chembl"]["count"]
    if not acetamide > dhqu * 5:
        warnings.warn(
            f"soft ordering sanity FAILED (report-only): acetamide-class "
            f"({acetamide}) not ≫ dihydroquinazolinone-class ({dhqu}) in ChEMBL set",
            stacklevel=1,
        )
    else:
        warnings.warn(
            f"soft ordering sanity holds (report-only): acetamide-class "
            f"{acetamide} vs dihydroquinazolinone-class {dhqu} in ChEMBL set",
            stacklevel=1,
        )
