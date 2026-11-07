"""Public observation integrity, taxonomy, and non-seeded ledger replay."""

from __future__ import annotations

from copy import deepcopy
import pytest

from bromodomain_triage.chemistry import CompoundRegistry, init_db as init_registry
from bromodomain_triage.ledger import Ledger, init_db as init_ledger
from bromodomain_triage.promiscuity.build_observations import build_observation_records
from bromodomain_triage.promiscuity.models import PromiscuityValidationError
from bromodomain_triage.promiscuity.observations import (
    expected_non_bromodomain_pairs,
    read_observations,
    validate_observations,
    write_observations,
)
from bromodomain_triage.promiscuity.ledger_writer import write_observed_binding_rows
from bromodomain_triage.promiscuity.recurrence import assess_recurrence


@pytest.fixture(scope="module")
def observations():
    return read_observations()


def test_committed_store_covers_exactly_all_fifteen_public_occurrences(observations):
    assert len(observations) == 15
    assert len(expected_non_bromodomain_pairs()) == 15
    assert len({r["observation_id"] for r in observations}) == 15
    assert all(r["retrieval_date"] == "2026-11-07" for r in observations)
    assert all(r["data_use_terms"]["pdb_ccd"]["licence"] == "CC0-1.0" for r in observations)
    assert all("SIFTS" in r["data_use_terms"]["sifts_uniprot"]["attribution"] for r in observations)
    assert not any("/tmp" in str(value) for r in observations for value in r.values())


def test_f8_has_five_exact_normative_classes_and_sifts_identities(observations):
    f8 = {r["pdb_id"]: r for r in observations if r["compound_id"] == "CTDFBRMMEMHBEO-UHFFFAOYSA-N"}
    assert set(f8) == {"5S39", "5S5N", "7G95", "7HMM", "7IMS"}
    assert all(r["ccd"] == "W0Y" for r in f8.values())
    assert {pdb: r["target_class_name"] for pdb, r in f8.items()} == {
        "5S39": "Viral non-structural protein",
        "5S5N": "Tubulin-tyrosine ligase",
        "7G95": "Rho guanine nucleotide exchange factor",
        "7HMM": "E3 ubiquitin-protein ligase",
        "7IMS": "Viral nucleoprotein",
    }
    expected = {
        "5S39": ("P0DTD1", 3, 1025, 167),
        "5S5N": ("A0A8V0Z8P0", 1, 1, 378),
        "7G95": ("Q92974", 3, 206, 243),
        "7HMM": ("Q62191", 9, 291, 180),
        "7IMS": ("P0DTC9", 3, 250, 115),
    }
    for pdb, (accession, entity_begin, ref_begin, length) in expected.items():
        row = f8[pdb]
        assert (row["uniprot_accession"], row["entity_beg_seq_id"], row["ref_beg_seq_id"], row["alignment_length"]) == expected[pdb]
        assert row["target_sequence"] == row["deposited_entity_sequence"][entity_begin - 1 : entity_begin - 1 + length]
        assert row["target_end"] == ref_begin + length - 1
        assert "no ligand-residue contacts asserted" in row["selection_basis"]
    recurrence = assess_recurrence(f8["5S39"]["compound_id"], observations)
    assert recurrence.pdb_entry_count == recurrence.observed_class_count == recurrence.unrelated_group_count == 5
    assert recurrence.promiscuity_liability
    assert set(recurrence.target_classes) == {r["target_class_name"] for r in f8.values()}
    assert len(recurrence.evidence_refs) == 5


def test_all_other_ligand_mappings_and_repeated_nucleoprotein_context(observations):
    by_pdb = {r["pdb_id"]: r for r in observations}
    assert {p for p, r in by_pdb.items() if r["ccd"] == "GWA"} == {"5QIA", "5QRT", "5RB0", "7H2R"}
    assert {p for p, r in by_pdb.items() if r["ccd"] == "K24"} == {"5QJT", "7H3N", "7HKM", "7IM4"}
    assert by_pdb["5RW0"]["ccd"] == "WGD"
    assert by_pdb["7HU1"]["ccd"] == "A1BM3"
    assert by_pdb["7IM4"]["target_class_id"] == by_pdb["7IMS"]["target_class_id"] == "viral_nucleoprotein"
    # The non-isomeric CCD descriptor does not erase the cache's observed stereo identity.
    wgd = by_pdb["5RW0"]
    assert wgd["ccd_inchikey"] == "VIPXLPYFNQHHKS-WPRPVWTQSA-N"
    assert "@" in wgd["source_smiles"] and "@" not in wgd["ccd_smiles"]


def test_malformed_mismatch_ambiguity_duplicate_and_hash_tampering_fail(observations, tmp_path):
    good = deepcopy(observations[0])
    mutations = []
    bad = deepcopy(good); bad["target_end"] += 1; mutations.append(bad)
    bad = deepcopy(good); bad["target_sequence"] = "A" * len(good["target_sequence"]); mutations.append(bad)
    bad = deepcopy(good); bad["ccd_inchikey"] = "AAAAAAAAAAAAAA-AAAAAAAAAA-A"; mutations.append(bad)
    bad = deepcopy(good); bad["target_class_name"] = "contradictory"; mutations.append(bad)
    bad = deepcopy(good); bad["target_start"] = 1; bad["target_end"] = 1; mutations.append(bad)
    bad = deepcopy(good); bad["observation_hash"] = "0" * 64; mutations.append(bad)
    for bad in mutations:
        assert validate_observations([bad]), bad
    missing_key = deepcopy(good)
    missing_key.pop("pdb_id")
    assert any("missing selected observation key" in error for error in validate_observations([missing_key]))
    assert any("record must be a mapping" in error for error in validate_observations([None]))

    duplicated = [good, deepcopy(good)]
    assert any("duplicate" in error for error in validate_observations(duplicated))
    expected = {(good["compound_id"], good["pdb_id"])}
    missing = validate_observations([], expected_pairs=expected)
    assert any("missing exact-cache" in error for error in missing)
    with pytest.raises(PromiscuityValidationError, match="coverage"):
        write_observations([], tmp_path / "missing.jsonl", expected_pairs=expected)
    assert not (tmp_path / "missing.jsonl").exists()


def test_atomic_write_is_deterministic(observations, tmp_path):
    first = tmp_path / "observed.jsonl"
    second = tmp_path / "second.jsonl"
    expected = expected_non_bromodomain_pairs()
    write_observations(reversed(observations), first, expected_pairs=expected)
    write_observations(observations, second, expected_pairs=expected)
    assert first.read_bytes() == second.read_bytes()
    assert read_observations(first) == read_observations(second)


def test_observed_replay_is_idempotent_nonseeded_and_exact(observations, tmp_path):
    init_ledger(tmp_path / "ledger.sqlite")
    init_registry(tmp_path / "compounds.sqlite")
    with Ledger(tmp_path / "ledger.sqlite") as ledger, CompoundRegistry(tmp_path / "compounds.sqlite") as registry:
        first = write_observed_binding_rows(observations, ledger, registry)
        second = write_observed_binding_rows(observations, ledger, registry)
        assert len(first.written_ids) == 15
        assert second.written_ids == [] and len(second.skipped) == 15
        rows = ledger.query({"evidence_type": "structural_pose", "run_id": "replay-promiscuity-observed-binding-v1"})
        assert len(rows) == 15
        by_ref = {r["provenance_ref"]: r for r in rows}
        for observation in observations:
            entities = f"{observation['nonpolymer_entity_id'].rsplit('_', 1)[1]}/{observation['polymer_entity_id'].rsplit('_', 1)[1]}"
            row = by_ref[f"{observation['pdb_id']}/{observation['ccd']}/{entities}"]
            assert row["target_sequence"] == observation["target_sequence"]
            assert row["target_domain_id"] == observation["target_domain_id"]
            assert row["assay_observable"] == "modelled ligand in selected polymer entity"
            assert "binding_context=non_bromodomain" in row["infra_note"]
            assert observation["observation_hash"] in row["infra_note"]
        assert not any(row["target_domain_id"].startswith("Q5A4W8:") for row in rows)


def test_replay_rejects_bad_batch_before_ledger_append(observations, tmp_path):
    init_ledger(tmp_path / "ledger.sqlite")
    init_registry(tmp_path / "compounds.sqlite")
    bad = deepcopy(observations)
    bad[-1]["target_sequence"] = "A" * bad[-1]["alignment_length"]
    with Ledger(tmp_path / "ledger.sqlite") as ledger, CompoundRegistry(tmp_path / "compounds.sqlite") as registry:
        with pytest.raises(PromiscuityValidationError):
            write_observed_binding_rows(bad, ledger, registry)
        assert not ledger.query({"evidence_type": "structural_pose"})
