"""Public observation integrity, taxonomy, and non-seeded ledger replay."""

from __future__ import annotations

from copy import deepcopy
import pytest

from bromodomain_triage.chemistry import CompoundRegistry, init_db as init_registry
from bromodomain_triage.ledger import Ledger, init_db as init_ledger
from bromodomain_triage.promiscuity.build_observations import build_observation_records
from bromodomain_triage.promiscuity.models import PromiscuityValidationError
from bromodomain_triage.promiscuity.observations import (
    TARGET_CLASSES,
    expected_non_bromodomain_pairs,
    finalise_observation,
    observation_provenance_ref,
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


def _observed_correction(stored, run_id, **changes):
    replacement = {
        key: value for key, value in stored.items()
        if key not in {"id", "superseded_by", "created_at"}
    }
    replacement.update(agent="observed-binding-curator", run_id=run_id, **changes)
    return replacement


def _observed_stores(tmp_path):
    init_ledger(tmp_path / "ledger.sqlite")
    init_registry(tmp_path / "compounds.sqlite")
    return Ledger(tmp_path / "ledger.sqlite"), CompoundRegistry(tmp_path / "compounds.sqlite")


def test_observed_replay_never_resurrects_corrected_observation(observations, tmp_path):
    observation = observations[0]
    provenance_ref = observation_provenance_ref(observation)
    ledger, registry = _observed_stores(tmp_path)
    with ledger, registry:
        first = write_observed_binding_rows([observation], ledger, registry)
        predecessor = ledger.query({"id": first.written_ids[0]})[0]
        successor_id = ledger.supersede(
            predecessor["id"],
            _observed_correction(
                predecessor, "observation-correction",
                infra_note=predecessor["infra_note"] + " curated_correction=review-1",
            ),
        )
        for _ in range(2):
            replay = write_observed_binding_rows([observation], ledger, registry)
            assert replay.written_ids == []
            assert replay.skipped[0]["reason"] == "corrected_current_present"
        assert [row["id"] for row in ledger.query({"provenance_ref": provenance_ref})] == [
            successor_id
        ]
        history = ledger.query({"provenance_ref": provenance_ref}, include_superseded=True)
        assert len(history) == 2
        assert next(row for row in history if row["id"] == predecessor["id"])["superseded_by"] == successor_id


def test_observed_replay_respects_corrected_provenance_key(observations, tmp_path):
    observation = observations[0]
    old_ref = observation_provenance_ref(observation)
    new_ref = old_ref + "/corrected"
    ledger, registry = _observed_stores(tmp_path)
    with ledger, registry:
        first = write_observed_binding_rows([observation], ledger, registry)
        predecessor = ledger.query({"id": first.written_ids[0]})[0]
        successor_id = ledger.supersede(
            predecessor["id"],
            _observed_correction(
                predecessor, "observation-key-correction", provenance_ref=new_ref
            ),
            # This creates legacy key-correction history for reconciliation;
            # orchestration itself never permits cross-key arbitration.
            allow_key_change=True,
        )
        for _ in range(2):
            replay = write_observed_binding_rows([observation], ledger, registry)
            assert replay.written_ids == []
            assert replay.skipped[0]["reason"] == "superseded"
        assert ledger.query({"provenance_ref": old_ref}) == []
        assert [row["id"] for row in ledger.query({"provenance_ref": new_ref})] == [
            successor_id
        ]
        assert len(ledger.query(include_superseded=True)) == 2


def test_observed_replay_rejects_contradictory_existing_content(observations, tmp_path):
    original = observations[0]
    changed = deepcopy(original)
    class_id = next(key for key in TARGET_CLASSES if key != original["target_class_id"])
    taxonomy = TARGET_CLASSES[class_id]
    changed.update(
        target_class_id=class_id,
        target_class_name=taxonomy["name"],
        unrelated_group_id=taxonomy["group_id"],
        unrelated_group_name=taxonomy["group_name"],
    )
    contradictory = finalise_observation(changed)
    ledger, registry = _observed_stores(tmp_path)
    with ledger, registry:
        assert len(write_observed_binding_rows([contradictory], ledger, registry).written_ids) == 1
        before = ledger.query(include_superseded=True)
        with pytest.raises(PromiscuityValidationError, match="contradicts observation"):
            write_observed_binding_rows([original], ledger, registry)
        assert ledger.query(include_superseded=True) == before


def test_replay_rejects_bad_batch_before_ledger_append(observations, tmp_path):
    init_ledger(tmp_path / "ledger.sqlite")
    init_registry(tmp_path / "compounds.sqlite")
    bad = deepcopy(observations)
    bad[-1]["target_sequence"] = "A" * bad[-1]["alignment_length"]
    with Ledger(tmp_path / "ledger.sqlite") as ledger, CompoundRegistry(tmp_path / "compounds.sqlite") as registry:
        with pytest.raises(PromiscuityValidationError):
            write_observed_binding_rows(bad, ledger, registry)
        assert not ledger.query({"evidence_type": "structural_pose"})
