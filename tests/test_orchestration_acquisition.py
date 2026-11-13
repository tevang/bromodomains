"""Candidate-only acquisition, legacy equivalence and curation boundaries."""
from __future__ import annotations

import dataclasses
import json
from contextlib import contextmanager

import pytest

from bromodomain_triage.bioactivity.miner import _Query, _mine_target
from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.ingest import (
    ScreenBatch,
    ScreenObservation,
    ScreenValidationError,
    ingest_screen,
    prepare_screen_batch,
    publish_screen_batch,
)
from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.orchestration.acquisition import (
    bioactivity_target_candidates,
    cached_auxiliary_candidates,
    cached_bioactivity_candidates,
    cached_structure_candidates,
    publish_bioactivity_candidates,
    publish_structure_candidates,
    structure_entry_candidates,
    target_scope_from_seed,
)
from bromodomain_triage.orchestration.models import CandidateBatch
from bromodomain_triage.structures.errors import RcsbError
from tests.bioactivity_helpers import fake_request
from tests.bioactivity_helpers import make_seed as make_bioactivity_seed
from tests.structures_helpers import make_seed as make_structure_seed
from tests.structures_helpers import read_fixture
from tests.test_ingest_screen import FRAGMENTS, _batch, _observation
from tests.test_chemotypes_matches import _write_fixture_chembl, _write_fixture_structures


@contextmanager
def _stores(path):
    path.mkdir(parents=True, exist_ok=True)
    ledger_path = path / "ledger.sqlite"
    registry_path = path / "compounds.sqlite"
    init_db(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        yield ledger, registry


def _public_dicts(rows):
    ignored = {"id", "created_at"}
    return [{key: value for key, value in row.items() if key not in ignored} for row in rows]


def test_inhouse_candidate_preparation_is_pure_and_legacy_equivalent(tmp_path):
    # Use the full curated target seed expected by ingest, then compare the
    # extracted preparation+publication path with the unchanged public wrapper.
    from bromodomain_triage.targets import load_seed
    seed = load_seed()
    batch = _batch([
        _observation("Plate 1 A1", FRAGMENTS[0], csp_ppm=0.15),
        _observation("Plate 1 A2", FRAGMENTS[1], csp_ppm=0.01),
    ], batch_id="candidate-equivalence")

    with _stores(tmp_path / "prepared") as (ledger, registry):
        prepared = prepare_screen_batch(batch, seed)
        assert prepared.run_id == "inhouse-screen-ingest:candidate-equivalence"
        assert ledger.query(include_superseded=True) == []
        assert registry.count_compounds() == 0
        report = publish_screen_batch(prepared, ledger, registry)
        extracted = _public_dicts(ledger.query(include_superseded=True))
        extracted_report = (report.run_id, report.row_ids, report.n_compounds)

    with _stores(tmp_path / "legacy") as (ledger, registry):
        report = ingest_screen(batch, ledger, registry, seed)
        legacy = _public_dicts(ledger.query(include_superseded=True))
        assert (report.run_id, report.n_compounds) == extracted_report[:3:2]
    assert extracted == legacy


def test_invalid_candidate_batch_has_no_registry_or_ledger_mutation(tmp_path):
    from bromodomain_triage.targets import load_seed
    good = _observation("Plate 1 A1", FRAGMENTS[0])
    bad = dataclasses.replace(_observation("Plate 1 A2", FRAGMENTS[1]), csp_ppm=None)
    with _stores(tmp_path) as (ledger, registry):
        with pytest.raises(ScreenValidationError):
            prepare_screen_batch(_batch([good, bad], batch_id="invalid-candidates"), load_seed())
        assert ledger.query(include_superseded=True) == []
        assert registry.count_compounds() == 0


def test_structure_candidate_resume_failure_and_coordinator_publication(tmp_path):
    seed = make_structure_seed()
    scope = target_scope_from_seed(seed)
    calls = {"mmcif": 0}

    def mmcif(_pdb_id):
        calls["mmcif"] += 1
        return read_fixture("mini_9ZZZ.cif")

    kwargs = dict(
        seed=seed, target_scope=scope, staging_dir=tmp_path / "worker-a",
        fetch_mmcif=mmcif, fetch_ccd_smiles=lambda _ccd: "CCO",
        retrieval_date="2026-10-31", retrieved_at="2026-10-31T00:00:00+00:00",
    )
    first = structure_entry_candidates("9ZZZ", **kwargs)
    second = structure_entry_candidates("9ZZZ", **kwargs)
    assert len(first.candidates) == len(second.candidates)
    assert calls["mmcif"] == 1
    assert second.retrieval_provenance["resumed"] is True
    assert first.candidates == second.candidates
    assert first.retrieval_provenance["miner_fingerprint"] == second.retrieval_provenance["miner_fingerprint"]

    with _stores(tmp_path / "publish") as (ledger, registry):
        assert ledger.query() == []
        report = publish_structure_candidates(first, ledger, registry, seed=seed, run_id="child-structure")
        assert len(report.written_ids) == 2
        assert registry.count_compounds() > 0
        assert all(row["run_id"] == "child-structure" for row in ledger.query())
        assert any(item["reason"].startswith("not_ledgerable") for item in report.skipped)

    failed = structure_entry_candidates(
        "8BAD", seed=seed, target_scope=scope, staging_dir=tmp_path / "worker-b",
        fetch_mmcif=lambda _pdb_id: (_ for _ in ()).throw(RcsbError("offline failure")),
        fetch_ccd_smiles=lambda _ccd: "CCO",
    )
    assert failed.status == "failed"
    assert failed.coverage[0].status == "failed"
    assert failed.candidates == ()


@pytest.mark.parametrize("source", ["chembl", "pubchem", "bindingdb"])
def test_bioactivity_candidate_equivalence_and_coordinator_only_write(source, tmp_path):
    seed = make_bioactivity_seed()
    scope = target_scope_from_seed(seed, accessions={"O60885"})
    domains = [record for record in seed.records if record.accession == "O60885"]
    query = _Query("2026-10-31", "2026-10-31T00:00:00+00:00")
    expected_records, expected_meta = _mine_target(
        source, "O60885", domains, query, seed, tmp_path / "expected",
        sleep=lambda: None, request=fake_request,
    )
    acquired = bioactivity_target_candidates(
        source, "O60885", seed=seed, target_scope=scope,
        staging_dir=tmp_path / "candidate", sleep=lambda: None, request=fake_request,
        retrieval_date=query.retrieval_date, retrieved_at=query.retrieved_at,
    )
    assert list(acquired.candidates) == expected_records
    assert acquired.retrieval_provenance == expected_meta
    assert all(record["miner"] for record in acquired.candidates)

    with _stores(tmp_path) as (ledger, registry):
        before = ledger.query(include_superseded=True)
        assert before == []
        report = publish_bioactivity_candidates(
            acquired, ledger, registry, seed=seed, run_id=f"child-{source}"
        )
        assert report.written_ids
        assert all(row["run_id"] == f"child-{source}" for row in ledger.query())


def test_bioactivity_source_validation_precedes_transport(tmp_path):
    seed = make_bioactivity_seed()
    called = False
    def request(_url):
        nonlocal called
        called = True
        return b""
    with pytest.raises(ValueError, match="unknown source"):
        bioactivity_target_candidates(
            "made-up", "O60885", seed=seed,
            target_scope=target_scope_from_seed(seed, accessions={"O60885"}),
            staging_dir=tmp_path, sleep=lambda: None, request=request,
        )
    assert called is False


def test_cached_structure_deduplicates_only_after_successful_curation(tmp_path):
    from bromodomain_triage.structures.store import DEFAULT_STORE_PATH, read_records
    from bromodomain_triage.targets import load_seed

    records = [
        record for record in read_records(DEFAULT_STORE_PATH)
        if record["pdb_id"] == "22HA" and record["ccd"] == "A1FFR"
        and record["domain_chain"] == "A"
    ]
    assert [record["ligand_instance"] for record in records] == ["B/A1FFR", "C/A1FFR"]
    path = tmp_path / "structure_evidence.jsonl"
    path.write_text("".join(json.dumps(record, sort_keys=True) + "\n" for record in records))

    batch = cached_structure_candidates(
        path, target_scope=target_scope_from_seed(load_seed()), ledgered_only=True
    )
    assert len(batch.candidates) == 1
    assert batch.candidates[0]["ligand_instance"] == "B/A1FFR"
    assert batch.retrieval_provenance["skipped_duplicate_citations"] == 1
    assert batch.retrieval_provenance["skipped_uncuratable"] == 0

    with _stores(tmp_path / "publish") as (ledger, registry):
        report = publish_structure_candidates(
            batch, ledger, registry, seed=load_seed(), run_id="cached-22ha"
        )
        assert len(report.written_ids) == 1
        assert len(ledger.query(include_superseded=True)) == 1


def test_cached_absence_is_not_empty_coverage_and_zinc_semantics_survive(tmp_path):
    seed = make_bioactivity_seed()
    scope = target_scope_from_seed(seed, accessions={"O60885"})
    missing = cached_bioactivity_candidates("chembl", tmp_path / "absent", target_scope=scope)
    assert missing.candidates == ()
    assert missing.coverage[0].status == "cached_without_coverage_proof"
    assert missing.coverage[0].coverage_proof is None

    availability = cached_auxiliary_candidates(
        "data/promiscuity/zinc_availability.json", target_scope=scope
    )
    assert len(availability.candidates) == 3
    assert {record["state"] for record in availability.candidates} == {"not_configured"}
    assert all(record["counts"] is None for record in availability.candidates)
    assert all(record["response"] is None for record in availability.candidates)
    assert availability.retrieval_provenance["transport"] == "none"


def test_candidate_round_trip_is_versioned(acquired=None):
    # CandidateBatch's own strict conversion is covered by the contract suite;
    # this also protects the adapter's envelope against accidental SDK objects.
    seed = make_bioactivity_seed()
    scope = target_scope_from_seed(seed, accessions={"O60885"})
    batch = cached_bioactivity_candidates("chembl", "/definitely/not/present", target_scope=scope)
    assert CandidateBatch.from_dict(json.loads(json.dumps(batch.to_dict()))).fingerprint == batch.fingerprint


def _curated_accession_scope(accession: str):
    from bromodomain_triage.targets import load_seed

    scope = target_scope_from_seed(load_seed(), accessions={accession})
    return dataclasses.replace(scope, scope_id=f"curated-group:proof-v1:group-A:{accession}")


def test_real_structure_store_empty_proof_requires_scoped_source_rows(tmp_path):
    from bromodomain_triage.structures.store import (
        compile_store, read_records,
    )

    fixture_root = tmp_path / "fixture"
    fixture_root.mkdir()
    fixture = _write_fixture_structures(fixture_root)
    (record,) = read_records(fixture)
    # A real retained source record with no pocket contacts is in scope but is
    # not ledger-eligible.  Compile and read the proof input through production.
    record.update({
        "contact_residues": [], "contact_count": 0,
        "contacts_kac_asn": False, "kac_asn_position": None,
        "kac_asn_basis": None,
    })
    store = tmp_path / "compiled-structure.jsonl"
    assert compile_store([record], store) == 1

    batch = cached_structure_candidates(
        store, target_scope=_curated_accession_scope("O15164"),
        coverage_proof=True, ledgered_only=True, domain_group="group-A",
    )
    assert batch.candidates == ()
    assert batch.retrieval_provenance["scoped_source_record_count"] == 1
    assert batch.coverage[0].status == "completed_empty"
    assert batch.coverage[0].coverage_proof is not None

    unproven = cached_structure_candidates(
        store, target_scope=_curated_accession_scope("O15164"),
        coverage_proof=False, ledgered_only=True, domain_group="group-A",
    )
    assert unproven.coverage[0].status == "cached_without_coverage_proof"
    assert unproven.coverage[0].coverage_proof is None

    other = dict(record)
    other.update({
        "uniprot_accession": "O60885", "target_domain_id": "O60885:281-392",
    })
    other_store = tmp_path / "other-target-structure.jsonl"
    compile_store([other], other_store)
    missing_scope = cached_structure_candidates(
        other_store, target_scope=_curated_accession_scope("O15164"),
        coverage_proof=True, ledgered_only=True, domain_group="group-A",
    )
    assert missing_scope.retrieval_provenance["scoped_source_record_count"] == 0
    assert missing_scope.coverage[0].status == "cached_without_coverage_proof"
    assert missing_scope.coverage[0].coverage_proof is None


def _compiled_inactive_chembl(path, **manifest_kwargs):
    from bromodomain_triage.bioactivity.store import compile_store, read_records

    fixture_root = path / "fixture"
    fixture_root.mkdir()
    (record,) = read_records(_write_fixture_chembl(fixture_root))
    record.update({
        "classification": "inactive", "normalised_pactivity": 4.0,
        "ledger_status": "skipped:already_ledgered",
    })
    store = path / "compiled-chembl"
    compile_store([record], store, **manifest_kwargs)
    return store


def test_real_bioactivity_store_empty_proof_requires_complete_curated_manifest(tmp_path):
    store = _compiled_inactive_chembl(tmp_path)
    batch = cached_bioactivity_candidates(
        "chembl", store, target_scope=_curated_accession_scope("O15164"),
        coverage_proof=True, ledgered_active_only=True, domain_group="group-A",
    )
    assert batch.candidates == ()
    assert batch.retrieval_provenance["scoped_source_record_count"] == 1
    assert batch.coverage[0].status == "completed_empty"
    assert batch.coverage[0].coverage_proof is not None

    unproven = cached_bioactivity_candidates(
        "chembl", store, target_scope=_curated_accession_scope("O15164"),
        coverage_proof=False, ledgered_active_only=True, domain_group="group-A",
    )
    assert unproven.coverage[0].status == "cached_without_coverage_proof"
    assert unproven.coverage[0].coverage_proof is None


@pytest.mark.parametrize("census_key", ["truncated_aids", "failed_aids"])
def test_real_bioactivity_store_incomplete_assay_census_blocks_empty_proof(
    tmp_path, census_key,
):
    store = _compiled_inactive_chembl(
        tmp_path, **{census_key: [{"aid": 321, "accession": "O15164"}]},
    )
    batch = cached_bioactivity_candidates(
        "chembl", store, target_scope=_curated_accession_scope("O15164"),
        coverage_proof=True, ledgered_active_only=True, domain_group="group-A",
    )
    assert batch.candidates == ()
    assert batch.coverage[0].status == "cached_without_coverage_proof"
    assert batch.coverage[0].coverage_proof is None


def test_real_bioactivity_store_manifest_omission_blocks_empty_proof(tmp_path):
    from bromodomain_triage.bioactivity.store import compile_store, read_records

    fixture_root = tmp_path / "fixture"
    fixture_root.mkdir()
    (record,) = read_records(_write_fixture_chembl(fixture_root))
    record.update({
        "target_accession": "O60885", "classification": "inactive",
        "normalised_pactivity": 4.0, "ledger_status": "skipped:already_ledgered",
    })
    store = tmp_path / "other-target-chembl"
    compile_store([record], store)
    batch = cached_bioactivity_candidates(
        "chembl", store, target_scope=_curated_accession_scope("O15164"),
        coverage_proof=True, ledgered_active_only=True, domain_group="group-A",
    )
    assert batch.candidates == ()
    assert batch.coverage[0].status == "cached_without_coverage_proof"
    assert batch.coverage[0].coverage_proof is None
