"""Ledger-writer tests (tasks 4.1–4.3): every row class — active,
explicit + below-threshold inactive, store-retained skips — validates
against the MIGRATED ledger validation (provenance kinds
``pubchem_aid``/``bindingdb_id``), with organism recorded on human AND
non-human rows and the domain-attribution carriers intact."""

from __future__ import annotations

import json

import pytest

from bromodomain_triage.bioactivity import miner
from bromodomain_triage.bioactivity.ledger_writer import LedgerSession
from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.ledger.schema import SCHEMA_VERSION
from bromodomain_triage.targets.flags import FLAG_CONFIDENCE_CAP

from tests.bioactivity_helpers import (
    BRD4_BD2,
    CABDF1_BD1,
    fake_request,
    make_seed,
    read_fixture,
)


@pytest.fixture
def session(tmp_path):
    seed = make_seed()
    with LedgerSession(
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        seed=seed,
        run_id="bioactivity-test-run",
    ) as session:
        yield session, tmp_path


def _chembl_records():
    rows = read_fixture("chembl_activities_page.json")["activities"]
    query = miner._Query(retrieval_date="2026-10-31", retrieved_at="2026-10-31T00:00:00+00:00")
    records, _ = miner.build_chembl_records(rows, "O60885", query)
    return records


def _pubchem_records():
    rows = read_fixture("pubchem_concise.json")["Table"]["Row"]
    keyed = [
        {name: value for name, value in zip(read_fixture("pubchem_concise.json")["Table"]["Columns"]["Column"], row["Cell"])}
        for row in rows
    ]
    props = read_fixture("pubchem_cidprops.json")["PropertyTable"]["Properties"]
    cid_smiles = {int(p["CID"]): str(p.get("ConnectivitySMILES", "")) for p in props}
    scoped = [r for r in keyed if (r.get("Target Accession") or "O60885") == "O60885"]
    query = miner._Query(retrieval_date="2026-10-31", retrieved_at="2026-10-31T00:00:00+00:00")
    return miner.build_pubchem_records(scoped, "O60885", query, cid_smiles)


def _bindingdb_records(accession="O60885"):
    rows = read_fixture("bindingdb_affinities.json")["getLindsByUniprotsResponse"]["affinities"]
    query = miner._Query(retrieval_date="2026-10-31", retrieved_at="2026-10-31T00:00:00+00:00")
    return miner.build_bindingdb_records(rows, accession, query)[0]


def test_record_builders_produce_valid_store_schema():
    from bromodomain_triage.bioactivity.store import validate_records

    records = _chembl_records()
    for record in records:
        record["ledger_status"] = "written" if record["classification"] in (
            "active",
            "inactive",
        ) and record["normalised_pactivity"] is not None else (
            f"rejected:{record['rejection_reason']}"
        )
    violations = validate_records(records)
    assert violations == []


def test_active_rows_are_written_with_call_rule_threshold(session):
    session_obj, tmp_path = session
    records = _chembl_records()
    report = session_obj.write_bioactivity_rows(records)
    statuses = {r["source_record_id"]: r["ledger_status"] for r in records}
    assert statuses["8046397"] == "written"  # IC50 15.5 nM -> pActivity ~7.81
    assert statuses["5789437"] == "written"  # below-threshold -> inactive
    assert statuses["12072796"] == "rejected:missing_unit"  # Ratio 100, no unit
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "chembl_activity_id"})
    by_ref = {r["provenance_ref"]: r for r in rows}
    active = by_ref["8046397"]
    assert active["outcome"] == "active"
    assert active["value"] == pytest.approx(7.81, abs=0.01)
    assert active["units"] == "pActivity"
    assert active["threshold_value"] == 6.0
    assert active["threshold_comparator"] == ">="
    assert "reported_type=IC50" in active["infra_note"]
    assert "reported_value=15.5" in active["infra_note"]
    assert "reported_units=nM" in active["infra_note"]
    assert "source_db=chembl" in active["infra_note"]
    assert "organism=Homo sapiens" in active["infra_note"]
    assert "domain_attribution=" in active["infra_note"]
    assert "assay=" in active["infra_note"]
    assert by_ref["5789437"]["outcome"] == "inactive"


def test_explicitly_inactive_classification_only_is_store_retained(session):
    session_obj, tmp_path = session
    records = _pubchem_records()
    report = session_obj.write_bioactivity_rows(records)
    empty_value = next(r for r in records if r["reported_value"] is None)
    assert empty_value["classification"] == "inactive"
    assert empty_value["ledger_status"] == "skipped:classification_no_threshold"
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "pubchem_aid"})
    written = [r for r in records if r["ledger_status"] == "written"]
    skipped = [r for r in records if r["ledger_status"].startswith("skipped:")]
    assert len(written) == 2 and len(skipped) == 1
    assert len(rows) == len(written) * 2  # one row per seeded BRD4 domain
    assert all("reported_value=none" not in row["infra_note"] for row in rows)


def test_below_threshold_and_upper_bound_rows_written_inactive(session):
    session_obj, tmp_path = session
    records = _bindingdb_records()
    session_obj.write_bioactivity_rows(records)
    statuses = {r["source_record_id"]: r["ledger_status"] for r in records}
    assert statuses == {
        "BDBM50092318#ki#doi:10.7270/q2cc0xv6": "written",
        "BDBM50092327#ki#doi:10.7270/q2cc0xv6": "written",
        "BDBM50092339#ki#pmid:37720785": "written",
    }
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "bindingdb_id"})
    by_ref = {r["provenance_ref"]: r for r in rows}
    upper = by_ref["BDBM50092327#ki#doi:10.7270/q2cc0xv6"]
    assert upper["outcome"] == "inactive"  # >10000 nM certifies inactive, never active
    assert upper["value"] == 5.0
    normal = by_ref["BDBM50092339#ki#pmid:37720785"]
    assert normal["outcome"] == "active"  # 850 nM -> pActivity ~6.07 (above the call rule)
    assert normal["value"] == pytest.approx(6.07, abs=0.01)


def test_no_smiles_and_uncuratable_smiles_skips(session):
    session_obj, tmp_path = session
    records = _chembl_records()
    records[0]["smiles"] = None
    records[1]["smiles"] = "definitely-not-a-smiles!!!"
    session_obj.write_bioactivity_rows(records)
    statuses = {r["source_record_id"]: r["ledger_status"] for r in records}
    assert statuses["8046397"] == "skipped:no_smiles"
    assert statuses["5789437"] == "skipped:uncuratable_smiles"
    assert statuses["12072796"] == "rejected:missing_unit"


def test_rerun_is_idempotent_by_provenance(session):
    session_obj, tmp_path = session
    records = _chembl_records()
    session_obj.write_bioactivity_rows(records)
    again = _chembl_records()
    report = session_obj.write_bioactivity_rows(again)
    ledgerable = [r for r in again if r["normalised_pactivity"] is not None]
    assert all(r["ledger_status"] == "skipped:already_ledgered" for r in ledgerable)
    assert report.written_ids == []
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "chembl_activity_id"})
    # 3 rows: the BRD4-BD1-named active assay (1 domain) + the unnamed
    # inactive assay (both seeded domains); unchanged on rerun.
    assert len(rows) == 3


def test_organism_recorded_on_human_and_non_human_rows(session):
    session_obj, tmp_path = session
    human_records = _bindingdb_records("O60885")
    candida_records = _bindingdb_records("Q5A4W8")
    session_obj.write_bioactivity_rows(human_records)
    session_obj.write_bioactivity_rows(candida_records)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "bindingdb_id"})
    organisms = {row["infra_note"].split("organism=")[1].split(" ")[0] for row in rows}
    assert "Homo" in organisms and "Candida" in organisms
    candida_rows = [
        r for r in candida_records if r["ledger_status"] == "written"
    ]
    assert candida_rows and all(
        r["organism"] == "Candida albicans (strain SC5314 / ATCC MYA-2876)"
        for r in candida_records
    )


def test_domain_attribution_protein_level_vs_named_domain(session):
    session_obj, tmp_path = session
    records = _chembl_records()
    for record in records:
        record["assay_description"] = None  # names no measured domain
    session_obj.write_bioactivity_rows(records)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_ref": "8046397", "provenance_kind": "chembl_activity_id"})
    # BRD4 has two seeded domains and the fixture assay names no domain:
    # one row per domain, flagged, confidence capped.
    assert len(rows) == 2
    assert {r["target_domain_id"] for r in rows} == {
        "O60885:58-169",
        "O60885:349-460",
    }
    for row in rows:
        assert "domain_attribution=protein_level" in row["infra_note"]
        assert "domain_attribution_unverified" in row["infra_note"]
        assert row["confidence_value"] == FLAG_CONFIDENCE_CAP
        assert "unverified" in row["confidence_reason"]
    # A named-domain assay attributes to that construct only.
    named = _chembl_records()
    for r in named:
        r["assay_description"] = (
            "Inhibition of BRD4 second bromodomain (BD2) by TR-FRET"
        )
    named = [r for r in named if r["source_record_id"] == "8046397"]
    session_obj.write_bioactivity_rows(
        # fresh provenance to avoid the idempotency skip of THIS session
        [dict(r, source_record_id="99999999", assay_id="CHEMBL9999999") for r in named]
    )
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows2 = ledger.query({"provenance_ref": "99999999"})
    assert len(rows2) == 1
    assert rows2[0]["target_domain_id"] == "O60885:349-460"
    assert rows2[0]["measured_on"] == "O60885:349-460"
    assert "domain_attribution=domain_construct" in rows2[0]["infra_note"]
    assert "domain_attribution_unverified" not in rows2[0]["infra_note"]


def test_migrated_ledger_validation_accepts_new_provenance_kinds(tmp_path):
    from tests.conftest import _make_row

    db_path = tmp_path / "ledger.sqlite"
    init_db(db_path)
    from bromodomain_triage.ledger.schema import SCHEMA_VERSION as SV

    assert SV == 2
    with Ledger(db_path) as ledger:
        for kind, ref in (
            ("pubchem_aid", "1806433"),
            ("bindingdb_id", "BDBM50092318#ki#doi:10.7270/q2cc0xv6"),
        ):
            row = _make_row(provenance_kind=kind, provenance_ref=ref)
            assert ledger.append(row)
            bad = _make_row(
                provenance_kind=kind,
                provenance_ref="not-a-valid-ref!!",
            )
            from bromodomain_triage.ledger.errors import LedgerValidationError

            with pytest.raises(LedgerValidationError, match="provenance_ref"):
                ledger.append(bad)


def test_legacy_v1_ledger_migrates_preserving_rows(tmp_path):
    import sqlite3

    from bromodomain_triage.ledger.schema import _MIGRATION_0001, init_db
    from bromodomain_triage.ledger.store import Ledger
    from bromodomain_triage.ledger.errors import LedgerValidationError
    from tests.conftest import ASPIRIN_INCHIKEY, ATAD2_BD, ATAD2_BD_SEQ, _make_row

    db_path = tmp_path / "ledger.sqlite"
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(db_path))
    conn.execute(
        "CREATE TABLE schema_migrations (version INTEGER PRIMARY KEY, applied_at TEXT NOT NULL)"
    )
    conn.execute("INSERT INTO schema_migrations VALUES (1, '2026-10-31T00:00:00+00:00')")
    for stmt in _MIGRATION_0001.split(";"):
        statement = stmt.strip()
        if statement:
            conn.execute(statement)
    # a legacy v1 row that must survive the rebuild verbatim
    conn.execute(
        "INSERT INTO run (id, agent, started_at) VALUES ('run-legacy', 'ingest', '2026-10-31T00:00:00+00:00')"
    )
    conn.execute(
        "INSERT INTO evidence_row (id, run_id, compound_id, target_domain_id,"
        " target_sequence, assay_method, assay_observable, outcome, value, units,"
        " threshold_value, threshold_comparator, measured_on, transfer_distance,"
        " evidence_type, confidence_reason, confidence_value, provenance_kind,"
        " provenance_ref, infra_note, superseded_by, created_at) VALUES"
        " ('legacy-row', 'run-legacy', ?, ?, ?, '15N-HSQC NMR', 'CSP', 'active',"
        " 0.05, 'ppm', 0.04, '>=', ?, NULL, 'direct_measurement', 'v1 row', NULL,"
        " 'internal_plate_well', 'plate7:F11', NULL, NULL, '2026-10-31T00:00:00+00:00')",
        (ASPIRIN_INCHIKEY, ATAD2_BD, ATAD2_BD_SEQ, ATAD2_BD),
    )
    conn.commit()
    conn.close()
    init_db(db_path)
    with Ledger(db_path) as ledger:
        versions = [
            row[0]
            for row in ledger._conn.execute("SELECT version FROM schema_migrations")
        ]
        assert sorted(versions) == [1, 2]
        legacy = ledger.query({"id": "legacy-row"})
        assert len(legacy) == 1
        assert legacy[0]["provenance_kind"] == "internal_plate_well"
        assert legacy[0]["compound_id"] == ASPIRIN_INCHIKEY
        # new kinds write; malformed refs for the new kinds are rejected
        row = _make_row(provenance_kind="pubchem_aid", provenance_ref="1806433")
        assert ledger.append(row)
        with pytest.raises(LedgerValidationError, match="unknown field"):
            ledger.append(dict(_make_row(), **{"invalid-field": "x"}))
