"""Offline orchestration tests (task 3.2): the full mining pipeline
over fixtures — every store record field present, mapping status
recorded for unmapped targets, skip/reject censuses, ledger statuses
factual, truncation census, anchors audited. No network: the transport
seam serves committed fixtures."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from bromodomain_triage.bioactivity.miner import (
    MINER_RULE_FINGERPRINT,
    mine_bioactivity_dbs,
)
from bromodomain_triage.bioactivity.store import LICENCES, read_records
from bromodomain_triage.ledger import Ledger, init_db

from tests.bioactivity_helpers import fake_request, make_seed, read_fixture


def test_uniquify_never_collides_with_literal_suffixed_ids():
    """Regression (live 2026-11-01): a within-target within-AID duplicate
    already carries a literal '#2' suffix; a cross-shard duplicate of the
    bare id must skip over it, not collide."""
    from bromodomain_triage.bioactivity.miner import _uniquify

    assert _uniquify(["a/1", "a/1#2", "a/1"]) == ["a/1", "a/1#2", "a/1#3"]
    assert _uniquify(["a/1", "a/1", "a/1"]) == ["a/1", "a/1#2", "a/1#3"]
    assert _uniquify(["a/1", "a/2"]) == ["a/1", "a/2"]


def test_chembl_contentless_rows_are_dropped_with_census():
    """Regression (live 2026-10-31): ChEMBL serves activity rows with no
    value, no comment and no pChEMBL — not data (store contract), so the
    builder drops them and counts the drop for the shard meta."""
    from bromodomain_triage.bioactivity import miner

    rows = read_fixture("chembl_activities_page.json")["activities"]
    contentless = {
        key: None
        for key in (
            "standard_value", "value", "standard_units", "units",
            "standard_relation", "relation", "pchembl_value",
            "activity_comment", "data_validity_comment", "standard_type",
            "document_journal", "document_year",
        )
    }
    contentless.update(
        {
            "activity_id": 99999999,
            "assay_chembl_id": "CHEMBL9999999",
            "assay_description": "empty row",
            "assay_type": "B",
            "canonical_smiles": "CCO",
            "molecule_chembl_id": "CHEMBL9999999",
            "document_chembl_id": "CHEMBL9999999",
            "target_chembl_id": "CHEMBL612545",
            "target_organism": "Homo sapiens",
            "target_pref_name": "BRD4",
        }
    )
    query = miner._Query(
        retrieval_date="2026-10-31", retrieved_at="2026-10-31T00:00:00+00:00"
    )
    records, dropped = miner.build_chembl_records(
        [*rows, contentless], "O60885", query
    )
    assert dropped == 1
    assert len(records) == len(rows)


def test_pipeline_dedups_panel_sid_across_target_shards(tmp_path):
    """Regression (live 2026-11-01, PubChem AID 1794866): a panel assay
    serves the SAME SID against several curated accessions — aid/sid is
    unique per (source, target) shard but not per store, so the compile
    disambiguates deterministically instead of failing validation."""
    import re as _re

    from tests.bioactivity_helpers import read_fixture

    aids_body = json.dumps({"IdentifierList": {"AID": [1806433]}}).encode()
    summary_body = json.dumps(read_fixture("pubchem_summary_small.json")).encode()
    cid_body = json.dumps(read_fixture("pubchem_cidprops.json")).encode()
    columns = read_fixture("pubchem_concise.json")["Table"]["Columns"]["Column"]
    base_row = read_fixture("pubchem_concise.json")["Table"]["Row"][1]["Cell"]

    def concise_for(accessions: list[str]) -> bytes:
        rows = []
        for accession in accessions:
            row = list(base_row)
            row[columns.index("Target Accession")] = accession
            rows.append({"Cell": row})
        # An inactive row for O60885 keeps the normative inactive-
        # retention anchor satisfied in this scoped run.
        inactive_row = list(read_fixture("pubchem_concise.json")["Table"]["Row"][0]["Cell"])
        rows.append({"Cell": inactive_row})
        return json.dumps(
            {"Table": {"Columns": {"Column": columns}, "Row": rows}}
        ).encode()

    def request(url: str) -> bytes:
        from bromodomain_triage.bioactivity.errors import SourceNotFoundError

        if "/assay/target/accession/" in url:
            accession = _re.search(r"/accession/([^/]+)/", url).group(1)
            if accession in ("O60885", "Q5A4W8"):
                return aids_body
            raise SourceNotFoundError(f"no match at {url} (HTTP 404)")
        if "/summary/JSON" in url:
            return summary_body
        if "/concise/JSON" in url:
            return concise_body
        return cid_body
    concise_body = concise_for(["O60885", "Q5A4W8"])

    report = mine_bioactivity_dbs(
        seed=make_seed(),
        out_root=tmp_path / "bioactivity",
        work_dir=tmp_path / "work",
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sources=("pubchem",),
        sleep_seconds=0.0,
        request=request,
    )
    records = read_records(tmp_path / "bioactivity" / "pubchem")
    ids = [r["source_record_id"] for r in records]
    assert len(ids) == len(set(ids)), "store ids must be unique"
    # The shared panel SID appears under both curated accessions…
    shared = [
        r
        for r in records
        if r["source_record_id"].startswith("1806433/469681419")
    ]
    assert {r["target_accession"] for r in shared} == {"O60885", "Q5A4W8"}
    # …and the deterministically-ordered compile (sorted accessions:
    # O60885 first) keeps the bare id on O60885 and suffixes Q5A4W8.
    assert {r["target_accession"]: r["source_record_id"] for r in shared} == {
        "O60885": "1806433/469681419",
        "Q5A4W8": "1806433/469681419#2",
    }
    assert report["sources"]["pubchem"]["store_rows"] == len(records)


@pytest.fixture
def pipeline(tmp_path):
    """One offline-mined pipeline run + its artefacts."""
    seed = make_seed()
    out_root = tmp_path / "bioactivity"
    work_dir = tmp_path / "work"
    seed_dir = tmp_path / "seed"
    seed_dir.mkdir()
    seed_path = seed_dir / "targets_seed.json"
    seed_path.write_text(
        json.dumps(
            {
                "schema_version": seed.schema_version,
                "built_at": seed.built_at,
                "retrieval_date": seed.retrieval_date,
                "records": [r.to_dict() for r in seed.records],
            }
        ),
        encoding="utf-8",
    )
    report = mine_bioactivity_dbs(
        seed_path=seed_path,
        out_root=out_root,
        work_dir=work_dir,
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sleep_seconds=0.0,
        request=fake_request,
    )
    return report, seed, out_root, work_dir, tmp_path


def test_pipeline_produces_all_three_stores_with_required_fields(pipeline):
    report, seed, out_root, _, _ = pipeline
    required = {
        "schema_version", "source", "source_record_id", "retrieval_date",
        "retrieved_at", "licence", "target_accession", "organism",
        "target_protein_name", "source_target_ref", "assay_id", "assay_type",
        "assay_description", "doc_ref", "compound_ref", "smiles",
        "reported_type", "reported_value", "reported_relation",
        "reported_units", "reported_pchembl", "reported_comment",
        "classification", "normalised_pactivity", "pactivity_basis",
        "rejection_reason", "ledger_status", "miner",
    }
    for source in ("chembl", "pubchem", "bindingdb"):
        records = read_records(out_root / source)
        assert records, f"{source} store has no records"
        for record in records:
            assert required <= set(record), f"{source} record missing fields"
            assert record["licence"] == LICENCES[source]
            assert MINER_RULE_FINGERPRINT in record["miner"]
            assert record["organism"]
            assert record["target_accession"] == "O60885"
            assert record["source"] == source
            # decision-4 triad: a store record always asserts something
            assert (
                record["reported_value"] is not None
                or record["reported_comment"] is not None
                or record["reported_pchembl"] is not None
            )


def test_pipeline_records_mapping_status_for_unmapped_targets(pipeline):
    report, *_ = pipeline
    status = report["mapping_status"]
    assert status["chembl"]["O60885"] == "mapped:CHEMBL1163125"
    assert status["chembl"]["Q5A4W8"] == "unmapped:no_single_protein_target"
    assert status["chembl"]["Q5HYC2"] == "unmapped:no_single_protein_target"
    assert status["pubchem"]["Q5A4W8"] == "unmapped:no_target_aids"
    assert status["bindingdb"]["Q5A4W8"] == "unmapped:no_ligand_data"
    assert status["pubchem"]["O60885"] == "mapped:2_aids"
    # the non-human target is queried and labelled in the organism census
    assert "Candida albicans (strain SC5314 / ATCC MYA-2876)" in (
        report["sources"]["chembl"]["organism_census"]
    )


def test_pipeline_records_the_truncation_census(pipeline):
    report, *_ = pipeline
    truncated = report["truncation_census"]
    assert len(truncated) == 1
    entry = truncated[0]
    assert entry["aid"] == 2662 and entry["accession"] == "O60885"
    assert entry["sid_count_all"] == 372245
    assert "50000" in entry["reason"]


def test_pipeline_manifest_records_truncated_aids(pipeline):
    """F13 (review round 1): the COMMITTED PubChem manifest carries the
    durable truncation census of scale-excluded assays — not only the
    gitignored mining report."""
    _, _, out_root, _, _ = pipeline
    manifest = json.loads(
        (out_root / "pubchem" / "manifest.json").read_text(encoding="utf-8")
    )
    truncated = manifest["truncated_aids"]
    assert len(truncated) == 1
    entry = truncated[0]
    assert entry["aid"] == 2662
    assert entry["accession"] == "O60885"
    assert entry["sid_count_all"] == 372245
    assert entry["name"] == (
        "qHTS assay for inhibitors of the bromodomain protein BRD4"
    )
    assert "PUBCHEM_MAX_ROWS_PER_AID=50000" in entry["reason"]
    # the other sources' manifests carry no truncation census
    for source in ("chembl", "bindingdb"):
        other = json.loads(
            (out_root / source / "manifest.json").read_text(encoding="utf-8")
        )
        assert "truncated_aids" not in other


def test_pipeline_ledger_statuses_are_factual(pipeline):
    report, seed, out_root, work_dir, tmp_path = pipeline
    chembl_records = read_records(out_root / "chembl")
    pubchem_records = read_records(out_root / "pubchem")
    bindingdb_records = read_records(out_root / "bindingdb")
    # ChEMBL: one active (pchembl 7.81), one explicit inactive
    # (comment "inactive", below-threshold value), one rejected
    # below-threshold... statuses:
    assert {r["ledger_status"] for r in chembl_records} == {
        "written",
        "rejected:missing_unit",
    }
    # PubChem: active rows written; the empty-value inactive row is a
    # classification-only skip; the other-target's row never reached us;
    # the duplicate SID (same compound + outcome, F8 review round 1) is
    # an audited in-batch skip while both records stay store-retained.
    assert {r["ledger_status"] for r in pubchem_records} == {
        "written",
        "skipped:classification_no_threshold",
        "skipped:already_ledgered",
    }
    assert len(pubchem_records) == 3  # 4 concise rows minus the Q92793-scoped one
    # BindingDB: the doi rows written; the pmid row written; "" pmid fine
    assert {r["ledger_status"] for r in bindingdb_records} == {"written"}
    # the ledger rows landed for the written records (all domain-attributed)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"evidence_type": "direct_measurement"})
    written = [r for r in chembl_records + pubchem_records + bindingdb_records
               if r["ledger_status"] == "written"]
    assert len(rows) > 0
    assert any(
        row["outcome"] == "inactive"
        for row in rows
    ), "explicit/below-threshold inactives must reach the ledger"
    assert report["sources"]["chembl"]["ledger"]["written"] >= 1
    ref_kinds = {row["provenance_kind"] for row in rows}
    assert ref_kinds == {"chembl_activity_id", "pubchem_aid", "bindingdb_id"}


def test_pipeline_anchors_audited(pipeline):
    report, *_ = pipeline
    anchors = report["anchors"]
    assert anchors["chembl_human_census"]["human_mapped"] == 1
    assert anchors["chembl_inactive_records"] == "verified"
    assert anchors["pubchem_inactive_records"] == "verified"
    assert anchors["bindingdb_inactive_records"] == "verified"
    assert anchors["brd4_pchembl_soft"] == {
        "target": "O60885",
        "records_with_pchembl": 1,
        "satisfied": True,
    }


def test_pipeline_per_aid_failure_is_audited_not_fatal(tmp_path):
    """Regression (live 2026-11-01): PubChem's target AID list retains
    withdrawn/superseded AIDs whose detail endpoints 404 — a single bad
    AID must land in the failed-aid census, not abort the target."""
    import re as _re

    from bromodomain_triage.bioactivity.errors import SourceNotFoundError
    from tests.bioactivity_helpers import read_fixture

    def request(url: str) -> bytes:
        if "/assay/target/accession/" in url:
            accession = _re.search(r"/accession/([^/]+)/", url).group(1)
            if accession == "O60885":
                return json.dumps({"IdentifierList": {"AID": [1806433, 2662]}}).encode()
            raise SourceNotFoundError(f"no match at {url} (HTTP 404)")
        if "/assay/aid/2662/" in url:
            raise SourceNotFoundError(f"no match at {url} (HTTP 404, retried 3x)")
        if "/summary/JSON" in url:
            return json.dumps(read_fixture("pubchem_summary_small.json")).encode()
        if "/concise/JSON" in url:
            return json.dumps(read_fixture("pubchem_concise.json")).encode()
        return json.dumps(read_fixture("pubchem_cidprops.json")).encode()

    report = mine_bioactivity_dbs(
        seed=make_seed(),
        out_root=tmp_path / "bioactivity",
        work_dir=tmp_path / "work",
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sources=("pubchem",),
        sleep_seconds=0.0,
        request=request,
    )
    assert report["sources"]["pubchem"]["failed_queries"] == {}
    failed = report["failed_aid_census"]
    assert [(f["accession"], f["aid"]) for f in failed] == [("O60885", 2662)]
    records = read_records(tmp_path / "bioactivity" / "pubchem")
    assert any(r["assay_id"] == "1806433" for r in records), (
        "the healthy AID still mined and compiled"
    )


def test_pipeline_per_aid_failure_lands_in_the_manifest(tmp_path):
    """G3 (review round 3): a per-AID PubChem failure is recorded
    DURABLY in the committed per-source manifest — AID + retrieval
    date + reason, parallel to the F13 ``truncated_aids`` pattern — so
    the failed AID's rows dropping out of the re-compiled durable store
    stays auditable from the committed artefacts, not only from the
    gitignored mining report."""
    import re as _re

    from bromodomain_triage.bioactivity.errors import SourceNotFoundError
    from tests.bioactivity_helpers import read_fixture

    def request(url: str) -> bytes:
        if "/assay/target/accession/" in url:
            accession = _re.search(r"/accession/([^/]+)/", url).group(1)
            if accession == "O60885":
                return json.dumps({"IdentifierList": {"AID": [1806433, 2662]}}).encode()
            raise SourceNotFoundError(f"no match at {url} (HTTP 404)")
        if "/assay/aid/2662/" in url:
            raise SourceNotFoundError(f"no match at {url} (HTTP 404, retried 3x)")
        if "/summary/JSON" in url:
            return json.dumps(read_fixture("pubchem_summary_small.json")).encode()
        if "/concise/JSON" in url:
            return json.dumps(read_fixture("pubchem_concise.json")).encode()
        return json.dumps(read_fixture("pubchem_cidprops.json")).encode()

    report = mine_bioactivity_dbs(
        seed=make_seed(),
        out_root=tmp_path / "bioactivity",
        work_dir=tmp_path / "work",
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sources=("pubchem",),
        sleep_seconds=0.0,
        request=request,
    )
    manifest = json.loads(
        (tmp_path / "bioactivity" / "pubchem" / "manifest.json").read_text(
            encoding="utf-8"
        )
    )
    failed = manifest["failed_aids"]
    assert [(f["accession"], f["aid"]) for f in failed] == [("O60885", 2662)]
    assert _re.match(
        r"^[0-9]{4}-[0-9]{2}-[0-9]{2}$", failed[0]["retrieval_date"]
    ), "the manifest entry carries the retrieval date of the failing run"
    assert "404" in failed[0]["reason"]
    # The gitignored-report census and the durable manifest census agree…
    assert [
        (f["accession"], f["aid"]) for f in report["failed_aid_census"]
    ] == [("O60885", 2662)]
    # …and the healthy AID still compiled (per-target tolerance preserved).
    records = read_records(tmp_path / "bioactivity" / "pubchem")
    assert any(r["assay_id"] == "1806433" for r in records)
    assert not any(r["assay_id"] == "2662" for r in records)


def test_panel_collision_ledger_tokens_match_committed_store_ids(tmp_path):
    """G5 (review round 3): the PubChem ``store_record_id`` ledger
    infra-note token mirrors the AUTHORITATIVE committed store id —
    disambiguation of cross-shard panel collisions runs BEFORE the
    ledger audit, so a record re-suffixed at compile time (…#2) has its
    ledger rows stamped with the final id and the store↔ledger exact
    join holds for exactly the records the token exists for."""
    import re as _re

    from tests.bioactivity_helpers import read_fixture

    aids_body = json.dumps({"IdentifierList": {"AID": [1806433]}}).encode()
    summary_body = json.dumps(read_fixture("pubchem_summary_small.json")).encode()
    cid_body = json.dumps(read_fixture("pubchem_cidprops.json")).encode()
    columns = read_fixture("pubchem_concise.json")["Table"]["Columns"]["Column"]
    base_row = read_fixture("pubchem_concise.json")["Table"]["Row"][1]["Cell"]

    rows = []
    for accession in ("O60885", "Q5A4W8"):
        row = list(base_row)
        row[columns.index("Target Accession")] = accession
        rows.append({"Cell": row})
    # An inactive row for O60885 keeps the normative inactive-retention
    # anchor satisfied in this scoped run.
    rows.append(
        {"Cell": list(read_fixture("pubchem_concise.json")["Table"]["Row"][0]["Cell"])}
    )
    concise_body = json.dumps(
        {"Table": {"Columns": {"Column": columns}, "Row": rows}}
    ).encode()

    def request(url: str) -> bytes:
        from bromodomain_triage.bioactivity.errors import SourceNotFoundError

        if "/assay/target/accession/" in url:
            accession = _re.search(r"/accession/([^/]+)/", url).group(1)
            if accession in ("O60885", "Q5A4W8"):
                return aids_body
            raise SourceNotFoundError(f"no match at {url} (HTTP 404)")
        if "/summary/JSON" in url:
            return summary_body
        if "/concise/JSON" in url:
            return concise_body
        return cid_body

    mine_bioactivity_dbs(
        seed=make_seed(),
        out_root=tmp_path / "bioactivity",
        work_dir=tmp_path / "work",
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sources=("pubchem",),
        sleep_seconds=0.0,
        request=request,
    )
    committed = read_records(tmp_path / "bioactivity" / "pubchem")
    committed_ids = {
        (r["target_accession"], r["source_record_id"]) for r in committed
    }
    # The panel-collision re-suffix is in effect (review regression).
    assert ("O60885", "1806433/469681419") in committed_ids
    assert ("Q5A4W8", "1806433/469681419#2") in committed_ids
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        ledger_rows = ledger.query({"provenance_kind": "pubchem_aid"})
    assert ledger_rows
    stamped: set[tuple[str, str]] = set()
    for row in ledger_rows:
        token = _re.search(
            r"(?:^|\s)store_record_id=(\S+)", str(row["infra_note"])
        ).group(1)
        accession = str(row["target_domain_id"]).split(":", 1)[0]
        stamped.add((accession, token))
        # Exact store↔ledger join: every stamped token names a COMMITTED
        # id of its target accession.
        assert (accession, token) in committed_ids, (accession, token)
    # The re-suffixed row's ledger token names the final committed id —
    # never the pre-disambiguation bare id.
    assert ("Q5A4W8", "1806433/469681419#2") in stamped
    assert ("Q5A4W8", "1806433/469681419") not in stamped
    assert ("O60885", "1806433/469681419") in stamped


def test_pipeline_second_run_resumes_shards_and_is_idempotent(pipeline, tmp_path):
    report, seed, out_root, work_dir, tmp_dir = pipeline
    del report
    seed_path = tmp_dir / "seed" / "targets_seed.json"

    def boom(url):
        raise AssertionError("network must not be touched on a resumed run")

    report2 = mine_bioactivity_dbs(
        seed_path=seed_path,
        out_root=out_root,
        work_dir=work_dir,
        ledger_path=tmp_dir / "ledger.sqlite",
        registry_path=tmp_dir / "compounds.sqlite",
        sleep_seconds=0.0,
        request=boom,
    )
    chembl_records = read_records(out_root / "chembl")
    assert chembl_records  # shards resumed
    # the ledger is idempotent: the resumed statuses are all audited skips
    assert report2["sources"]["chembl"]["ledger"]["written"] == 0
    assert report2["sources"]["chembl"]["ledger"]["skipped"] >= 1


def test_pipeline_outside_seed_target_is_unmapped_not_failed(pipeline):
    """A curated non-human target with no source mapping is audited as
    unmapped — never silently dropped and never a failure."""
    report, seed, out_root, *_ = pipeline
    assert "Q5A4W8" in report["mapping_status"]["pubchem"]
    assert report["sources"]["pubchem"]["failed_queries"] == {}


# ---------------------------------------------------------------------------
# Review round 1: compile-abort on durable-evidence risk (F3), vacuous-anchor
# HALT (F5), no-ledger runs (F6).
# ---------------------------------------------------------------------------


def test_failed_query_aborts_compile_preserving_committed_store(tmp_path):
    """F3 (review round 1): a failed query for a target whose shard is
    ALREADY committed must abort that source's compile loudly — the
    previous store stays byte-intact; durable evidence never shrinks on
    a transient source failure."""
    from bromodomain_triage.bioactivity.errors import SourceError

    seed = make_seed()
    out_root = tmp_path / "bioactivity"
    first = mine_bioactivity_dbs(
        seed=seed,
        out_root=out_root,
        work_dir=tmp_path / "work1",
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sources=("chembl",),
        sleep_seconds=0.0,
        request=fake_request,
    )
    assert first["sources"]["chembl"]["store_rows"] > 0
    committed = {
        path.name: path.read_bytes()
        for path in sorted((out_root / "chembl").glob("*"))
    }
    assert "O60885.jsonl" in committed

    def failing_request(url: str) -> bytes:
        raise SourceError(f"synthetic sustained failure at {url}")

    with pytest.raises(SourceError, match="aborting the chembl compile"):
        mine_bioactivity_dbs(
            seed=seed,
            out_root=out_root,
            work_dir=tmp_path / "work2",
            ledger_path=tmp_path / "ledger.sqlite",
            registry_path=tmp_path / "compounds.sqlite",
            sources=("chembl",),
            force=True,
            sleep_seconds=0.0,
            request=failing_request,
        )
    after = {
        path.name: path.read_bytes()
        for path in sorted((out_root / "chembl").glob("*"))
    }
    assert after == committed, (
        "the previous committed store must stay byte-intact"
    )
    reports = sorted(out_root.glob("mining_report_*.json"))
    latest = json.loads(reports[-1].read_text(encoding="utf-8"))
    aborted = latest["compile_aborted"]
    assert [entry["accession"] for entry in aborted] == ["O60885"]
    assert aborted[0]["source"] == "chembl"
    assert aborted[0]["preserved_targets"] == ["O60885"]
    assert latest["mapping_status"]["chembl"]["O60885"] == "failed:SourceError"


def test_failed_query_without_committed_shard_is_audited_not_fatal(tmp_path):
    """F3 caveat: with NO committed shard at stake the failed query is
    audited in the report and the compile still succeeds — nothing
    durable could shrink."""
    from bromodomain_triage.bioactivity.errors import SourceError

    def request(url: str) -> bytes:
        if "target.json?" in url and "Q5A4W8" in url:
            raise SourceError(f"synthetic sustained 503 burst at {url}")
        return fake_request(url)

    seed = make_seed()
    out_root = tmp_path / "bioactivity"
    report = mine_bioactivity_dbs(
        seed=seed,
        out_root=out_root,
        work_dir=tmp_path / "work",
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sources=("chembl",),
        sleep_seconds=0.0,
        request=request,
    )
    assert report["mapping_status"]["chembl"]["Q5A4W8"] == "failed:SourceError"
    assert report["sources"]["chembl"]["failed_queries"] != {}
    assert "compile_aborted" not in report
    records = read_records(out_root / "chembl")
    assert records  # O60885 rows compiled despite the sibling failure
    assert report["sources"]["chembl"]["store_rows"] == len(records)


def test_zero_compile_with_failed_queries_halts_the_anchor(tmp_path):
    """F5 (review round 1): an EMPTY compile while ANY curated target
    query failed leaves the inactive-retention anchor without an
    evidentiary basis — HALT loudly, never a vacuous record."""
    import re as _re

    from bromodomain_triage.bioactivity.errors import (
        AnchorMismatchError,
        SourceError,
        SourceNotFoundError,
    )

    aids_body = json.dumps({"IdentifierList": {"AID": [1806433]}}).encode()

    def request(url: str) -> bytes:
        if "/assay/target/accession/" in url:
            accession = _re.search(r"/accession/([^/]+)/", url).group(1)
            if accession == "O60885":
                return aids_body
            raise SourceError(f"sustained 404 burst at {url} (failure)")
        if "/summary/JSON" in url or "/concise/JSON" in url:
            # Per-AID failures (withdrawn detail endpoints) are a census,
            # not a target failure — the target still "maps".
            raise SourceNotFoundError(f"no match at {url} (HTTP 404)")
        raise AssertionError(f"unexpected URL in offline test: {url}")

    with pytest.raises(AnchorMismatchError, match="no evidentiary basis"):
        mine_bioactivity_dbs(
            seed=make_seed(),
            out_root=tmp_path / "bioactivity",
            work_dir=tmp_path / "work",
            ledger_path=tmp_path / "ledger.sqlite",
            registry_path=tmp_path / "compounds.sqlite",
            sources=("pubchem",),
            sleep_seconds=0.0,
            request=request,
        )


def test_write_ledger_false_compiles_with_legible_statuses(tmp_path):
    """F6 (review round 1): a ``write_ledger=False`` run stamps every
    freshly mined record ``skipped:ledger_disabled`` (a store-contract
    status), compiles cleanly, and never touches a ledger/registry."""
    seed = make_seed()
    out_root = tmp_path / "bioactivity"
    report = mine_bioactivity_dbs(
        seed=seed,
        out_root=out_root,
        work_dir=tmp_path / "work",
        ledger_path=tmp_path / "ledger.sqlite",
        registry_path=tmp_path / "compounds.sqlite",
        sources=("chembl",),
        write_ledger=False,
        sleep_seconds=0.0,
        request=fake_request,
    )
    assert "ledger_write" not in report
    records = read_records(out_root / "chembl")
    assert records
    assert all(
        record["ledger_status"] == "skipped:ledger_disabled"
        for record in records
    )
    ledger = report["sources"]["chembl"]["ledger"]
    assert ledger["written"] == 0 and ledger["rejected"] == 0
    assert ledger["skipped"] == len(records)
    assert not (tmp_path / "ledger.sqlite").exists()
    assert not (tmp_path / "compounds.sqlite").exists()
