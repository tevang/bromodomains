"""Ledger-writer tests (tasks 4.1–4.3): every row class — active,
explicit + below-threshold inactive, store-retained skips — validates
against the MIGRATED ledger validation (provenance kinds
``pubchem_aid``/``bindingdb_id``), with organism recorded on human AND
non-human rows and the domain-attribution carriers intact."""

from __future__ import annotations

import json

import pytest

from bromodomain_triage.bioactivity import miner
from bromodomain_triage.bioactivity.ledger_writer import AGENT, LedgerSession
from bromodomain_triage.bioactivity.pactivity import PACTIVITY_RULES_VERSION
from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.ledger.errors import LedgerError
from bromodomain_triage.ledger.schema import SCHEMA_VERSION
from bromodomain_triage.targets.flags import FLAG_CONFIDENCE_CAP

from tests.bioactivity_helpers import (
    BRD4_BD1,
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
    # F8 (review round 1): SIDs 469681418/469681419 curate to the SAME
    # compound with the SAME outcome — the second is an in-batch
    # duplicate of one assertion and collapses to an audited skip (both
    # records stay queryable in the store; only one asserts in the
    # ledger).
    assert len(written) == 1 and len(skipped) == 2
    assert {
        r["ledger_status"]
        for r in records
        if r["source_record_id"] == "1806433/469681419"
    } == {"skipped:already_ledgered"}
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
    # 4 rows: the tandem-construct active assay ("BRD4-BD1,2 by FRET" —
    # review round 1, F4 — attributed at protein level to BOTH seeded
    # domains, flagged) + the unnamed inactive assay (both seeded
    # domains); unchanged on rerun.
    assert len(rows) == 4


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


# ---------------------------------------------------------------------------
# Review round 1: rules provenance (F1), supersession memory (F2), tandem
# attribution (F4), skip census (F7), in-batch duplicates (F8), PubChem
# join tokens (F9), unseeded accessions (F12).
# ---------------------------------------------------------------------------


def test_rules_provenance_tokens_are_stamped_on_every_row(session):
    """F1: every written row is auditable against the rules that
    computed it — the ``pactivity_rules`` + ``call_rule`` infra-note
    tokens beside the threshold pair."""
    session_obj, tmp_path = session
    session_obj.write_bioactivity_rows(_chembl_records())
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "chembl_activity_id"})
    assert len(rows) == 4  # F4 tandem fixture + protein-level inactive
    for row in rows:
        assert f"pactivity_rules={PACTIVITY_RULES_VERSION}" in row["infra_note"]
        assert "call_rule=pActivity>=6.0" in row["infra_note"]
        assert row["threshold_value"] == 6.0
        assert row["threshold_comparator"] == ">="


def test_rules_version_bump_supersedes_stale_rules_rows(tmp_path):
    """F1: a rules/threshold bump must SUPERSEDE the stale-rule rows via
    the append-only trail — never a blanket-skip (the store/ledger never
    diverge on rules provenance), and the old-rule rows stay visible."""
    seed = make_seed()
    paths = {
        "ledger_path": tmp_path / "ledger.sqlite",
        "registry_path": tmp_path / "compounds.sqlite",
        "seed": seed,
    }
    with LedgerSession(**paths, run_id="run-1") as session:
        report1 = session.write_bioactivity_rows(_chembl_records())
    assert len(report1.written_ids) == 4
    with LedgerSession(
        **paths, run_id="run-2", rules_version="pactivity_v999"
    ) as session:
        records = _chembl_records()
        report2 = session.write_bioactivity_rows(records)
    statuses = {r["source_record_id"]: r["ledger_status"] for r in records}
    assert statuses["8046397"] == "written"
    assert statuses["5789437"] == "written"
    assert len(report2.written_ids) == 4
    assert set(report2.written_ids).isdisjoint(report1.written_ids)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        history = ledger.query(
            {"provenance_kind": "chembl_activity_id"}, include_superseded=True
        )
        live = ledger.query({"provenance_kind": "chembl_activity_id"})
    assert len(history) == 8 and len(live) == 4
    # The append-only trail keeps the superseded old-rule rows visible…
    superseded = [r for r in history if r["superseded_by"] is not None]
    assert len(superseded) == 4
    assert all(
        f"pactivity_rules={PACTIVITY_RULES_VERSION}" in r["infra_note"]
        for r in superseded
    )
    assert set(report2.written_ids) == {r["superseded_by"] for r in superseded}
    # …and every live row carries the bumped rules token.
    assert all(
        "pactivity_rules=pactivity_v999" in r["infra_note"] for r in live
    )
    assert all("call_rule=pActivity>=6.0" in r["infra_note"] for r in live)


def test_live_row_without_rules_token_halts_the_write(tmp_path):
    """F1: a live row at the provenance triple carrying NO rules token
    (pre-fix or foreign/manual row) must HALT the write loudly — never
    a silent blanket-skip and never a silent overwrite."""
    seed = make_seed()
    paths = {
        "ledger_path": tmp_path / "ledger.sqlite",
        "registry_path": tmp_path / "compounds.sqlite",
        "seed": seed,
    }
    with LedgerSession(**paths, run_id="run-1") as session:
        session.write_bioactivity_rows(_chembl_records())
    # Simulate a pre-fix ledger: retire every written row in favour of a
    # token-less legacy import (append-only surgery via supersession).
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        live = ledger.query({"provenance_kind": "chembl_activity_id"})
        for row in live:
            legacy = {
                key: value
                for key, value in row.items()
                if key not in ("id", "superseded_by", "created_at")
            }
            legacy["run_id"] = "legacy-import-run-1"
            legacy["agent"] = AGENT
            legacy["infra_note"] = (
                str(row["infra_note"])
                .replace(f" pactivity_rules={PACTIVITY_RULES_VERSION}", "")
                .replace(" call_rule=pActivity>=6.0", "")
            )
            assert "pactivity_rules=" not in legacy["infra_note"]
            ledger.supersede(str(row["id"]), legacy)
    with LedgerSession(**paths, run_id="run-2") as session:
        with pytest.raises(LedgerError, match="NO pactivity_rules token"):
            session.write_bioactivity_rows(_chembl_records())


def test_human_supersession_is_never_resurrected(tmp_path):
    """F2: when a human correction retires the assertion's rows
    (cross-key supersession), a routine re-run of the SAME source
    records stays ``skipped:superseded`` — no fresh live row is ever
    inserted over the correction."""
    seed = make_seed()
    paths = {
        "ledger_path": tmp_path / "ledger.sqlite",
        "registry_path": tmp_path / "compounds.sqlite",
        "seed": seed,
    }
    with LedgerSession(**paths, run_id="run-1") as session:
        report1 = session.write_bioactivity_rows(_pubchem_records())
    assert len(report1.written_ids) == 2  # 469681418: one per BRD4 domain
    with CompoundRegistry(tmp_path / "compounds.sqlite") as registry:
        corrected_compound = registry.curate(
            "c1ccccc1",
            source_kind="literature",
            library_or_catalogue="manual:review",
            note="review-round-1 F2 test correction",
        )
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        live = ledger.query({"provenance_kind": "pubchem_aid"})
        assert len(live) == 2
        # The human correction retires BOTH rows in favour of rows for a
        # different compound (a mis-typed-key correction).
        for row in live:
            correction = {
                key: value
                for key, value in row.items()
                if key not in ("id", "superseded_by", "created_at")
            }
            correction["compound_id"] = corrected_compound
            correction["run_id"] = "human-correction-run-1"
            correction["agent"] = "manual-review"
            ledger.supersede(
                str(row["id"]), correction, allow_key_change=True
            )
    with LedgerSession(**paths, run_id="run-2") as session:
        records = _pubchem_records()
        # The miner wires target identity in before the writer (the
        # store contract needs organism/target_protein_name on every
        # record, including the early-skip ones).
        miner._fill_seed_target(records, [BRD4_BD1, BRD4_BD2])
        report2 = session.write_bioactivity_rows(records)
    statuses = {r["source_record_id"]: r["ledger_status"] for r in records}
    assert statuses["1806433/469681418"] == "skipped:superseded"
    assert statuses["1806433/469681419"] == "skipped:superseded"
    assert statuses["1806433/999999999"] == "skipped:classification_no_threshold"
    assert report2.written_ids == []
    from bromodomain_triage.bioactivity.store import validate_records

    assert validate_records(records) == []  # the new status is contractual
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        history = ledger.query(
            {"provenance_kind": "pubchem_aid"}, include_superseded=True
        )
        live_now = ledger.query({"provenance_kind": "pubchem_aid"})
    # Nothing was re-inserted over the correction: the only live rows
    # are the human corrections, the retirements stay on the trail.
    assert len(history) == 4
    assert {r["compound_id"] for r in live_now} == {corrected_compound}
    retired = [r for r in history if str(r["run_id"]) == "run-1"]
    assert len(retired) == 2
    assert all(r["superseded_by"] is not None for r in retired)


def test_tandem_constructs_flag_every_named_domain(session):
    """F4: an assay naming a TANDEM multi-domain construct
    ("BRD4-BD1,2 by FRET", "BD1/BD2", "BD1+BD2") is attributed at
    protein level to EVERY seeded domain — flagged and capped — never
    silently attributed to the FIRST matched ordinal at full
    confidence."""
    session_obj, tmp_path = session
    variants = {
        "8046397": None,  # fixture text: "BRD4-BD1,2 by FRET assay"
        "tandem-slash": "BRD4-BD1/BD2 by TR-FRET assay",
        "tandem-plus": "BRD4-BD1+BD2 counter-screen assay",
    }
    rows_written: dict[str, int] = {}
    for record_id, description in variants.items():
        records = _chembl_records()
        record = next(r for r in records if r["source_record_id"] == "8046397")
        record["source_record_id"] = record_id
        if description is not None:
            record["assay_description"] = description
        report = session_obj.write_bioactivity_rows([record])
        assert record["ledger_status"] == "written", (record_id, description)
        rows_written[record_id] = len(report.written_ids)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "chembl_activity_id"})
    by_ref: dict[str, list] = {}
    for row in rows:
        by_ref.setdefault(str(row["provenance_ref"]), []).append(row)
    for record_id in variants:
        record_rows = by_ref[record_id]
        assert rows_written[record_id] == 2, record_id
        # BOTH seeded BRD4 domains, flagged protein-level rows.
        assert {r["target_domain_id"] for r in record_rows} == {
            "O60885:58-169",
            "O60885:349-460",
        }, record_id
        for row in record_rows:
            assert "domain_attribution=protein_level" in row["infra_note"]
            assert "domain_attribution_unverified" in row["infra_note"]
            assert (
                "tandem multi-domain construct (BD1, BD2)"
                in row["confidence_reason"]
            )
            assert row["confidence_value"] == FLAG_CONFIDENCE_CAP
    # …while whitespace-separated prose is NOT a tandem ("BD1, 2024").
    records = _chembl_records()
    prose = next(r for r in records if r["source_record_id"] == "8046397")
    prose["source_record_id"] = "prose-bd1"
    prose["assay_description"] = "BRD4-BD1, 2024 counter-screen assay"
    report = session_obj.write_bioactivity_rows([prose])
    assert prose["ledger_status"] == "written"
    assert len(report.written_ids) == 1
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        prose_rows = ledger.query({"provenance_ref": "prose-bd1"})
    assert [r["target_domain_id"] for r in prose_rows] == ["O60885:58-169"]
    assert "domain_attribution=domain_construct" in prose_rows[0]["infra_note"]
    assert "domain_attribution_unverified" not in prose_rows[0]["infra_note"]


def test_in_batch_duplicates_collapse_but_differing_outcomes_write(session):
    """F8: within one write batch an IDENTICAL duplicate assertion
    (same provenance, compound, domain and outcome) collapses to
    ``skipped:already_ledgered`` — but a DIFFERING outcome is real
    evidence (binding-mode disagreement) and both assertions write."""
    session_obj, tmp_path = session
    records = _pubchem_records()
    base = next(
        r for r in records if r["source_record_id"] == "1806433/469681418"
    )
    duplicate = dict(base, source_record_id="1806433/469681418#2")
    disagreement = dict(
        base,
        source_record_id="1806433/469681418#3",
        classification="active",
        normalised_pactivity=8.0,
        reported_value="0.01",
    )
    report = session_obj.write_bioactivity_rows(
        [base, duplicate, disagreement]
    )
    assert base["ledger_status"] == "written"
    assert duplicate["ledger_status"] == "skipped:already_ledgered"
    assert disagreement["ledger_status"] == "written"
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "pubchem_aid"})
    # 2 domains x 2 outcomes — the duplicate added nothing.
    assert len(rows) == 4
    assert len(report.written_ids) == 4
    outcomes: dict[str, set] = {}
    for row in rows:
        outcomes.setdefault(str(row["outcome"]), set()).add(
            row["target_domain_id"]
        )
    assert outcomes == {
        "inactive": {"O60885:58-169", "O60885:349-460"},
        "active": {"O60885:58-169", "O60885:349-460"},
    }


def test_pubchem_rows_carry_sid_and_store_record_id_tokens(session):
    """F9: the SID and the writer-visible store record id (which can
    carry a ``#<n>`` panel-dup suffix the bare provenance AID lacks)
    keep the store→ledger audit join explicit on every PubChem row."""
    session_obj, tmp_path = session
    session_obj.write_bioactivity_rows(_pubchem_records())
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "pubchem_aid"})
    assert len(rows) == 2  # record 469681418, one row per BRD4 domain
    for row in rows:
        assert row["provenance_ref"] == "1806433"
        assert "pubchem_sid=469681418" in row["infra_note"]
        assert "store_record_id=1806433/469681418" in row["infra_note"]


# ---------------------------------------------------------------------------
# Review round 3: per-triple rules-bump reconciliation (G1), assay-field
# drift across a bump (G2), word-phrased tandem attribution (G4).
# ---------------------------------------------------------------------------


def _f8_pair(order: tuple[str, str] = ("inactive", "active")) -> list[dict]:
    """The F8 legitimate pair: one compound, one AID, TWO outcomes."""
    records = _pubchem_records()
    base = next(
        r for r in records if r["source_record_id"] == "1806433/469681418"
    )
    disagreement = dict(
        base,
        source_record_id="1806433/469681418#3",
        classification="active",
        normalised_pactivity=8.0,
        reported_value="0.01",
    )
    pair = {"inactive": base, "active": disagreement}
    return [pair[name] for name in order]


def test_rules_bump_reconciles_differing_outcome_pairs_per_triple(tmp_path):
    """G1 (review round 3): a triple holding TWO differing-outcome live
    rows under the OLD rules (the legitimate F8 pair) must bump
    cleanly — every stale sibling superseded, the fresh rows current —
    with NO spurious 'different outcome' HALT, whatever the batch order,
    and a re-run under the bumped rules is a clean no-op (the round-2
    defect re-fired the HALT on every re-run, stranding old-rule rows
    live forever)."""
    seed = make_seed()
    paths = {
        "ledger_path": tmp_path / "ledger.sqlite",
        "registry_path": tmp_path / "compounds.sqlite",
        "seed": seed,
    }
    with LedgerSession(**paths, run_id="run-1") as session:
        report1 = session.write_bioactivity_rows(_f8_pair())
    assert len(report1.written_ids) == 4  # 2 domains x 2 outcomes
    with LedgerSession(
        **paths, run_id="run-2", rules_version="pactivity_v999"
    ) as session:
        pair = _f8_pair(order=("active", "inactive"))  # reversed order
        report2 = session.write_bioactivity_rows(pair)
        assert [r["ledger_status"] for r in pair] == ["written", "written"]
    assert len(report2.written_ids) == 4
    assert set(report2.written_ids).isdisjoint(report1.written_ids)
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        history = ledger.query(
            {"provenance_kind": "pubchem_aid"}, include_superseded=True
        )
        live = ledger.query({"provenance_kind": "pubchem_aid"})
    # Every stale sibling (both old-rule outcomes, both domains) is
    # superseded; the live set is exactly the fresh pair — 2 domains x
    # 2 outcomes, ALL stamped with the bumped rules.
    assert len(history) == 8 and len(live) == 4
    superseded = [r for r in history if r["superseded_by"] is not None]
    assert len(superseded) == 4
    assert all(
        f"pactivity_rules={PACTIVITY_RULES_VERSION}" in r["infra_note"]
        for r in superseded
    )
    assert all("pactivity_rules=pactivity_v999" in r["infra_note"] for r in live)
    outcomes: dict[str, set] = {}
    for row in live:
        outcomes.setdefault(str(row["outcome"]), set()).add(
            row["target_domain_id"]
        )
    assert outcomes == {
        "inactive": {"O60885:58-169", "O60885:349-460"},
        "active": {"O60885:58-169", "O60885:349-460"},
    }
    # Re-run under the bumped rules: a clean no-op — the HALT must NOT
    # re-fire on the fresh differing-outcome pair.
    with LedgerSession(
        **paths, run_id="run-3", rules_version="pactivity_v999"
    ) as session:
        again = _f8_pair()
        report3 = session.write_bioactivity_rows(again)
    assert report3.written_ids == []
    assert [r["ledger_status"] for r in again] == [
        "skipped:already_ledgered",
        "skipped:already_ledgered",
    ]


def test_differing_outcome_without_stale_sibling_still_halts(tmp_path):
    """G1 (review round 3): the 'different outcome' HALT is RETAINED
    for the genuine case — a live CURRENT-rules row whose outcome
    disagrees with the recomputed record and NO stale sibling on the
    triple to absorb it (source drift or a manual edit under the
    current rules)."""
    seed = make_seed()
    paths = {
        "ledger_path": tmp_path / "ledger.sqlite",
        "registry_path": tmp_path / "compounds.sqlite",
        "seed": seed,
    }
    with LedgerSession(**paths, run_id="run-1") as session:
        session.write_bioactivity_rows(_f8_pair(order=("inactive",)))
    with LedgerSession(**paths, run_id="run-2") as session:  # SAME rules
        with pytest.raises(LedgerError, match="DIFFERENT outcome"):
            session.write_bioactivity_rows(_f8_pair(order=("active",)))


def test_rules_bump_supersedes_across_assay_field_drift(tmp_path):
    """G2 (review round 3): a REAL assay-field change across the rules
    bump (the source re-annotated the assay text, so ``assay_method``
    drifts) still supersedes — through the ledger's
    ``allow_key_change`` mis-typed-key correction path — instead of
    aborting the whole batch on an uncaught key-mismatch LedgerError."""
    seed = make_seed()
    paths = {
        "ledger_path": tmp_path / "ledger.sqlite",
        "registry_path": tmp_path / "compounds.sqlite",
        "seed": seed,
    }
    with LedgerSession(**paths, run_id="run-1") as session:
        report1 = session.write_bioactivity_rows(_chembl_records())
    assert len(report1.written_ids) == 4
    drifted = _chembl_records()
    for record in drifted:
        # A re-annotation prefix changes the derived ``assay_method``
        # without touching tandem attribution, values or outcomes (a
        # suffix could be lost to the 160-char truncation).
        record["assay_description"] = (
            f"Revised annotation: {record['assay_description']}"
        )
    with LedgerSession(
        **paths, run_id="run-2", rules_version="pactivity_v999"
    ) as session:
        report2 = session.write_bioactivity_rows(drifted)
    assert len(report2.written_ids) == 4
    assert [
        r["ledger_status"]
        for r in drifted
        if r["normalised_pactivity"] is not None
    ] == ["written", "written"]
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        history = ledger.query(
            {"provenance_kind": "chembl_activity_id"}, include_superseded=True
        )
        live = ledger.query({"provenance_kind": "chembl_activity_id"})
    assert len(history) == 8 and len(live) == 4
    assert all("Revised annotation:" in str(r["assay_method"]) for r in live)
    assert all(
        "pactivity_rules=pactivity_v999" in r["infra_note"] for r in live
    )
    superseded = [r for r in history if r["superseded_by"] is not None]
    assert len(superseded) == 4
    assert all("Revised annotation:" not in str(r["assay_method"])
               for r in superseded)


def test_word_phrased_tandem_descriptions_flag_protein_level(session):
    """G4 (review round 3): WORD-phrased tandem descriptions — "first
    and second bromodomains", "both bromodomains", "N-terminal and
    C-terminal bromodomain", "tandem bromodomains" (all verified live
    in the ChEMBL O60885 corpus) — indicate measurement on BOTH/ALL
    domains of a multi-bromodomain protein without a resolvable single
    domain: protein-level attribution with the unverified flag, same as
    the digit tandem — never a full-confidence single-domain row won by
    a digit-ordinal appearing elsewhere in the text."""
    session_obj, tmp_path = session
    variants = {
        "w-first-second": (
            "Displacement of acetylated histone peptide from the"
            " first and second bromodomains of BRD4"
        ),
        "w-both": (
            "Displacement of acetylated histone peptide from"
            " both bromodomains of BRD4"
        ),
        # verbatim ChEMBL O60885 corpus phrasing (activity ids
        # 17794862…, BROMOscan): conjunctive plural + "(BRD4(1) and
        # BRD4(2))" parenthetical that must NOT parse as ordinals.
        "w-bromoscan": (
            "BROMOscan Binding Assay: A BROMOscan binding assay was"
            " utilized to test the in vitro binding activity of"
            " (S)-Compounds 1, 2, 3, 4, 5 and 7 to the first and"
            " second bromodomains (BRD4(1) and BRD4(2)), separately"
        ),
        "w-tandem": (
            "Homogeneous Time Resolved Fluorescence Resonance Energy"
            " Transfer (TR-FRET) Assay: Binding of the two tandem"
            " bromodomains, BRD4-1 and BRD4-2"
        ),
        "w-nc-term": (
            "Displacement of acetylated histone peptide from the"
            " N-terminal and C-terminal bromodomains of BRD4"
        ),
        # G4's hazard case: a word-phrased BOTH-domain measurement
        # with a digit-ordinal appearing elsewhere in the text — the
        # digit must not silently win a single-domain attribution.
        "w-mixed-digit": (
            "Displacement of acetylated histone peptide from the"
            " first and second bromodomains of BRD4 (counter-screened"
            " against BRD4-BD2)"
        ),
    }
    for record_id, description in variants.items():
        records = _chembl_records()
        record = next(r for r in records if r["source_record_id"] == "8046397")
        record["source_record_id"] = f"w{record_id}"
        record["assay_description"] = description
        report = session_obj.write_bioactivity_rows([record])
        assert record["ledger_status"] == "written", record_id
        assert len(report.written_ids) == 2, record_id
        with Ledger(tmp_path / "ledger.sqlite") as ledger:
            rows = ledger.query({"provenance_ref": f"w{record_id}"})
        assert {r["target_domain_id"] for r in rows} == {
            "O60885:58-169",
            "O60885:349-460",
        }, record_id
        for row in rows:
            assert "domain_attribution=protein_level" in row["infra_note"], record_id
            assert "domain_attribution_unverified" in row["infra_note"], record_id
            assert (
                "tandem multi-domain construct (BD1, BD2)"
                in row["confidence_reason"]
            ), record_id
    # …while a genuinely single-domain word form still attributes to
    # that domain construct at full confidence.
    records = _chembl_records()
    single = next(r for r in records if r["source_record_id"] == "8046397")
    single["source_record_id"] = "wsingle"
    single["assay_description"] = (
        "Inhibition of the second bromodomain of BRD4 by TR-FRET"
    )
    report = session_obj.write_bioactivity_rows([single])
    assert single["ledger_status"] == "written"
    assert len(report.written_ids) == 1
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_ref": "wsingle"})
    assert [r["target_domain_id"] for r in rows] == ["O60885:349-460"]
    assert "domain_attribution=domain_construct" in rows[0]["infra_note"]
    assert "domain_attribution_unverified" not in rows[0]["infra_note"]


# ---------------------------------------------------------------------------
# Review cap-extension (final batch): digit-conjunctive tandem attribution
# (H1), unversioned-row HALT dominance on mixed triples (H2).
# ---------------------------------------------------------------------------


def test_digit_conjunctive_tandem_descriptions_flag_protein_level(session):
    """H1 (review cap-extension): DIGIT-conjunctive tandem phrasings —
    verbatim committed-corpus strings GLM enumerated (the BROMOscan
    residue-spanning family: chembl/O60885.001.jsonl:7596,
    chembl/Q15059.jsonl:685, chembl/P25440.jsonl:895,
    chembl/Q58F21.jsonl:267; identical assay text mined into
    pubchem/Q15059.jsonl:443 and pubchem/P25440.jsonl:657) — span BOTH
    bromodomains in their residue ranges and must resolve BOTH
    ordinals: protein-level flagged rows on every seeded domain, NEVER
    a full-confidence single-domain ``domain_construct`` row won by the
    first matched digit."""
    session_obj, tmp_path = session
    variants = {
        # chembl/O60885.001.jsonl:7596 (source_record_id 20638651)
        "h1-brd4-and": (
            "Binding affinity to human partial length BRD4 long isoform"
            " bromodomain 1 and 2 (N44 to E460 residues) expressed in"
            " bacterial expression system by BROMOscan assay by"
            " BROMOscan assay"
        ),
        # chembl/Q15059.jsonl:685 (20638648); identical assay text on
        # pubchem/Q15059.jsonl:443 (1652238/442062792)
        "h1-brd3-and": (
            "Binding affinity to human partial length BRD3 bromodomain"
            " 1 and 2 (P24 to P416 residues) expressed in bacterial"
            " expression system by BROMOscan assay"
        ),
        # chembl/P25440.jsonl:895 (20638645); identical assay text on
        # pubchem/P25440.jsonl:657 (1652235/442062792)
        "h1-brd2-and": (
            "Binding affinity to human BRD2 isoform 1 bromodomain 1"
            " and 2 (K71 to D455 residues) expressed in bacterial"
            " expression system by BROMOscan assay"
        ),
        # chembl/Q58F21.jsonl:267 (20638654)
        "h1-brdt-and": (
            "Binding affinity to human partial length BRDT isoform b"
            " bromodomain 1 and 2 (N21 to E382 residues) expressed in"
            " bacterial expression system by BROMOscan assay"
        ),
        # chembl/O60885.001.jsonl:632 (15091472) — the slash-joined
        # sibling of the same digit-conjunctive family
        "h1-brd4-slash": (
            "Inhibition of human BRD4 bromodomain 1/2 by BROMOscan assay"
        ),
        # the parallel "BD N and M" gap reachable from the same code
        # path (H1: one shared continuation class)
        "h1-bd-and": "BRD4-BD1 and 2 counter-screen assay",
    }
    for record_id, description in variants.items():
        records = _chembl_records()
        record = next(r for r in records if r["source_record_id"] == "8046397")
        record["source_record_id"] = record_id
        record["assay_description"] = description
        report = session_obj.write_bioactivity_rows([record])
        assert record["ledger_status"] == "written", record_id
        assert len(report.written_ids) == 2, record_id
        with Ledger(tmp_path / "ledger.sqlite") as ledger:
            rows = ledger.query({"provenance_ref": record_id})
        assert {r["target_domain_id"] for r in rows} == {
            "O60885:58-169",
            "O60885:349-460",
        }, record_id
        for row in rows:
            assert "domain_attribution=protein_level" in row["infra_note"], record_id
            assert "domain_attribution_unverified" in row["infra_note"], record_id
            assert (
                "tandem multi-domain construct (BD1, BD2)"
                in row["confidence_reason"]
            ), record_id
            assert row["confidence_value"] == FLAG_CONFIDENCE_CAP, record_id
    # Guard 1: a genuinely single-domain digit mention with a
    # single-domain residue range (BRD4 BD1 = N44…S168) still
    # attributes the domain construct at full confidence.
    records = _chembl_records()
    single = next(r for r in records if r["source_record_id"] == "8046397")
    single["source_record_id"] = "h1-single"
    single["assay_description"] = (
        "Binding affinity to human partial length BRD4 bromodomain 1"
        " (N44 to S168 residues) expressed in bacterial expression"
        " system by BROMOscan assay"
    )
    report = session_obj.write_bioactivity_rows([single])
    assert single["ledger_status"] == "written"
    assert len(report.written_ids) == 1
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_ref": "h1-single"})
    assert [r["target_domain_id"] for r in rows] == ["O60885:58-169"]
    assert "domain_attribution=domain_construct" in rows[0]["infra_note"]
    assert "domain_attribution_unverified" not in rows[0]["infra_note"]
    # Guard 2 (corpus-verbatim, chembl/O60885.001.jsonl:24065 family):
    # assay-VOLUME prose "…40 μL for BD2" — the leading digit of a
    # multi-digit quantity is NEVER a continuation ordinal, so the
    # tandem verdict stays exactly (BD1, BD2), not (BD1, BD2, BD4).
    records = _chembl_records()
    volume = next(r for r in records if r["source_record_id"] == "8046397")
    volume["source_record_id"] = "h1-volume"
    volume["assay_description"] = (
        "AlphaScreen Assay: BRD4-BD1 and BRD4-BD2 assays were conducted"
        " in white 384-well polystyrene plate in a final volume of 20"
        " μL for BD1 and 40 μL for BD2."
    )
    report = session_obj.write_bioactivity_rows([volume])
    assert volume["ledger_status"] == "written"
    assert len(report.written_ids) == 2
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_ref": "h1-volume"})
    assert {r["target_domain_id"] for r in rows} == {
        "O60885:58-169",
        "O60885:349-460",
    }
    for row in rows:
        assert (
            "tandem multi-domain construct (BD1, BD2)"
            in row["confidence_reason"]
        )
        assert "BD4" not in row["confidence_reason"]


def test_unversioned_live_row_halts_before_mixed_triple_reconciliation(tmp_path):
    """H2 (review cap-extension): the token-less-row HALT is DOMINANT —
    on a MIXED triple (a live UNVERSIONED row plus a live STALE
    versioned row) the write HALTs BEFORE the stale-row reconciliation
    can supersede the stale sibling and append fresh alongside the
    foreign row (which would leave two live identical assertions on
    the triple; no unique index stops it)."""
    seed = make_seed()
    paths = {
        "ledger_path": tmp_path / "ledger.sqlite",
        "registry_path": tmp_path / "compounds.sqlite",
        "seed": seed,
    }
    with LedgerSession(**paths, run_id="run-1") as session:
        report = session.write_bioactivity_rows(_chembl_records())
    assert len(report.written_ids) == 4  # 2 records x 2 BRD4 domains
    # Mixed triple surgery: append a token-less legacy TWIN of the
    # 8046397/BD1 live row (same compound/domain/outcome) — the triple
    # now holds one live versioned (soon-stale) row AND one live
    # unversioned row.
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        target = next(
            row
            for row in ledger.query({"provenance_ref": "8046397"})
            if row["target_domain_id"] == "O60885:58-169"
        )
        legacy = {
            key: value
            for key, value in target.items()
            if key not in ("id", "superseded_by", "created_at")
        }
        legacy["run_id"] = "legacy-import-run-1"
        legacy["agent"] = AGENT
        legacy["infra_note"] = (
            str(target["infra_note"])
            .replace(f" pactivity_rules={PACTIVITY_RULES_VERSION}", "")
            .replace(" call_rule=pActivity>=6.0", "")
        )
        assert "pactivity_rules=" not in legacy["infra_note"]
        legacy_id = ledger.append(legacy)[0]
    # A rules-bump re-write must HALT on the mixed triple — BEFORE the
    # stale v1 sibling is superseded — never reconcile silently.
    with LedgerSession(
        **paths, run_id="run-2", rules_version="pactivity_v999"
    ) as session:
        with pytest.raises(LedgerError, match="NO pactivity_rules token"):
            session.write_bioactivity_rows(_chembl_records())
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        history = ledger.query(
            {"provenance_kind": "chembl_activity_id"}, include_superseded=True
        )
        live = ledger.query({"provenance_kind": "chembl_activity_id"})
    # Nothing moved: the batch is atomic on the HALT — the stale v1
    # sibling is NOT superseded, no fresh v999 rows, the token-less row
    # untouched; the ledger holds exactly the pre-audit rows.
    assert len(history) == 5
    assert len(live) == 5
    assert all(row["superseded_by"] is None for row in live)
    assert {row["id"] for row in live} >= {legacy_id}
    assert all(
        "pactivity_rules=pactivity_v999" not in str(row["infra_note"])
        for row in history
    )


def test_value_carrying_inconclusive_row_is_no_definitive_call(session):
    """F7: a record CARRYING a value whose relation bound certifies no
    definitive call (e.g. `>10 nM` -> pActivity 8.0 is inconclusive) is
    the distinct store-retained skip ``skipped:no_definitive_call``,
    censused separately from classification-only skips."""
    session_obj, tmp_path = session
    records = _bindingdb_records()
    # As in the miner's wiring, target identity is filled in before the
    # writer — the store contract requires it on early-skip records too.
    miner._fill_seed_target(records, [BRD4_BD1, BRD4_BD2])
    inconclusive = records[0]
    inconclusive["classification"] = "inconclusive"  # as built from ">10 nM"
    session_obj.write_bioactivity_rows(records)
    statuses = {r["source_record_id"]: r["ledger_status"] for r in records}
    assert (
        statuses[inconclusive["source_record_id"]]
        == "skipped:no_definitive_call"
    )
    assert all(
        status == "written"
        for record_id, status in statuses.items()
        if record_id != inconclusive["source_record_id"]
    )
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query({"provenance_kind": "bindingdb_id"})
    assert len(rows) == 2 * (len(records) - 1)  # one row per domain each
    assert all(
        row["provenance_ref"] != inconclusive["source_record_id"]
        for row in rows
    )
    from bromodomain_triage.bioactivity.store import validate_records

    assert validate_records(records) == []  # the new status is contractual
    # F7: the session census splits by the FULL skipped reason.
    session_obj.write_bioactivity_rows(_pubchem_records())
    assert session_obj.skipped_census == {
        "skipped:no_definitive_call": 1,
        "skipped:already_ledgered": 1,  # the F8 duplicate, separately
        "skipped:classification_no_threshold": 1,
    }


def test_unseeded_accession_is_an_audited_skip_not_a_rejection(session):
    """F12: an accession outside the curated seed is an audited skip
    (``skipped:unseeded_accession``) — never a pseudo-rejection
    (``rejected:<status>`` stays ``rejected:<rejection_reason>``)."""
    session_obj, tmp_path = session
    records = _chembl_records()
    for record in records:
        record["target_accession"] = "P99999"  # not in the curated seed
    session_obj.write_bioactivity_rows(records)
    statuses = {r["source_record_id"]: r["ledger_status"] for r in records}
    assert statuses["8046397"] == "skipped:unseeded_accession"
    assert statuses["5789437"] == "skipped:unseeded_accession"
    # the value-unresolvable record is rejected FIRST (decision-4 triad)
    assert statuses["12072796"] == "rejected:missing_unit"
    assert session_obj.skipped_census["skipped:unseeded_accession"] == 2
    assert "rejected:unseeded_accession" not in session_obj.skipped_census
    from bromodomain_triage.bioactivity.store import validate_records

    assert validate_records(records) == []  # the new status is contractual
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query({"provenance_kind": "chembl_activity_id"}) == []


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
