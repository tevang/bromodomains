"""Offline pipeline tests (tasks 4.1-4.3): fixture entries through the full
miner path produce the correct store records (exclusion with reasons,
UniProt contacts, KAc-Asn, campaign, skip reasons); the ledger writer's
row shape validates against the ARCHIVED ledger validation; unresolvable
chains get a skip_reason and no ledger row; the 5R4Z anchor gate halts on
contradiction (normative acceptance rule, decision 6).
"""

from __future__ import annotations

import pytest

from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.ledger.errors import LedgerError
from bromodomain_triage.structures.errors import (
    AnchorMismatchError,
    RcsbError,
    StoreValidationError,
)
from bromodomain_triage.structures.ledger_writer import (
    ASSAY_METHOD,
    ASSAY_OBSERVABLE,
    write_structural_pose_rows,
)
from bromodomain_triage.structures.miner import (
    ANCHOR_CCD,
    ANCHOR_PDB_ID,
    mine_entry,
    mine_pf00439_dataset,
    verify_5r4z_anchor,
)
from tests.structures_helpers import make_seed, read_fixture


@pytest.fixture(scope="module")
def records():
    return mine_entry(
        "9ZZZ",
        seed=make_seed(),
        fetch_mmcif=lambda pdb_id: read_fixture("mini_9ZZZ.cif"),
        fetch_ccd_smiles=lambda comp_id: "CCO",
        retrieval_date="2026-10-31",
        retrieved_at="2026-10-31T00:00:00+00:00",
    )


def _by_ccd(records, ccd):
    return next(r for r in records if r["ccd"] == ccd)


# --- full miner path (4.1) ------------------------------------------------


def test_mine_entry_retained_annotation(records):
    lgd = _by_ccd(records, "LGD")
    assert lgd["retained"] is True
    assert lgd["exclusion_reason"] is None
    assert lgd["contact_residues"] == [104, 105]
    assert lgd["contact_count"] == 2
    assert lgd["contacts_kac_asn"] is True
    assert lgd["kac_asn_position"] == 105
    assert lgd["kac_asn_basis"] == "heuristic"
    assert lgd["target_domain_id"] == "P12346:100-107"
    assert lgd["uniprot_accession"] == "P12346"
    assert lgd["domain_chain"] == "A"
    assert lgd["skip_reason"] is None
    assert lgd["campaign"] == "xchem_fragment_screen"
    assert lgd["campaign_basis"].startswith("title_keyword:xchem")
    assert lgd["retrieval_date"] == "2026-10-31"
    lga = _by_ccd(records, "LGA")
    assert lga["contact_residues"] == [101]
    assert lga["contacts_kac_asn"] is False


def test_mine_entry_exclusion_audit(records):
    reasons = {r["ccd"]: r["exclusion_reason"] for r in records if not r["retained"]}
    assert reasons == {
        "GOL": "list:GOL",
        "NA": "list:NA",
        "UNK": "heavy_atom_floor:3",
        "FAD": "cofactor:FAD",
    }
    for record in records:
        if not record["retained"]:
            assert record["contact_residues"] is None
            assert record["skip_reason"] is None


def test_mine_entry_skip_reasons_for_unresolvable_chains(records):
    assert _by_ccd(records, "FAR")["skip_reason"] == "unseeded_uniprot:QZZZZ9"
    assert _by_ccd(records, "INS")["skip_reason"] == "insertion_coded_chain"
    assert _by_ccd(records, "NMP")["skip_reason"] == "no_uniprot_mapping"
    for ccd in ("FAR", "INS", "NMP"):
        record = _by_ccd(records, ccd)
        assert record["retained"] is True
        assert record["target_domain_id"] is None
        assert record["contact_count"] == 0
        assert record["contacts_kac_asn"] is None


# --- anchor gate (decision 6) ---------------------------------------------


def _filler_record() -> dict:
    return {
        "schema_version": 1,
        "pdb_id": ANCHOR_PDB_ID,
        "ccd": "GOLX",
        "ligand_instance": "G/GOLX",
        "entity_id": "1",
        "retained": False,
        "exclusion_reason": "list:GOLX",
        "heavy_atom_count": 3,
        "smiles": None,
        "title": "t",
        "campaign": None,
        "campaign_basis": None,
        "domain_chain": None,
        "domain_chain_label": None,
        "uniprot_accession": None,
        "target_domain_id": None,
        "contact_residues": None,
        "contact_count": None,
        "contacts_kac_asn": None,
        "kac_asn_position": None,
        "kac_asn_basis": None,
        "skip_reason": None,
        "retrieval_date": "2026-10-31",
        "retrieved_at": "2026-10-31T00:00:00+00:00",
        "miner": "test",
    }


def _anchor_records(contact_count=9, kac_asn=True, n_gwa=1):
    gwa = dict(
        _filler_record(),
        ccd=ANCHOR_CCD,
        ligand_instance="Q/GWA",
        retained=True,
        exclusion_reason=None,
        smiles="CCO",
        domain_chain="A",
        domain_chain_label="A",
        uniprot_accession="P12346",
        target_domain_id="P12346:100-107",
        contact_residues=list(range(101, 101 + contact_count)),
        contact_count=contact_count,
        contacts_kac_asn=kac_asn,
        kac_asn_position=105 if kac_asn else None,
        kac_asn_basis="heuristic" if kac_asn else None,
        skip_reason=None,
    )
    return [_filler_record()] + [gwa] * n_gwa


def test_anchor_verification_passes_on_expected_observation():
    stats = _anchor_records(contact_count=9, kac_asn=True)
    verify_5r4z_anchor(stats, "2026-10-31")  # must not raise


@pytest.mark.parametrize(
    "contact_count, kac_asn, n_gwa, match",
    [
        (10, True, 1, "9 contacting"),
        (9, False, 1, "contacts_kac_asn"),
        (9, True, 2, "exactly one retained"),
        (9, True, 0, "exactly one retained"),
    ],
)
def test_anchor_verification_halts_on_mismatch(contact_count, kac_asn, n_gwa, match):
    with pytest.raises(AnchorMismatchError, match=match):
        verify_5r4z_anchor(_anchor_records(contact_count, kac_asn, n_gwa), "2026-10-31")


# --- ledger writer (4.2, 4.3) ----------------------------------------------


@pytest.fixture
def ledger_and_registry(tmp_path):
    ledger_path = tmp_path / "ledger.sqlite"
    registry_path = tmp_path / "compounds.sqlite"
    init_db(ledger_path)
    init_registry(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        yield ledger, registry


def test_write_structural_pose_rows(records, ledger_and_registry):
    ledger, registry = ledger_and_registry
    report = write_structural_pose_rows(
        records, ledger, registry, seed=make_seed(), run_id="run-test-001"
    )
    assert len(report.written_ids) == 2  # LGD and LGA only
    reasons = {s["ccd"]: s["reason"] for s in report.skipped}
    assert reasons["FAR"].startswith("not_ledgerable")
    assert reasons["INS"].startswith("not_ledgerable")
    assert reasons["NMP"].startswith("not_ledgerable")
    assert reasons["GOL"].startswith("excluded")
    rows = ledger.query({"evidence_type": "structural_pose"})
    assert len(rows) == 2
    lgd = next(r for r in rows if r["provenance_ref"] == "9ZZZ/LGD/A")
    assert lgd["assay_method"] == ASSAY_METHOD == "crystallographic pose"
    assert lgd["assay_observable"] == ASSAY_OBSERVABLE == "domain contacts within 4.5A"
    assert lgd["outcome"] == "active"
    assert lgd["value"] is None and lgd["units"] is None
    assert lgd["threshold_value"] is None and lgd["threshold_comparator"] is None
    assert lgd["target_domain_id"] == "P12346:100-107"
    assert lgd["measured_on"] == "P12346:100-107"
    assert lgd["target_sequence"] == "AAAAYNAA"
    assert lgd["provenance_kind"] == "pdb_id"
    assert (
        lgd["infra_note"]
        == "contacts=2 kac_asn=true campaign=xchem_fragment_screen ccd=LGD"
    )
    assert lgd["run_id"] == "run-test-001"  # agent attribution rides the run record
    compound = registry.get_compound(lgd["compound_id"])
    assert compound["parent_smiles"] == "CCO"
    alias = registry.get_aliases(lgd["compound_id"])[0]
    assert alias["source_kind"] == "pdb"
    assert alias["library_or_catalogue"] == "PDB/CCD:LGD"
    assert alias["plate"] is None and alias["well"] is None  # not in_house


def test_write_structural_pose_rows_is_idempotent(records, ledger_and_registry):
    ledger, registry = ledger_and_registry
    first = write_structural_pose_rows(
        records, ledger, registry, seed=make_seed(), run_id="run-test-001"
    )
    second = write_structural_pose_rows(
        records, ledger, registry, seed=make_seed(), run_id="run-test-002"
    )
    assert len(first.written_ids) == 2
    assert second.written_ids == []
    assert all(s["reason"] == "already_ledgered" for s in second.skipped if s["ccd"] in ("LGD", "LGA"))
    assert len(ledger.query({"evidence_type": "structural_pose"})) == 2


def _structural_correction(stored, run_id, **changes):
    replacement = {
        key: value for key, value in stored.items()
        if key not in {"id", "superseded_by", "created_at"}
    }
    replacement.update(agent="structural-curator", run_id=run_id, **changes)
    return replacement


def test_structural_replay_never_resurrects_corrected_observation(records, ledger_and_registry):
    ledger, registry = ledger_and_registry
    record = _by_ccd(records, "LGD")
    first = write_structural_pose_rows(
        [record], ledger, registry, seed=make_seed(), run_id="structure-original"
    )
    predecessor = ledger.query({"id": first.written_ids[0]})[0]
    successor_id = ledger.supersede(
        predecessor["id"],
        _structural_correction(
            predecessor, "structure-correction",
            infra_note=predecessor["infra_note"] + " curated_correction=review-1",
        ),
    )

    for _ in range(2):
        replay = write_structural_pose_rows(
            [record], ledger, registry, seed=make_seed(), run_id="structure-replay"
        )
        assert replay.written_ids == []
        assert replay.skipped[0]["reason"] == "corrected_current_present"

    current = ledger.query({"provenance_ref": "9ZZZ/LGD/A"})
    history = ledger.query({"provenance_ref": "9ZZZ/LGD/A"}, include_superseded=True)
    assert [row["id"] for row in current] == [successor_id]
    assert len(history) == 2
    assert next(row for row in history if row["id"] == predecessor["id"])["superseded_by"] == successor_id


def test_structural_replay_respects_corrected_provenance_key(records, ledger_and_registry):
    ledger, registry = ledger_and_registry
    record = _by_ccd(records, "LGD")
    first = write_structural_pose_rows(
        [record], ledger, registry, seed=make_seed(), run_id="structure-key-original"
    )
    predecessor = ledger.query({"id": first.written_ids[0]})[0]
    successor_id = ledger.supersede(
        predecessor["id"],
        _structural_correction(
            predecessor, "structure-key-correction", provenance_ref="9ZZZ/LGD/CORRECTED"
        ),
        # Set up pre-existing legacy key-correction history explicitly. The
        # orchestration conflict service never uses this escape hatch.
        allow_key_change=True,
    )

    for _ in range(2):
        replay = write_structural_pose_rows(
            [record], ledger, registry, seed=make_seed(), run_id="structure-key-replay"
        )
        assert replay.written_ids == []
        assert replay.skipped[0]["reason"] == "superseded"
    assert ledger.query({"provenance_ref": "9ZZZ/LGD/A"}) == []
    assert [row["id"] for row in ledger.query({"provenance_ref": "9ZZZ/LGD/CORRECTED"})] == [
        successor_id
    ]
    assert len(ledger.query(include_superseded=True)) == 2


def test_structural_replay_rejects_contradictory_current_content(records, ledger_and_registry):
    ledger, registry = ledger_and_registry
    record = _by_ccd(records, "LGD")
    write_structural_pose_rows(
        [record], ledger, registry, seed=make_seed(), run_id="structure-existing"
    )
    before = ledger.query(include_superseded=True)
    drifted = dict(record, contact_count=record["contact_count"] + 1)
    with pytest.raises(LedgerError, match="contradicts replay content"):
        write_structural_pose_rows(
            [drifted], ledger, registry, seed=make_seed(), run_id="structure-contradiction"
        )
    assert ledger.query(include_superseded=True) == before


def test_structural_same_run_duplicate_citation_instances_remain_idempotent(
    records, ledger_and_registry
):
    ledger, registry = ledger_and_registry
    record = _by_ccd(records, "LGD")
    duplicate_instance = dict(
        record, ligand_instance="second/LGD", contact_count=record["contact_count"] + 1
    )
    first = write_structural_pose_rows(
        [record], ledger, registry, seed=make_seed(), run_id="structure-deposited-instances"
    )
    # Canonical cached replay is deliberately per-record for chemistry failure
    # isolation, so the second deposited instance sees the first's current row.
    second = write_structural_pose_rows(
        [duplicate_instance], ledger, registry,
        seed=make_seed(), run_id="structure-deposited-instances",
    )
    assert len(first.written_ids) == 1
    assert second.written_ids == []
    assert second.skipped[0]["reason"] == "already_ledgered"
    assert len(ledger.query(include_superseded=True)) == 1


def test_write_structural_pose_rows_batch_atomic(records, ledger_and_registry):
    ledger, registry = ledger_and_registry
    lgd = _by_ccd(records, "LGD")
    lga = _by_ccd(records, "LGA")
    bad = [dict(lgd, smiles="not-a-smiles"), lga]
    from bromodomain_triage.chemistry.errors import StandardisationError

    with pytest.raises(StandardisationError):
        write_structural_pose_rows(
            bad, ledger, registry, seed=make_seed(), run_id="run-test-003"
        )
    assert ledger.query({"evidence_type": "structural_pose"}) == []


# --- dataset-level orchestration (F5/F6/F9, review round 1) --------------


@pytest.fixture
def fake_client(monkeypatch):
    """Deterministic RCSB stub: one entry from the committed fixture. The
    live 5R4Z anchor gate (normative, decision 6) is replaced with the
    fixture's own anchor record so dataset-level plumbing is testable
    offline; the anchor gate itself is tested directly below."""

    import bromodomain_triage.structures.miner as miner_mod

    monkeypatch.setattr(miner_mod, "ANCHOR_PDB_ID", "9ZZZ")
    monkeypatch.setattr(miner_mod, "ANCHOR_CCD", "LGD")
    monkeypatch.setattr(miner_mod, "ANCHOR_EXPECTED_CONTACTS", 2)
    monkeypatch.setattr(
        miner_mod, "verify_5r4z_anchor", lambda records, retrieval_date: None
    )

    class FakeClient:
        PFAM_BROMODOMAIN = "PF00439"

        def search_pfam_entries(self):
            return ["9ZZZ"]

        def download_mmcif(self, pdb_id, *, request=None):
            return read_fixture("mini_9ZZZ.cif")

        def fetch_ccd_smiles(self, comp_id, *, request=None):
            return "CCO"

        def search_exact_structure(self, smiles, *, request=None):
            return []

    return FakeClient()


def test_dataset_run_records_per_entry_failure_not_abort(tmp_path, fake_client):
    """A StoreValidationError-class engine failure on one entry is recorded
    per-entry; the run no longer aborts (review round 1, F5)."""

    class BrokenClient(fake_client.__class__):
        def download_mmcif(self, pdb_id, *, request=None):
            if pdb_id == "8XXX":
                raise StoreValidationError("forced engine blow-up")
            return super().download_mmcif(pdb_id, request=request)

    report = mine_pf00439_dataset(
        store_path=tmp_path / "store.jsonl",
        work_dir=tmp_path / "work",
        seed=make_seed(),
        client=BrokenClient(),
        concurrency=1,
        entry_ids=["8XXX", "9ZZZ"],
    )
    assert report.failed_entries and "forced engine blow-up" in report.failed_entries["8XXX"]
    assert report.mined_entries == 1  # the healthy entry still compiles


def test_dataset_run_resumes_only_current_rule_fingerprint(tmp_path, fake_client):
    """Decision 9 / F6: shards mined under an OLD rule fingerprint are
    re-mined silently on the next refresh, not silently reused."""
    work = tmp_path / "work"
    store = tmp_path / "store.jsonl"

    first = mine_pf00439_dataset(
        store_path=store,
        work_dir=work,
        seed=make_seed(),
        client=fake_client,
        concurrency=1,
        entry_ids=["9ZZZ"],
    )
    assert first.mined_entries == 1 and first.resumed_entries == 0

    second = mine_pf00439_dataset(
        store_path=store,
        work_dir=work,
        seed=make_seed(),
        client=fake_client,
        concurrency=1,
        entry_ids=["9ZZZ"],
    )
    assert second.resumed_entries == 1  # current fingerprint: resumed

    # Corrupt the stored fingerprint: the shard must NOT resume.
    shard = work / "shards" / "9ZZZ.jsonl"
    lines = shard.read_text(encoding="utf-8").splitlines()
    import json as _json

    stale = [
        _json.dumps({**_json.loads(line), "miner": "stale rules 0xDEADBEEF"})
        for line in lines
        if line.strip()
    ]
    shard.write_text("\n".join(stale) + "\n", encoding="utf-8")

    third = mine_pf00439_dataset(
        store_path=store,
        work_dir=work,
        seed=make_seed(),
        client=fake_client,
        concurrency=1,
        entry_ids=["9ZZZ"],
    )
    # Stale fingerprint: the entry RE-MINES instead of resuming (F6).
    assert third.resumed_entries == 0 and third.mined_entries == 1
    assert "9ZZZ" not in third.failed_entries
    # The shard now carries the current fingerprint again.
    assert _json.loads(shard.read_text(encoding="utf-8").splitlines()[0])[
        "miner"
    ] != "stale rules 0xDEADBEEF"


def test_dataset_report_skip_reason_census(tmp_path, fake_client):
    """The mining report aggregates skip_reason (review round 1, F9)."""
    records_shard_dir = tmp_path / "work2"
    shard_dir = records_shard_dir / "shards"
    shard_dir.mkdir(parents=True)
    import json as _json

    entry_records = mine_entry(
        "9ZZZ",
        seed=make_seed(),
        fetch_mmcif=lambda pdb_id: read_fixture("mini_9ZZZ.cif"),
        fetch_ccd_smiles=lambda comp_id: "CCO",
        retrieval_date="2026-10-31",
        retrieved_at="2026-10-31T00:00:00+00:00",
    )
    (shard_dir / "9ZZZ.jsonl").write_text(
        "".join(_json.dumps(r, sort_keys=True) + "\n" for r in entry_records),
        encoding="utf-8",
    )
    report = mine_pf00439_dataset(
        store_path=tmp_path / "store.jsonl",
        work_dir=records_shard_dir,
        seed=make_seed(),
        client=fake_client,
        concurrency=1,
        entry_ids=["9ZZZ"],
    )
    assert report.skip_reasons  # census non-empty
    assert report.skip_reasons.get("unseeded_uniprot") == 1
    assert report.skip_reasons.get("insertion_coded_chain") == 1
    assert report.skip_reasons.get("no_uniprot_mapping") == 1


def test_stale_shard_with_failed_remine_never_compiles(tmp_path, fake_client):
    """F6/H1 invariant (review round 3, H1): a shard left over from OLD
    rules whose re-mine FAILS must not contribute its stale records to
    the committed store — the compile loop refuses the shard and the
    entry is named in failed_entries."""

    class Flaky8XXX(fake_client.__class__):
        def download_mmcif(self, pdb_id, *, request=None):
            if pdb_id == "8XXX":
                raise RcsbError("transient fetch failure")
            return super().download_mmcif(pdb_id, request=request)

    work = tmp_path / "work"
    shard_dir = work / "shards"
    shard_dir.mkdir(parents=True)

    # A stale shard: valid-shaped records (so they WOULD compile without
    # the guard) carrying an old-rule miner token.
    import json as _json

    real_records = mine_entry(
        "9ZZZ",
        seed=make_seed(),
        fetch_mmcif=lambda pdb_id: read_fixture("mini_9ZZZ.cif"),
        fetch_ccd_smiles=lambda comp_id: "CCO",
        retrieval_date="2026-10-31",
        retrieved_at="2026-10-31T00:00:00+00:00",
    )
    stale = [
        {
            **_json.loads(_json.dumps(rec)),
            "pdb_id": "8XXX",
            "miner": "bromodomain_triage.structures.miner v1 (stale rules)",
        }
        for rec in real_records
    ]
    (shard_dir / "8XXX.jsonl").write_text(
        "".join(_json.dumps(r, sort_keys=True) + "\n" for r in stale),
        encoding="utf-8",
    )

    store = tmp_path / "store.jsonl"
    report = mine_pf00439_dataset(
        store_path=store,
        work_dir=work,
        seed=make_seed(),
        client=Flaky8XXX(),
        concurrency=1,
        entry_ids=["8XXX", "9ZZZ"],
    )
    # Named in failed_entries with BOTH messages recorded (DS-A/DS-B):
    # the re-mine failure AND the guard's own compile-exclusion text —
    # the two failure modes are distinguishable in the report artefact.
    assert "transient fetch failure" in report.failed_entries["8XXX"]
    assert "stale miner rules" in report.failed_entries["8XXX"]
    # …and ABSENT from the compiled store — no old-rule records survive.
    from bromodomain_triage.structures.store import read_records

    compiled = read_records(store)
    assert compiled, "9ZZZ records must have compiled"
    assert all(r["pdb_id"] != "8XXX" for r in compiled)
