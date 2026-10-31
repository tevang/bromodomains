"""Tests for ledger schema creation and migrations (tasks 1.1–1.3)."""

import sqlite3
from pathlib import Path

import pytest

import bromodomain_triage.ledger as ledger_pkg
from bromodomain_triage.ledger import SCHEMA_VERSION, Ledger, LedgerError, init_db


def _table_info(db_path: Path, table: str) -> dict[str, tuple]:
    conn = sqlite3.connect(db_path)
    try:
        rows = conn.execute(f"PRAGMA table_info({table})").fetchall()
    finally:
        conn.close()
    # cid, name, type, notnull, default, pk
    return {row[1]: row for row in rows}


def test_init_db_creates_expected_tables_columns_and_indexes(tmp_path):
    db_path = tmp_path / "ledger.sqlite"
    init_db(db_path)

    conn = sqlite3.connect(db_path)
    try:
        tables = {
            row[0]
            for row in conn.execute(
                "SELECT name FROM sqlite_master WHERE type = 'table'"
            )
        }
        assert {"schema_migrations", "run", "evidence_row"} <= tables

        indexes = {
            row[0]
            for row in conn.execute(
                "SELECT name FROM sqlite_master"
                " WHERE type = 'index' AND tbl_name = 'evidence_row'"
            )
        }
        assert {
            "idx_evidence_compound_domain",
            "idx_evidence_type",
            "idx_evidence_superseded_by",
        } <= indexes

        compound_index_cols = [
            row[2]
            for row in conn.execute(
                "PRAGMA index_info('idx_evidence_compound_domain')"
            )
        ]
        assert compound_index_cols == ["compound_id", "target_domain_id"]

        journal_mode = conn.execute("PRAGMA journal_mode").fetchone()[0]
        assert journal_mode == "wal"
    finally:
        conn.close()

    run_cols = _table_info(db_path, "run")
    assert set(run_cols) == {"id", "agent", "started_at", "config_hash", "code_version"}
    assert run_cols["id"][5] == 1  # primary key
    assert run_cols["agent"][3] == 1  # NOT NULL
    assert run_cols["started_at"][3] == 1  # NOT NULL

    row_cols = _table_info(db_path, "evidence_row")
    assert set(row_cols) == {
        "id",
        "run_id",
        "compound_id",
        "target_domain_id",
        "target_sequence",
        "assay_method",
        "assay_observable",
        "outcome",
        "value",
        "units",
        "threshold_value",
        "threshold_comparator",
        "measured_on",
        "transfer_distance",
        "evidence_type",
        "confidence_reason",
        "confidence_value",
        "provenance_kind",
        "provenance_ref",
        "infra_note",
        "superseded_by",
        "created_at",
    }
    assert row_cols["id"][5] == 1  # primary key
    for col in (
        "run_id",
        "compound_id",
        "target_domain_id",
        "target_sequence",
        "assay_method",
        "assay_observable",
        "outcome",
        "measured_on",
        "evidence_type",
        "confidence_reason",
        "provenance_kind",
        "provenance_ref",
        "created_at",
    ):
        assert row_cols[col][3] == 1, f"{col} must be NOT NULL"
    for col in (
        "value",
        "units",
        "threshold_value",
        "threshold_comparator",
        "transfer_distance",
        "confidence_value",
        "infra_note",
        "superseded_by",
    ):
        assert row_cols[col][3] == 0, f"{col} must be nullable"


def test_init_db_is_idempotent(tmp_path):
    db_path = tmp_path / "ledger.sqlite"
    init_db(db_path)
    init_db(db_path)  # second call must neither fail nor re-apply migrations

    conn = sqlite3.connect(db_path)
    try:
        versions = [
            row[0] for row in conn.execute("SELECT version FROM schema_migrations")
        ]
    finally:
        conn.close()
    assert versions == [SCHEMA_VERSION]


def test_ledger_rejects_uninitialized_or_missing_file(tmp_path):
    missing = tmp_path / "does-not-exist" / "ledger.sqlite"
    with pytest.raises(LedgerError, match="init_db"):
        Ledger(missing)
    assert not missing.exists()  # opening must not create the file as a side effect

    empty = tmp_path / "empty.sqlite"
    empty.touch()
    with pytest.raises(LedgerError, match="init_db"):
        Ledger(empty)


def test_ledger_rejects_corrupt_or_unreadable_file(tmp_path):
    """A path that exists but is not a valid SQLite database must surface
    as LedgerError (the constructor's documented contract), never a raw
    sqlite3 error."""
    corrupt = tmp_path / "corrupt.sqlite"
    corrupt.write_bytes(b"this is not a sqlite database at all")
    with pytest.raises(LedgerError, match="not a valid SQLite database"):
        Ledger(corrupt)

    directory = tmp_path / "a-directory"
    directory.mkdir()
    with pytest.raises(LedgerError, match="not a valid SQLite database"):
        Ledger(directory)


def test_ledger_package_has_no_rdkit_dependency():
    """Design decision #1: the ledger must not require RDKit."""
    import re

    import_re = re.compile(r"^\s*(?:import|from)\s+rdkit\b")
    pkg_dir = Path(ledger_pkg.__file__).parent
    sources = {f.name: f.read_text(encoding="utf-8") for f in pkg_dir.glob("*.py")}
    assert sources, "expected ledger package sources"
    for name, text in sources.items():
        for lineno, line in enumerate(text.splitlines(), start=1):
            assert not import_re.match(line), f"rdkit import in {name}:{lineno}"
