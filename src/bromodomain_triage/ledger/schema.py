"""SQLite schema definition and migration runner for the evidence ledger.

Implements the "Data model" section of design.md: ``run`` and
``evidence_row`` tables, the controlled vocabularies (``outcome``,
``evidence_type``, plus the provenance and threshold vocabularies used by
validation), NOT NULL constraints, and indexes. SQLite via the Python
standard library ``sqlite3`` only — the ledger has no third-party
dependencies and no RDKit import (design decision #1).
"""

from __future__ import annotations

import sqlite3
from datetime import datetime, timezone
from pathlib import Path

SCHEMA_VERSION = 2

#: Default on-disk location for the ledger (path is configurable; design.md).
DEFAULT_LEDGER_PATH = Path("data/ledger.sqlite")

# --- Controlled vocabularies (spec.md: "Canonical evidence row") -----------

#: Allowed values for ``outcome``.
OUTCOMES = ("active", "inactive", "inconclusive")

#: Allowed values for ``evidence_type``; measurements and inferences are
#: distinct record types and are never pooled (project conventions).
EVIDENCE_TYPES = (
    "direct_measurement",
    "library_implied_inactive",
    "structural_pose",
    "inferred_by_homology",
)

#: Allowed values for ``provenance_kind`` (DOI, PDB ID, ChEMBL activity ID,
#: internal plate and well, PubChem assay ID, or BindingDB identifier).
#: ``pubchem_aid``/``bindingdb_id`` were widened in by migration 0002
#: (add-bioactivity-db-mining, evidence-ledger MODIFIED requirement).
PROVENANCE_KINDS = (
    "doi",
    "pdb_id",
    "chembl_activity_id",
    "internal_plate_well",
    "pubchem_aid",
    "bindingdb_id",
)

#: Allowed comparators for ``threshold_comparator`` — the threshold in force
#: at the time of the call (spec: "Continuous observables are preserved").
THRESHOLD_COMPARATORS = (">=", ">", "<=", "<", "==")


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat()


_MIGRATION_0001 = """
CREATE TABLE run (
    id TEXT PRIMARY KEY,
    agent TEXT NOT NULL,
    started_at TEXT NOT NULL,
    config_hash TEXT,
    code_version TEXT
);

CREATE TABLE evidence_row (
    id TEXT PRIMARY KEY,
    run_id TEXT NOT NULL REFERENCES run (id),
    compound_id TEXT NOT NULL,
    target_domain_id TEXT NOT NULL,
    target_sequence TEXT NOT NULL,
    assay_method TEXT NOT NULL,
    assay_observable TEXT NOT NULL,
    outcome TEXT NOT NULL CHECK (outcome IN ('active', 'inactive', 'inconclusive')),
    value REAL,
    units TEXT,
    threshold_value REAL,
    threshold_comparator TEXT,
    measured_on TEXT NOT NULL,
    transfer_distance TEXT,
    evidence_type TEXT NOT NULL CHECK (evidence_type IN (
        'direct_measurement',
        'library_implied_inactive',
        'structural_pose',
        'inferred_by_homology'
    )),
    confidence_reason TEXT NOT NULL,
    confidence_value REAL,
    provenance_kind TEXT NOT NULL CHECK (provenance_kind IN (
        'doi', 'pdb_id', 'chembl_activity_id', 'internal_plate_well'
    )),
    provenance_ref TEXT NOT NULL,
    infra_note TEXT,
    superseded_by TEXT REFERENCES evidence_row (id),
    created_at TEXT NOT NULL
);

CREATE INDEX idx_evidence_compound_domain ON evidence_row (compound_id, target_domain_id);
CREATE INDEX idx_evidence_type ON evidence_row (evidence_type);
CREATE INDEX idx_evidence_superseded_by ON evidence_row (superseded_by);
"""

_MIGRATION_0002 = """
-- Widen the provenance_kind CHECK to admit 'pubchem_aid' and
-- 'bindingdb_id' (add-bioactivity-db-mining, decision 7 / evidence-ledger
-- MODIFIED requirement "Provenance is mandatory"). SQLite cannot ALTER a
-- CHECK constraint, so the table is rebuilt identically apart from the
-- widened constraint and all existing rows are carried over verbatim.
-- The rebuild runs with PRAGMA foreign_keys OFF (applied by init_db
-- OUTSIDE the transaction) because evidence_row.superseded_by is
-- self-referential; enforcement is re-enabled right after.
CREATE TABLE evidence_row_v2 (
    id TEXT PRIMARY KEY,
    run_id TEXT NOT NULL REFERENCES run (id),
    compound_id TEXT NOT NULL,
    target_domain_id TEXT NOT NULL,
    target_sequence TEXT NOT NULL,
    assay_method TEXT NOT NULL,
    assay_observable TEXT NOT NULL,
    outcome TEXT NOT NULL CHECK (outcome IN ('active', 'inactive', 'inconclusive')),
    value REAL,
    units TEXT,
    threshold_value REAL,
    threshold_comparator TEXT,
    measured_on TEXT NOT NULL,
    transfer_distance TEXT,
    evidence_type TEXT NOT NULL CHECK (evidence_type IN (
        'direct_measurement',
        'library_implied_inactive',
        'structural_pose',
        'inferred_by_homology'
    )),
    confidence_reason TEXT NOT NULL,
    confidence_value REAL,
    provenance_kind TEXT NOT NULL CHECK (provenance_kind IN (
        'doi', 'pdb_id', 'chembl_activity_id', 'internal_plate_well',
        'pubchem_aid', 'bindingdb_id'
    )),
    provenance_ref TEXT NOT NULL,
    infra_note TEXT,
    superseded_by TEXT REFERENCES evidence_row_v2 (id),
    created_at TEXT NOT NULL
);

INSERT INTO evidence_row_v2 SELECT * FROM evidence_row;
DROP TABLE evidence_row;
ALTER TABLE evidence_row_v2 RENAME TO evidence_row;

CREATE INDEX idx_evidence_compound_domain ON evidence_row (compound_id, target_domain_id);
CREATE INDEX idx_evidence_type ON evidence_row (evidence_type);
CREATE INDEX idx_evidence_superseded_by ON evidence_row (superseded_by);
"""

#: Ordered ``(version, sql)`` migrations. Each is applied at most once and
#: recorded in ``schema_migrations``.
MIGRATIONS: tuple[tuple[int, str], ...] = (
    (1, _MIGRATION_0001),
    (2, _MIGRATION_0002),
)


def connect(path: str | Path) -> sqlite3.Connection:
    """Open (creating if needed) the ledger file in WAL mode with FK enforcement.

    If the file exists but is not a valid SQLite database the PRAGMA raises
    ``sqlite3.Error``; the half-open connection is closed again before the
    error propagates so no handle leaks (the ``Ledger`` constructor turns
    this into a ``LedgerError``).
    """
    conn = sqlite3.connect(str(path))
    conn.row_factory = sqlite3.Row
    try:
        conn.execute("PRAGMA journal_mode = WAL")
        conn.execute("PRAGMA foreign_keys = ON")
    except sqlite3.Error:
        conn.close()
        raise
    return conn


def init_db(path: str | Path = DEFAULT_LEDGER_PATH) -> None:
    """Create the ledger file (WAL mode) and apply pending schema migrations.

    This is the explicit init/migration entry point required by design.md.
    It is idempotent: applied migration versions are recorded in the
    ``schema_migrations`` table and are never re-applied. Each migration is
    applied atomically together with its ``schema_migrations`` record.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    conn = connect(path)
    try:
        conn.execute(
            "CREATE TABLE IF NOT EXISTS schema_migrations ("
            " version INTEGER PRIMARY KEY,"
            " applied_at TEXT NOT NULL"
            ")"
        )
        applied = {
            row[0] for row in conn.execute("SELECT version FROM schema_migrations")
        }
        # Table-rebuild migrations (self-referential FK rebuild, 0002)
        # require foreign_keys OFF *during* the rebuild and re-enabled
        # immediately after — the pragma only takes effect OUTSIDE a
        # transaction, so it is toggled around each migration script
        # (each of which stays atomic: BEGIN IMMEDIATE … COMMIT).
        conn.execute("PRAGMA foreign_keys = OFF")
        try:
            for version, sql in MIGRATIONS:
                if version in applied:
                    continue
                # Wrap DDL + bookkeeping row in one explicit transaction so a
                # failed migration never leaves the file half-migrated.
                script = (
                    "BEGIN IMMEDIATE;\n"
                    + sql
                    + f"\nINSERT INTO schema_migrations (version, applied_at)"
                    f" VALUES ({int(version)}, '{_utcnow()}');\n"
                    "COMMIT;"
                )
                conn.executescript(script)
        finally:
            conn.execute("PRAGMA foreign_keys = ON")
    finally:
        conn.close()
