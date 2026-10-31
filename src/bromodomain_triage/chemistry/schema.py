"""SQLite schema and migration runner for the compound registry.

Mirrors the evidence ledger's SQLite discipline (design decision #7):
standard-library ``sqlite3`` only, WAL journal, foreign keys on, an
explicit :func:`init_db` entry point that is idempotent, migrations
recorded in ``schema_migrations`` and applied atomically with their
bookkeeping row. Unlike the ledger, this package is allowed to import
RDKit (project substrate), so compound identity is computed here rather
than only format-checked.

Tables (migration 0001, tasks.md §3.1):

- ``compound`` — one row per standardised parent: ``compound_id`` (InChIKey
  PK), parent SMILES, average molecular weight (Da), and the
  assigned/unassigned stereocentre counts before and after
  standardisation.
- ``alias`` — append-only provenance: every submitted source form is
  retained with source kind, library/catalogue, and plate/well for
  in-house compounds. ``source_form`` is UNIQUE so re-submission is
  idempotent.
- ``alert`` — advisory structural-alert flags per compound, naming the
  catalogue and the matched filter. There is deliberately no deletion or
  exclusion path anywhere in this package (decision #5).
"""

from __future__ import annotations

import sqlite3
from datetime import datetime, timezone
from pathlib import Path

SCHEMA_VERSION = 1

#: Default on-disk location (configurable; the ``.gitignore`` rule
#: ``data/*.sqlite*`` already covers it and its WAL sidecars).
DEFAULT_REGISTRY_PATH = Path("data/compounds.sqlite")

#: Allowed values for ``alias.source_kind``.
SOURCE_KINDS = ("in_house", "vendor", "pdb", "literature", "other")


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat()


_MIGRATION_0001 = """
CREATE TABLE compound (
    compound_id TEXT PRIMARY KEY,
    parent_smiles TEXT NOT NULL,
    mol_weight REAL NOT NULL,
    stereo_assigned_before INTEGER NOT NULL,
    stereo_unassigned_before INTEGER NOT NULL,
    stereo_assigned_after INTEGER NOT NULL,
    stereo_unassigned_after INTEGER NOT NULL,
    registered_at TEXT NOT NULL
);

CREATE TABLE alias (
    id TEXT PRIMARY KEY,
    compound_id TEXT NOT NULL REFERENCES compound (compound_id),
    source_form TEXT NOT NULL UNIQUE,
    source_kind TEXT NOT NULL CHECK (source_kind IN (
        'in_house', 'vendor', 'pdb', 'literature', 'other'
    )),
    library_or_catalogue TEXT NOT NULL,
    plate TEXT,
    well TEXT,
    note TEXT,
    registered_at TEXT NOT NULL
);

CREATE INDEX idx_alias_compound ON alias (compound_id);

CREATE TABLE alert (
    compound_id TEXT NOT NULL REFERENCES compound (compound_id),
    catalogue TEXT NOT NULL,
    filter_name TEXT NOT NULL,
    PRIMARY KEY (compound_id, catalogue, filter_name)
);
"""

#: Ordered ``(version, sql)`` migrations, each applied at most once.
MIGRATIONS: tuple[tuple[int, str], ...] = ((1, _MIGRATION_0001),)


def connect(path: str | Path) -> sqlite3.Connection:
    """Open (creating if needed) the registry file in WAL mode with FKs on.

    Same contract as the ledger's ``connect``: an unreadable or non-SQLite
    file surfaces as ``sqlite3.Error`` with the half-open handle closed
    first; the registry constructor turns that into a
    :class:`~.errors.ChemistryError`.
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


def init_db(path: str | Path = DEFAULT_REGISTRY_PATH) -> None:
    """Create the registry file (WAL mode) and apply pending migrations.

    Explicit init/migration entry point, idempotent, each migration
    applied atomically with its ``schema_migrations`` record — the same
    discipline as the ledger's ``init_db``.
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
        for version, sql in MIGRATIONS:
            if version in applied:
                continue
            script = (
                "BEGIN IMMEDIATE;\n"
                + sql
                + f"\nINSERT INTO schema_migrations (version, applied_at)"
                f" VALUES ({int(version)}, '{_utcnow()}');\n"
                "COMMIT;"
            )
            conn.executescript(script)
    finally:
        conn.close()
