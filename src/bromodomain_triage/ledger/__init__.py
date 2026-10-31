"""Append-only evidence ledger — the only inter-agent channel of the workflow.

One row per (compound, target domain, assay, outcome) assertion;
measurements and inferences are distinct record types and are never pooled.
See ``openspec/project.md`` and the ``add-evidence-ledger`` design spec for
the contract. Usage::

    from bromodomain_triage.ledger import Ledger, init_db

    init_db("data/ledger.sqlite")          # explicit init/migration
    with Ledger("data/ledger.sqlite") as ledger:
        ids = ledger.append([row, ...])
        rows = ledger.query({"compound_id": "..."})
        new_id = ledger.supersede(old_id, corrected_row)

This package must never depend on RDKit (design decision #1); compound
identity is the InChIKey string, checked by fixed format only.
"""

from .errors import LedgerError, LedgerValidationError
from .schema import (
    DEFAULT_LEDGER_PATH,
    EVIDENCE_TYPES,
    OUTCOMES,
    PROVENANCE_KINDS,
    SCHEMA_VERSION,
    THRESHOLD_COMPARATORS,
    init_db,
)
from .store import Ledger
from .validation import validate_row

__all__ = [
    "DEFAULT_LEDGER_PATH",
    "EVIDENCE_TYPES",
    "Ledger",
    "LedgerError",
    "LedgerValidationError",
    "OUTCOMES",
    "PROVENANCE_KINDS",
    "SCHEMA_VERSION",
    "THRESHOLD_COMPARATORS",
    "init_db",
    "validate_row",
]
