"""Bioactivity database mining — public bioactivity evidence for the
curated bromodomain targets.

Implements the ``bioactivity-db-mining`` capability
(``openspec/changes/add-bioactivity-db-mining``): target-scoped,
organism-aware retrieval of ChEMBL, PubChem and BindingDB activity
records (acts and INACTIVES alike — design decision 6), pure pActivity
normalisation with audited rejections (decision 5), three committed
text-only per-source stores (decision 2), the ledger writer for
``direct_measurement`` evidence (decision 4), and
:func:`mine_bioactivity_dbs` — the ONLY online entry point, reached
only through the explicit mining run (never the offline check).
Everything here is PUBLIC reference data on the inbound side; queries
are keyed by UniProt accession/source identifiers only, so no
(confidential) compound structure is ever transmitted (decision 8).
"""

from bromodomain_triage.bioactivity.errors import (
    AnchorMismatchError,
    BioactivityMiningError,
    SourceError,
    SourceNotFoundError,
    StoreValidationError,
)
from bromodomain_triage.bioactivity.ledger_writer import (
    AGENT,
    LedgerSession,
    LedgerWriteReport,
    write_bioactivity_rows,
)
from bromodomain_triage.bioactivity.miner import (
    MINER_AGENT,
    MINER_RULE_FINGERPRINT,
    BioactivityCandidateBatch,
    disambiguate_cross_shard_records,
    mine_bioactivity_dbs,
    retrieve_bioactivity_candidates,
)
from bromodomain_triage.bioactivity.pactivity import (
    DEFAULT_CALL_COMPARATOR,
    DEFAULT_CALL_THRESHOLD,
    PACTIVITY_RULES_VERSION,
    normalise_pactivity,
    outcome_call,
)
from bromodomain_triage.bioactivity.store import (
    DEFAULT_STORE_DIR,
    LICENCES,
    STORE_SCHEMA_VERSION,
    compile_store,
    read_records,
    validate_records,
)

__all__ = [
    "AGENT",
    "AnchorMismatchError",
    "BioactivityCandidateBatch",
    "BioactivityMiningError",
    "DEFAULT_CALL_COMPARATOR",
    "DEFAULT_CALL_THRESHOLD",
    "DEFAULT_STORE_DIR",
    "LICENCES",
    "LedgerSession",
    "LedgerWriteReport",
    "MINER_AGENT",
    "MINER_RULE_FINGERPRINT",
    "PACTIVITY_RULES_VERSION",
    "STORE_SCHEMA_VERSION",
    "SourceError",
    "SourceNotFoundError",
    "StoreValidationError",
    "compile_store",
    "disambiguate_cross_shard_records",
    "mine_bioactivity_dbs",
    "normalise_pactivity",
    "outcome_call",
    "read_records",
    "retrieve_bioactivity_candidates",
    "validate_records",
    "write_bioactivity_rows",
]
