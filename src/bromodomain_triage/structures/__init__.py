"""Structure evidence mining — PDB complex evidence for bromodomain ligands.

Implements the ``structure-evidence-mining`` capability
(``openspec/changes/add-structure-evidence-mining``): PF00439-scoped PDB
retrieval, per-ligand exclusion with recorded reasons, 4.5 Å pocket
contacts mapped to UniProt numbering, conserved KAc-asparagine detection,
fragment-campaign identity, the committed mined store + exact-lookup
cache, the ledger writer for ``structural_pose`` evidence, and the
online miner/refresh entry points — whose network access lives only in
:mod:`.rcsb` and is reached only through :func:`mine_pf00439_dataset` and
:func:`refresh_exact_lookup` (never the offline check).

Everything here is PUBLIC reference data on the inbound side; the single
outbound path for OUR compounds (exact lookup) routes through the ingest
capability's egress guard with an explicit ``allow_external_egress`` flag
(project default-deny convention, design decision 8).
"""

from bromodomain_triage.structures.errors import (
    AnchorMismatchError,
    EgressGuardError,
    RcsbError,
    RcsbNotFoundError,
    StoreValidationError,
    StructureMiningError,
)
from bromodomain_triage.structures.exclusions import (
    ADDITIVE_LIST_VERSION,
    HEAVY_ATOM_FLOOR,
    exclusion_reason,
)
from bromodomain_triage.structures.kac_asn import (
    KAC_ASN_BASIS_AMBIGUOUS,
    KAC_ASN_BASIS_HEURISTIC,
    KAC_ASN_BASIS_UNDETECTED,
    KAC_ASN_TOLERANCE,
    KAC_ASN_WINDOW,
    locate_kac_asn,
)
from bromodomain_triage.structures.ledger_writer import (
    LedgerWriteReport,
    write_structural_pose_rows,
)
from bromodomain_triage.structures.lookup import (
    read_exact_lookup,
    refresh_exact_lookup,
)
from bromodomain_triage.structures.miner import (
    ANCHOR_CCD,
    ANCHOR_PDB_ID,
    MiningReport,
    mine_entry,
    mine_pf00439_dataset,
    verify_5r4z_anchor,
)
from bromodomain_triage.structures.mmcif import (
    CONTACT_CUTOFF_A,
    MmcifParseError,
    compute_chain_contacts,
    parse_mmcif,
)
from bromodomain_triage.structures.store import (
    CACHE_SCHEMA_VERSION,
    DEFAULT_CACHE_PATH,
    DEFAULT_STORE_PATH,
    STORE_SCHEMA_VERSION,
    compile_store,
    load_cache,
    read_records,
    update_cache,
    validate_lookup,
    validate_record,
    validate_records,
    write_cache,
)

__all__ = [
    "ADDITIVE_LIST_VERSION",
    "ANCHOR_CCD",
    "ANCHOR_PDB_ID",
    "AnchorMismatchError",
    "CACHE_SCHEMA_VERSION",
    "CONTACT_CUTOFF_A",
    "DEFAULT_CACHE_PATH",
    "DEFAULT_STORE_PATH",
    "EgressGuardError",
    "HEAVY_ATOM_FLOOR",
    "KAC_ASN_BASIS_AMBIGUOUS",
    "KAC_ASN_BASIS_HEURISTIC",
    "KAC_ASN_BASIS_UNDETECTED",
    "KAC_ASN_TOLERANCE",
    "KAC_ASN_WINDOW",
    "LedgerWriteReport",
    "MiningReport",
    "MmcifParseError",
    "RcsbError",
    "RcsbNotFoundError",
    "STORE_SCHEMA_VERSION",
    "StoreValidationError",
    "StructureMiningError",
    "compile_store",
    "compute_chain_contacts",
    "exclusion_reason",
    "load_cache",
    "locate_kac_asn",
    "mine_entry",
    "mine_pf00439_dataset",
    "parse_mmcif",
    "read_exact_lookup",
    "read_records",
    "refresh_exact_lookup",
    "update_cache",
    "validate_lookup",
    "validate_record",
    "validate_records",
    "verify_5r4z_anchor",
    "write_cache",
    "write_structural_pose_rows",
]
