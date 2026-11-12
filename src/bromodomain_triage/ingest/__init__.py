"""In-house screen ingest — batch ingest of complete in-house NMR screens.

Populates the append-only evidence ledger with the workflow's primary
internal evidence: the complete screened library, hits and non-hits
alike, each row carrying the weighted CSP (ppm) with the cutoff in
force, the experiment type, mixture membership, and pre- /
post-deconvolution status. Mixture semantics follow the spec: a
pre-deconvolution above-cutoff mixture yields one ``inconclusive`` row
per member sharing a mixture_id (never active); deconvoluted members
resolve active/inactive by the cutoff. TSA reads record the ΔTm (°C)
with the batch's optional hit-call cutoff (inconclusive when none is
in force). KD follow-ups are stored with
their uncertainty and ligand efficiency is computed at ingest
(|dG|/HA at 298.15 K). Every ingested compound is confidential by
provenance and protected by :func:`assert_egress_allowed`.

Usage::

    from bromodomain_triage.ingest import load_screen_csv, ingest_screen

    batch = load_screen_csv(
        "campaign.csv",
        batch_id="DSI-2026-01", target="Q5A4W8:383-494",
        cutoff_ppm=0.10, screened_at="2026-01-20",
    )
    with Ledger("data/ledger.sqlite") as ledger, \\
            CompoundRegistry("data/compounds.sqlite") as registry:
        report = ingest_screen(batch, ledger, registry)
"""

from .affinity import (
    LE_BASIS_TOKEN,
    LE_TEMPERATURE_K,
    LE_UNITS,
    R_KCAL_PER_MOL_K,
    delta_g_kcal_per_mol,
    ligand_efficiency,
)
from .confidential import assert_egress_allowed, is_confidential
from .errors import (
    BatchAlreadyIngestedError,
    EgressRefused,
    IngestError,
    ScreenRowError,
    ScreenValidationError,
)
from .ingest import (
    AGENT,
    EVIDENCE_TYPE,
    OBSERVABLE_CSP,
    OBSERVABLE_DTM,
    OBSERVABLE_KD,
    OBSERVABLE_LE,
    PROVENANCE_KIND,
    IngestReport,
    PreparedScreenBatch,
    ingest_screen,
    prepare_screen_batch,
    publish_screen_batch,
    run_id_for_batch,
)
from .model import DECONVOLUTION_STATUSES, ScreenBatch, ScreenObservation
from .tabular import load_screen_csv, parse_plate_well

__all__ = [
    "AGENT",
    "BatchAlreadyIngestedError",
    "DECONVOLUTION_STATUSES",
    "EVIDENCE_TYPE",
    "EgressRefused",
    "IngestError",
    "IngestReport",
    "LE_BASIS_TOKEN",
    "LE_TEMPERATURE_K",
    "LE_UNITS",
    "OBSERVABLE_CSP",
    "OBSERVABLE_DTM",
    "OBSERVABLE_KD",
    "OBSERVABLE_LE",
    "PROVENANCE_KIND",
    "PreparedScreenBatch",
    "R_KCAL_PER_MOL_K",
    "ScreenBatch",
    "ScreenObservation",
    "ScreenRowError",
    "ScreenValidationError",
    "assert_egress_allowed",
    "delta_g_kcal_per_mol",
    "ingest_screen",
    "is_confidential",
    "ligand_efficiency",
    "load_screen_csv",
    "parse_plate_well",
    "prepare_screen_batch",
    "publish_screen_batch",
    "run_id_for_batch",
]
