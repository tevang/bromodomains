"""Error types for the in-house screen ingest capability.

The taxonomy mirrors the sibling packages: one base error
(:class:`IngestError`) and specific subclasses for each fail-loudly
contract in the spec — malformed tabular rows
(:class:`ScreenRowError`, naming plate/well), batch-level validation
(:class:`ScreenValidationError`), re-ingestion of an already-ingested
batch (:class:`BatchAlreadyIngestedError`), and refusal to transmit a
confidential compound externally (:class:`EgressRefused`).
"""

from __future__ import annotations


class IngestError(Exception):
    """Base error for the in-house screen ingest capability."""


class ScreenValidationError(IngestError, ValueError):
    """Batch-level validation failure ( malformed metadata, missing
    columns, or an observation with no continuous observable)."""


class ScreenRowError(ScreenValidationError):
    """One tabular row failed validation; the message names plate/well."""


class BatchAlreadyIngestedError(IngestError):
    """The batch id (hence its deterministic run id) is already present in
    the ledger; re-running the same batch is refused so a campaign is
    never double-populated (design decision 6). Correcting a bad ingest
    is done with supersession rows, not re-ingest.
    """

    def __init__(self, batch_id: str, run_id: str) -> None:
        self.batch_id = batch_id
        self.run_id = run_id
        super().__init__(
            f"batch {batch_id!r} is already ingested (ledger holds rows for"
            f" run {run_id!r}); the ledger is append-only — correct the"
            " existing rows via supersession, do not re-ingest"
        )


class EgressRefused(IngestError):
    """Refusal to transmit a confidential compound to an external service.

    Carries the resolved ``compound_id`` (the standardised parent's
    InChIKey) so the refusal always identifies the confidential compound
    (spec: "refused with an error identifying the confidential compound").
    """

    def __init__(self, compound_id: str) -> None:
        self.compound_id = compound_id
        super().__init__(
            f"compound {compound_id} is confidential (in-house provenance"
            " in the compound registry); transmission to an external"
            " service is refused — re-run with allow_external_egress=True"
            " only for an approved, non-confidential destination"
        )
