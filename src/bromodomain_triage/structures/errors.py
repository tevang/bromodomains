"""Errors for the structure-evidence-mining capability."""

from __future__ import annotations


class StructureMiningError(RuntimeError):
    """Base error for the structure-evidence-mining capability."""


class StoreValidationError(StructureMiningError):
    """A mined-evidence record or cache entry failed schema validation.

    Store writes fail atomically listing every violation (same discipline
    as the ledger's ``LedgerValidationError``).
    """


class RcsbError(StructureMiningError):
    """An RCSB service could not be fetched or parsed as expected.

    Transport failures after retries and malformed payloads both surface
    as this error; the miner records it per entry and the anchor checks
    halt on it (design risk section: RCSB API schema drift).
    """


class RcsbNotFoundError(RcsbError):
    """RCSB deterministically reports "no match" (HTTP 404 / empty hits).

    Mirrors ``seed_builder.NoMatchError``: a legitimate answer, never a
    disguise for a transport failure.
    """


class AnchorMismatchError(StructureMiningError):
    """Live structural data contradicts a spec scenario anchor.

    This HALTS the mining run (same discipline as the target-curation
    scenario anchors, given as normative for this change): the mismatch
    (expected vs observed, endpoint, date) must be reported, and neither
    the spec nor the data may be silently edited (design decision 6).
    """


class EgressGuardError(StructureMiningError):
    """The exact-lookup egress discipline was violated."""
