"""Errors for the bioactivity-db-mining capability."""

from __future__ import annotations


class BioactivityMiningError(RuntimeError):
    """Base error for the bioactivity-db-mining capability."""


class SourceError(BioactivityMiningError):
    """A bioactivity source (ChEMBL/PubChem/BindingDB) could not be
    fetched or parsed as expected.

    Transport failures after retries and malformed payloads both surface
    as this error; the miner records it per (source, target) and the
    anchor checks halt on it (design decision 1/risk section: source API
    schema drift surfaces loudly, never degrading to empty).
    """


class SourceNotFoundError(SourceError):
    """The source deterministically reports "no mapping" for the target.

    Mirrors ``structures.errors.RcsbNotFoundError``: a legitimate answer
    (e.g. PubChem PUG-REST 404 ``PUGREST.NotFound`` for an accession with
    no assays), never a disguise for a transport failure.
    """


class StoreValidationError(BioactivityMiningError):
    """A mined bioactivity record failed schema validation.

    Store writes fail atomically listing every violation (same discipline
    as the ledger's ``LedgerValidationError``).
    """


class AnchorMismatchError(BioactivityMiningError):
    """Live bioactivity data contradicts a NORMATIVE anchor (decision 10).

    This HALTS the affected source's run (same discipline as the
    structure-mining and target-curation anchors): the exact
    expected-vs-observed mismatch, endpoint and retrieval date are
    reported, and neither the spec nor the fetched data may be silently
    edited.
    """
