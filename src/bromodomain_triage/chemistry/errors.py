"""Exception types for the chemistry-curation capability."""


class ChemistryError(Exception):
    """Base error for chemistry-curation operations."""


class StandardisationError(ChemistryError):
    """An input structure could not be parsed or standardised."""


class StereoLossError(ChemistryError):
    """Standardisation dropped one or more assigned stereocentres.

    Registration is failed closed (nothing is stored) when the count of
    assigned stereocentres after the pipeline is lower than before; the
    message names the input and the before/after counts (spec:
    "Stereochemistry is never silently lost").
    """


class RegistryValidationError(ChemistryError):
    """A compound registration failed write-path validation.

    The message lists every violation found; nothing was stored (mirrors
    the ledger's ``LedgerValidationError`` batch semantics).
    """
