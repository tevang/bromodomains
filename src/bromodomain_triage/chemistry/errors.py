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


class StandardisationDriftError(ChemistryError):
    """A stored alias no longer matches its freshly standardised parent.

    Raised when a re-submitted ``source_form`` is found in the registry
    but its stored ``compound_id`` differs from the just-computed
    standardisation result (e.g. an RDKit/medchem bump changed the
    canonical tautomer). The drift surfaces loudly naming both keys;
    NOTHING is written (review finding D3).
    """
