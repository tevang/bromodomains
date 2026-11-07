"""Fail-closed errors for homology transfer."""


class HomologyError(ValueError):
    """Base class for invalid or insufficient homology inputs."""


class ArtefactValidationError(HomologyError):
    """A derived artefact is malformed or lacks required provenance."""


class AlignmentError(HomologyError):
    """Family/pairwise alignment failed its normative contract."""


class ReferenceValidationError(HomologyError):
    """No experimental ALY reference or projection input is defensible."""


class StructureUnavailableError(HomologyError):
    """A combined score cannot be computed from the supplied structures."""


class ExternalEgressDenied(HomologyError):
    """An external operation was requested before explicit authorisation."""


class CoordinateValidationError(HomologyError):
    """A coordinate/model source contradicts its curated domain."""


class CalibrationError(HomologyError):
    """Paired-screen calibration is undefined for the supplied inputs."""
