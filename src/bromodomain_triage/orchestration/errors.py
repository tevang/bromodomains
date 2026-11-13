"""Fail-closed orchestration errors."""


class OrchestrationError(Exception):
    """Base class for expected orchestration failures."""


class ContractError(OrchestrationError, ValueError):
    """A versioned document or run specification is invalid."""


class AuthorizationError(OrchestrationError, PermissionError):
    """A worker attempted an operation outside its granted authority."""


class RegistryError(OrchestrationError):
    """Declarative tool resolution failed before execution."""


class SnapshotError(OrchestrationError):
    """A snapshot or one of its immutable inputs failed verification."""


class ConflictError(OrchestrationError):
    """An exact-key correction or curator decision cannot be applied."""


class CapReachedError(OrchestrationError):
    """The next distinct feedback operation would exceed its cap."""


class PublicationError(OrchestrationError):
    """A journaled ledger/artifact publication did not reach phase commit."""


class ResumeError(OrchestrationError):
    """Persisted state is absent, stale, contradictory, or tampered."""


class ConfidentialDocumentError(OrchestrationError):
    """A publishable run document contains a prohibited payload or secret."""
