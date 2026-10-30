"""Exception types for the evidence ledger."""


class LedgerError(Exception):
    """Base error for ledger operations (uninitialized file, unknown filter,

    supersession of a missing/already-superseded row, ...)."""


class LedgerValidationError(LedgerError):
    """A write batch failed validation.

    The message lists every violation found in the batch; the whole batch
    was rejected atomically and no rows were stored.
    """
