"""Authority-scoped ledger interfaces used by acquisition and inference workers."""
from __future__ import annotations

import sqlite3
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from bromodomain_triage.ledger import Ledger

from .errors import AuthorizationError
from .models import CandidateBatch, fingerprint


class AcquisitionWriteDenied:
    """An explicit guard for adapting acquisition code that might receive a ledger.

    The guard stores no database handle and performs refused-attempt auditing using
    schema-free operation fingerprints only.  Candidate envelopes remain available
    for the separate curation coordinator.
    """

    def __init__(self, batch: CandidateBatch | None = None) -> None:
        self.batch = batch
        self.refused_attempts: list[dict[str, str]] = []

    @property
    def candidates(self) -> tuple[dict[str, object], ...]:
        return () if self.batch is None else self.batch.candidates

    def _refuse(self, operation: str, payload: object = None) -> None:
        event = {"operation": operation, "payload_fingerprint": fingerprint(payload)}
        self.refused_attempts.append(event)
        raise AuthorizationError(
            f"acquisition may only return candidates; {operation} requires the curation/write coordinator"
        )

    def append(self, rows: object = ()) -> None:
        self._refuse("append", rows)

    def supersede(self, row_id: str = "", new_row: object = None, **kwargs: object) -> None:
        # Fingerprint content rather than persisting any structure-bearing row.
        self._refuse("supersede", {"row_id": row_id, "new_row": new_row, "kwargs": kwargs})

    def supersede_many(self, row_ids: Sequence[str] = (), winner_row: object = None) -> None:
        self._refuse("supersede_many", {"row_ids": list(row_ids), "winner_row": winner_row})

    def query(self, *args: object, **kwargs: object) -> None:
        self._refuse("query", {"args": args, "kwargs": kwargs})


class ReadOnlyLedger:
    """An independent SQLite ``mode=ro``/``query_only`` handle with no write API."""

    def __init__(self, path: str | Path) -> None:
        path = Path(path).resolve()
        # Validate the schema using the canonical API, then replace its private
        # connection with this worker's own genuinely read-only SQLite handle.
        self._ledger = Ledger(path)
        self._ledger.close()
        self._connection = sqlite3.connect(
            path.as_uri() + "?mode=ro", uri=True, check_same_thread=True
        )
        self._connection.row_factory = sqlite3.Row
        self._connection.execute("PRAGMA query_only = ON")
        self._ledger._conn = self._connection
        self.path = path

    def query(
        self,
        filters: Mapping[str, object] | None = None,
        *,
        include_superseded: bool = False,
    ) -> list[dict[str, object]]:
        return self._ledger.query(filters, include_superseded=include_superseded)

    def outcome_counts(
        self,
        filters: Mapping[str, object] | None = None,
        *,
        include_superseded: bool = False,
    ) -> dict[str, dict[str, int]]:
        return self._ledger.outcome_counts(filters, include_superseded=include_superseded)

    @staticmethod
    def _deny(operation: str) -> None:
        raise AuthorizationError(f"snapshot ledger is read-only; {operation} is forbidden")

    def append(self, rows: object) -> None:
        self._deny("append")

    def supersede(self, *args: object, **kwargs: object) -> None:
        self._deny("supersede")

    def supersede_many(self, *args: object, **kwargs: object) -> None:
        self._deny("supersede_many")

    def close(self) -> None:
        self._connection.close()

    def __enter__(self) -> "ReadOnlyLedger":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()


__all__ = ["AcquisitionWriteDenied", "ReadOnlyLedger"]
