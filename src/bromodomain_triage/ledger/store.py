"""Thin Python API over the ledger file (design.md: Goals).

:class:`Ledger` is the only way to write to or read from the evidence
ledger. The write surface is exactly two operations:

- :meth:`Ledger.append` — validate a batch of rows and store it atomically
  together with its ``run`` record(s);
- :meth:`Ledger.supersede` — append a replacing row and mark the replaced
  row with a ``superseded_by`` pointer (the only mutating operation the
  ledger has; rows are never deleted, design decision #3).

Reads never modify data. Default query semantics exclude superseded rows;
aggregates over ``outcome`` are always bucketed by ``evidence_type`` so
``library_implied_inactive`` rows are never pooled with
``direct_measurement`` inactives (spec: "Inactives are first-class").
"""

from __future__ import annotations

import sqlite3
import uuid
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path

from .errors import LedgerError, LedgerValidationError
from .schema import DEFAULT_LEDGER_PATH, SCHEMA_VERSION, _utcnow, connect
from .validation import validate_row

#: Canonical row fields written to ``evidence_row`` (writer-supplied).
_ROW_FIELDS = (
    "compound_id",
    "target_domain_id",
    "target_sequence",
    "assay_method",
    "assay_observable",
    "outcome",
    "value",
    "units",
    "threshold_value",
    "threshold_comparator",
    "measured_on",
    "transfer_distance",
    "evidence_type",
    "confidence_reason",
    "confidence_value",
    "provenance_kind",
    "provenance_ref",
    "infra_note",
)

#: Run-record metadata writers may attach to rows.
_RUN_FIELDS = ("agent", "started_at", "config_hash", "code_version")

_INSERT_SQL = (
    "INSERT INTO evidence_row (id, run_id, "
    + ", ".join(_ROW_FIELDS)
    + ", superseded_by, created_at) VALUES (?, ?, "
    + ", ".join("?" for _ in _ROW_FIELDS)
    + ", NULL, ?)"
)

#: Equality filter keys accepted by :meth:`Ledger.query` (scalar or list).
_EQUALITY_FILTERS = frozenset(
    {
        "id",
        "run_id",
        "compound_id",
        "target_domain_id",
        "assay_method",
        "assay_observable",
        "outcome",
        "evidence_type",
        "units",
        "measured_on",
        "provenance_kind",
        "provenance_ref",
        "threshold_comparator",
    }
)

#: Comparison filter keys on the stored continuous observable ``value`` —
#: these are what an analyst uses to re-apply a different threshold after
#: the fact (spec: "Continuous observables are preserved").
_COMPARISON_FILTERS = {
    "value_gte": ">=",
    "value_gt": ">",
    "value_lte": "<=",
    "value_lt": "<",
}


def _format_violations(op: str, violations: list[str]) -> str:
    listed = "\n".join(f"- {v}" for v in violations)
    return f"{op} rejected; no rows stored:\n{listed}"


class Ledger:
    """Append-only evidence ledger bound to an initialized SQLite file.

    Open with :func:`~bromodomain_triage.ledger.schema.init_db` first; the
    constructor raises :class:`LedgerError` on a missing, unreadable, or
    un-migrated file (never a raw ``sqlite3`` error) so initialization is
    always explicit (design.md). Usable as a context manager.
    """

    def __init__(self, path: str | Path = DEFAULT_LEDGER_PATH) -> None:
        path = Path(path)
        if not path.exists():
            raise LedgerError(
                f"ledger file {path} does not exist; call init_db(path) first"
            )
        self._path = path
        self._write_depth = 0
        self._write_failed = False
        try:
            self._conn = connect(path)
        except sqlite3.Error as exc:
            raise LedgerError(
                f"ledger file {path} is not a valid SQLite database"
                " (or is unreadable); call init_db(path) first"
            ) from exc
        try:
            applied = {
                row[0] for row in self._conn.execute("SELECT version FROM schema_migrations")
            }
        except sqlite3.Error as exc:
            self._conn.close()
            raise LedgerError(
                f"ledger file {path} is not initialized; call init_db(path) first"
            ) from exc
        if SCHEMA_VERSION not in applied:
            self._conn.close()
            raise LedgerError(
                f"ledger file {path} has unsupported schema version(s)"
                f" {sorted(applied)}; expected {SCHEMA_VERSION} — run the migration"
                " entry point init_db(path)"
            )

    # -- lifecycle ---------------------------------------------------------

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> Ledger:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    # -- writes ------------------------------------------------------------

    @contextmanager
    def atomic(self) -> Iterator[None]:
        """Group existing append/supersede operations into one transaction.

        The grouped operations keep their normal validation and lineage rules.
        Any escaping exception rolls back the entire group; an exception caught
        inside the group also marks it rollback-only, so partial output cannot
        subsequently be committed as a successful writer result.
        """
        with self._write_tx():
            yield

    def _append_row_id(self, row: Mapping[str, object]) -> str:
        return uuid.uuid4().hex

    def append(self, rows: Sequence[Mapping[str, object]] | Mapping[str, object]) -> list[str]:
        """Validate and store a batch of evidence rows atomically.

        Writes the ``run`` record(s) referenced by the rows plus the rows
        themselves in a single transaction. Returns the ledger-assigned row
        ids in batch order. Raises :class:`LedgerValidationError` listing
        every violation if any row is invalid — in that case nothing is
        stored.

        A row may reference an existing ``run_id`` to keep appending to the
        same run, but the ``agent`` must match the recorded one; rows are
        otherwise immutable once stored (append-only).

        Raises :class:`LedgerError` (never a raw ``sqlite3`` error) if the
        underlying write fails.
        """
        if isinstance(rows, Mapping):
            rows = [rows]
        rows = list(rows)
        if not rows:
            return []

        violations = [
            f"row {i}: {v}" for i, row in enumerate(rows) for v in validate_row(row)
        ]
        if violations:
            raise LedgerValidationError(_format_violations("append", violations))

        runs, run_violations = self._merge_run_records(rows)

        ids: list[str] = []
        with self._write_tx():
            # The run-agent check shares the write transaction with the
            # inserts so a second Ledger handle cannot interleave a
            # conflicting run record between check and insert.
            violations = run_violations + self._check_runs_against_db(runs)
            if violations:
                raise LedgerValidationError(_format_violations("append", violations))
            self._insert_run_records(runs)
            for row in rows:
                row_id = self._append_row_id(row)
                self._insert_row(row_id, row)
                ids.append(row_id)
        return ids

    def supersede(
        self,
        row_id: str,
        new_row: Mapping[str, object],
        *,
        allow_key_change: bool = False,
    ) -> str:
        """Append ``new_row`` as the replacement for ``row_id``.

        Atomically inserts the new row and marks the old one with a
        ``superseded_by`` pointer to it; the old row remains retrievable
        (append-only history, design decision #3). Returns the new row id.

        The replacement must be better evidence of the *same* assertion
        (spec): the ledger stores one row per (compound, target domain,
        assay, outcome) assertion, so ``compound_id``, ``target_domain_id``
        and the assay (``assay_method``/``assay_observable``) must match the
        superseded row, otherwise the default current-best view would
        silently lose an unrelated assertion while the audit trail records
        a conflict that never existed. ``outcome`` is exempt: correcting
        the call is the point of supersession. Pass
        ``allow_key_change=True`` only for a deliberate cross-assertion
        supersession — the rare fix of a mis-typed key, or an explicit
        cross-assay refutation (e.g. an ITC row contradicting an NMR-CSP
        call) that must retire the older assertion from the current-best
        view. That legacy escape hatch is never used by orchestration.

        Raises :class:`LedgerValidationError` if ``new_row`` is invalid, and
        :class:`LedgerError` if ``row_id`` does not exist, is already
        superseded, or asserts about a different compound, target domain,
        or assay than ``new_row`` without ``allow_key_change``. Raw
        ``sqlite3`` errors are wrapped as :class:`LedgerError`, never
        leaked.
        """
        return self._supersede(
            [row_id], new_row, allow_key_change=allow_key_change, idempotent=False
        )

    def supersede_many(
        self,
        row_ids: Sequence[str],
        winner_row: Mapping[str, object],
    ) -> str:
        """Atomically consolidate current participants into one new winner.

        Every participant is validated under one ``BEGIN IMMEDIATE`` lock before
        anything is inserted. All participants, including the semantic winner's
        prior representation, point to the newly appended decision-run row, so no
        duplicate current winner survives. No key-change escape hatch is exposed:
        compound, exact target domain and assay identity must match every loser.

        Replaying the identical decision is a no-op returning the existing winner
        when all participants already point at that one successor and its complete
        deterministic content (including decision-run metadata) matches. A partial
        or different lineage fails closed for inspection.
        """
        return self._supersede(
            row_ids, winner_row, allow_key_change=False, idempotent=True
        )

    def _supersede(
        self,
        row_ids: Sequence[str],
        new_row: Mapping[str, object],
        *,
        allow_key_change: bool,
        idempotent: bool,
    ) -> str:
        operation = "supersede"
        row_ids = list(row_ids)
        if not row_ids or len(set(row_ids)) != len(row_ids):
            raise LedgerError(f"{operation}: distinct superseded row ids are required")
        violations = [f"new_row: {v}" for v in validate_row(new_row)]
        if violations:
            raise LedgerValidationError(_format_violations(operation, violations))
        runs, run_violations = self._merge_run_records([new_row])
        new_id = uuid.uuid4().hex

        with self._write_tx():
            placeholders = ", ".join("?" for _ in row_ids)
            existing = list(self._conn.execute(
                "SELECT * FROM evidence_row WHERE id IN (" + placeholders + ")",
                row_ids,
            ))
            by_id = {str(row["id"]): row for row in existing}
            missing = [row_id for row_id in row_ids if row_id not in by_id]
            if missing:
                raise LedgerError(f"{operation}: row not found: {missing[0]!r}")

            successor_ids = {row["superseded_by"] for row in existing}
            if idempotent and None not in successor_ids and len(successor_ids) == 1:
                successor_id = next(iter(successor_ids))
                successor = self._conn.execute(
                    "SELECT * FROM evidence_row WHERE id = ?", (successor_id,)
                ).fetchone()
                comparable = (*_ROW_FIELDS, "run_id")
                run_record = None if successor is None else self._conn.execute(
                    "SELECT agent, started_at, config_hash, code_version FROM run WHERE id = ?",
                    (successor["run_id"],),
                ).fetchone()
                metadata_matches = run_record is not None and all(
                    new_row.get(field) is None or run_record[field] == new_row[field]
                    for field in ("agent", "config_hash", "code_version")
                )
                if successor is not None and metadata_matches and all(
                    successor[field] == new_row.get(field) for field in comparable
                ):
                    return str(successor_id)
                raise LedgerError(
                    f"{operation}: participants have an existing, different winner"
                )
            for row in existing:
                if row["superseded_by"] is not None:
                    raise LedgerError(
                        f"{operation}: row {row['id']!r} is already superseded by"
                        f" {row['superseded_by']!r}"
                    )
            if not allow_key_change:
                mismatched = [
                    f"row {row['id']!r}: {field} {new_row[field]!r} !="
                    f" superseded row's {row[field]!r}"
                    for row in existing
                    for field in (
                        "compound_id", "target_domain_id",
                        "assay_method", "assay_observable",
                    )
                    if new_row[field] != row[field]
                ]
                if mismatched:
                    raise LedgerError(
                        f"{operation}: the replacement must be evidence of the"
                        " same assertion as every row it supersedes — the same"
                        " compound and target domain and the same assay"
                        f" (method and observable): {'; '.join(mismatched)};"
                        " pass allow_key_change=True to explicitly supersede"
                        " across assertions (a mis-typed key correction or a"
                        " deliberate cross-assay refutation)"
                    )
            violations = run_violations + self._check_runs_against_db(runs)
            if violations:
                raise LedgerValidationError(
                    _format_violations(operation, violations)
                )
            self._insert_run_records(runs)
            self._insert_row(new_id, new_row)
            self._conn.executemany(
                "UPDATE evidence_row SET superseded_by = ? WHERE id = ?",
                [(new_id, row_id) for row_id in row_ids],
            )
        return new_id

    # -- reads -------------------------------------------------------------

    def get_run(self, run_id: str) -> dict[str, object]:
        """Return the immutable writer/run attribution for one ledger run."""
        row = self._conn.execute(
            "SELECT id, agent, started_at, config_hash, code_version FROM run WHERE id = ?",
            (run_id,),
        ).fetchone()
        if row is None:
            raise LedgerError(f"unknown ledger run_id {run_id!r}")
        return dict(row)

    def query(
        self,
        filters: Mapping[str, object] | None = None,
        *,
        include_superseded: bool = False,
    ) -> list[dict[str, object]]:
        """Return evidence rows matching ``filters``.

        Superseded rows are excluded by default ("current best evidence");
        pass ``include_superseded=True`` to see full history. Filters are
        equality on canonical columns (scalar or list of values) and/or the
        ``value_gte``/``value_gt``/``value_lte``/``value_lt`` comparisons on
        the stored continuous observable — the latter let an analyst
        re-apply a different threshold to stored data without re-ingesting
        it. Rows are returned as dicts in insertion order.
        """
        where, params = self._build_where(filters, include_superseded)
        sql = "SELECT * FROM evidence_row" + where + " ORDER BY created_at, rowid"
        return [dict(row) for row in self._conn.execute(sql, params)]

    def outcome_counts(
        self,
        filters: Mapping[str, object] | None = None,
        *,
        include_superseded: bool = False,
    ) -> dict[str, dict[str, int]]:
        """Aggregate row counts by (evidence_type, outcome).

        The only aggregate the ledger serves over ``outcome``. Buckets are
        keyed by ``evidence_type`` first, so ``library_implied_inactive``
        inactives are returned as a separate count from
        ``direct_measurement`` inactives and are never pooled into a single
        "inactive" figure (spec: "Inactives are first-class"). Superseded
        rows are excluded unless ``include_superseded=True``.
        """
        where, params = self._build_where(filters, include_superseded)
        sql = (
            "SELECT evidence_type, outcome, COUNT(*) AS n FROM evidence_row"
            + where
            + " GROUP BY evidence_type, outcome ORDER BY evidence_type, outcome"
        )
        counts: dict[str, dict[str, int]] = {}
        for row in self._conn.execute(sql, params):
            counts.setdefault(row["evidence_type"], {})[row["outcome"]] = row["n"]
        return counts

    # -- internals ---------------------------------------------------------

    def _build_where(
        self, filters: Mapping[str, object] | None, include_superseded: bool
    ) -> tuple[str, list[object]]:
        clauses: list[str] = []
        params: list[object] = []
        if not include_superseded:
            clauses.append("superseded_by IS NULL")
        allowed = sorted(_EQUALITY_FILTERS | set(_COMPARISON_FILTERS))
        for key, value in (filters or {}).items():
            if key in _EQUALITY_FILTERS:
                if isinstance(value, (list, tuple, set, frozenset)):
                    values = list(value)
                    if not values:
                        clauses.append("1 = 0")  # empty set matches nothing
                        continue
                    placeholders = ", ".join("?" for _ in values)
                    clauses.append(f"{key} IN ({placeholders})")
                    params.extend(values)
                else:
                    clauses.append(f"{key} = ?")
                    params.append(value)
            elif key in _COMPARISON_FILTERS:
                if isinstance(value, bool) or not isinstance(value, (int, float)):
                    raise LedgerError(f"filter {key!r} must be a number, got {value!r}")
                clauses.append(f"value {_COMPARISON_FILTERS[key]} ?")
                params.append(float(value))
            else:
                raise LedgerError(
                    f"unknown filter: {key!r} (allowed: {', '.join(allowed)})"
                )
        where = " WHERE " + " AND ".join(clauses) if clauses else ""
        return where, params

    @contextmanager
    def _write_tx(self) -> Iterator[None]:
        """One serialized, optionally nested write transaction.

        Checks dependent on current table state (run-agent match,
        supersession target) and the inserts share a single transaction
        taken under WAL's write lock, so a second :class:`Ledger` handle on
        the same file cannot interleave writes between check and insert
        (append-only audit invariant). Begun explicitly because sqlite3's
        implicit transactions are deferred — a bare ``SELECT``-then-
        ``INSERT`` would race. Raw ``sqlite3`` errors are wrapped as
        :class:`LedgerError` so the storage exception type never leaks
        across the API boundary; ledger errors pass through unchanged.
        Nested calls join the outermost transaction instead of committing
        independently. A failure raised at ``COMMIT`` is rolled back
        explicitly first, leaving the connection usable.
        """
        outermost = self._write_depth == 0
        if outermost:
            self._write_failed = False
            try:
                self._conn.execute("BEGIN IMMEDIATE")
            except sqlite3.Error as exc:
                raise LedgerError(f"write transaction failed: {exc}") from exc
        self._write_depth += 1
        try:
            if outermost:
                with self._conn:
                    yield
                    if self._write_failed:
                        raise LedgerError("atomic ledger write is rollback-only")
            else:
                yield
        except LedgerError:
            self._write_failed = True
            raise
        except sqlite3.Error as exc:
            # Failures inside the body are already rolled back by the outer
            # connection context manager. A failure at COMMIT is not, so roll
            # back any remaining transaction before wrapping the error.
            self._write_failed = True
            if outermost and self._conn.in_transaction:
                self._conn.rollback()
            raise LedgerError(f"write transaction failed: {exc}") from exc
        except BaseException:
            self._write_failed = True
            raise
        finally:
            self._write_depth -= 1
            if outermost:
                self._write_failed = False

    def _insert_row(self, row_id: str, row: Mapping[str, object]) -> None:
        self._conn.execute(
            _INSERT_SQL,
            (row_id, row["run_id"])
            + tuple(row.get(field) for field in _ROW_FIELDS)
            + (_utcnow(),),
        )

    @staticmethod
    def _merge_run_records(
        rows: Sequence[Mapping[str, object]],
    ) -> tuple[dict[str, dict[str, object]], list[str]]:
        """Merge per-run metadata across the batch.

        Returns ``{run_id: run_record}`` plus violations for rows that give
        conflicting metadata for the same run.
        """
        merged: dict[str, dict[str, object]] = {}
        violations: list[str] = []
        for i, row in enumerate(rows):
            run_id = str(row["run_id"])
            record = merged.setdefault(run_id, {})
            for field in _RUN_FIELDS:
                value = row.get(field)
                if value is None:
                    continue
                if field in record and record[field] != value:
                    violations.append(
                        f"row {i}: run_id {run_id!r} has conflicting {field!r}"
                        " values within the batch"
                    )
                else:
                    record[field] = value
        for record in merged.values():
            record.setdefault("started_at", _utcnow())
        return merged, violations

    def _check_runs_against_db(self, runs: Mapping[str, Mapping[str, object]]) -> list[str]:
        """Reject rows whose run_id already belongs to a different agent.

        Called inside :meth:`_write_tx` so the check and the subsequent
        insert are serialized under WAL's write lock.
        """
        violations: list[str] = []
        for run_id, record in runs.items():
            existing = self._conn.execute(
                "SELECT agent FROM run WHERE id = ?", (run_id,)
            ).fetchone()
            if existing is not None and existing["agent"] != record["agent"]:
                violations.append(
                    f"run_id {run_id!r}: existing run record has agent"
                    f" {existing['agent']!r}; cannot attach rows for agent"
                    f" {record['agent']!r}"
                )
        return violations

    def _insert_run_records(self, runs: Mapping[str, Mapping[str, object]]) -> None:
        for run_id, record in runs.items():
            self._conn.execute(
                "INSERT OR IGNORE INTO run (id, agent, started_at, config_hash,"
                " code_version) VALUES (?, ?, ?, ?, ?)",
                (
                    run_id,
                    record["agent"],
                    record["started_at"],
                    record.get("config_hash"),
                    record.get("code_version"),
                ),
            )
