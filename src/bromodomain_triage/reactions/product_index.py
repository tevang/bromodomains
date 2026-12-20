"""Disk-backed exact product lookup for bounded upstream route expansion."""

from __future__ import annotations

from base64 import b64decode, b64encode
from dataclasses import fields
from itertools import batched
import json
from pathlib import Path
import sqlite3
from typing import Iterable, Iterator
from zlib import compress, decompress

from rdkit import rdBase

from bromodomain_triage.orchestration.models import canonical_json
from .adapters import CorpusRecord
from .matching import STANDARDIZATION_VERSION, StandardizedParticipant, StandardizedReaction
from .models import SCHEMA_VERSION, Licence


def _encode(record: StandardizedReaction) -> bytes:
    value = {field.name: getattr(record, field.name) for field in fields(record)}
    source = record.source_record
    source_values = {field.name: getattr(source, field.name) for field in fields(source)}
    raw_is_binary = isinstance(source.raw, bytes)
    if raw_is_binary:
        source_values["raw"] = b64encode(source.raw).decode("ascii")
    value["source_record"] = source_values
    value["source_raw_is_binary"] = raw_is_binary
    return compress(canonical_json(value).encode("utf-8"), level=1)


def _decode(payload: bytes) -> StandardizedReaction:
    value = json.loads(decompress(payload))
    source = value.pop("source_record")
    source["licence"] = Licence(**source["licence"])
    if value.pop("source_raw_is_binary"):
        source["raw"] = b64decode(source["raw"], validate=True)
    participants = value.pop("participants")
    for participant in participants:
        participant["source_locations"] = tuple(participant["source_locations"])
    value["cx_fragment_groups"] = tuple(tuple(group) for group in value["cx_fragment_groups"])
    return StandardizedReaction(source_record=CorpusRecord(**source),
                                participants=tuple(StandardizedParticipant(**row) for row in participants), **value)


class ProductIndex:
    """An on-disk working index tied to one snapshot and standardization version.

    Use as a context manager to close the SQLite connection. Each ingestion
    batch commits independently and the file may be reopened for route lookup.
    Source coverage and completion are established by the adapter events.
    """

    def __init__(self, path: str | Path, universe_digest: str):
        if not universe_digest:
            raise ValueError("a universe digest is required")
        self.universe_digest = universe_digest
        self._connection = sqlite3.connect(path)
        stamp = canonical_json((SCHEMA_VERSION, STANDARDIZATION_VERSION, rdBase.rdkitVersion, universe_digest))
        try:
            self._connection.executescript("""
                CREATE TABLE IF NOT EXISTS index_metadata (
                    id INTEGER PRIMARY KEY CHECK (id = 1),
                    stamp TEXT NOT NULL
                );
                CREATE TABLE IF NOT EXISTS reactions (
                    record_id TEXT PRIMARY KEY,
                    payload BLOB NOT NULL
                ) WITHOUT ROWID;
                CREATE TABLE IF NOT EXISTS products (
                    inchikey TEXT NOT NULL,
                    record_id TEXT NOT NULL,
                    participant_index INTEGER NOT NULL,
                    PRIMARY KEY (inchikey, record_id, participant_index)
                ) WITHOUT ROWID;
            """)
            with self._connection:
                self._connection.execute("INSERT OR IGNORE INTO index_metadata VALUES (1, ?)", (stamp,))
                observed = self._connection.execute("SELECT stamp FROM index_metadata WHERE id = 1").fetchone()[0]
                if observed != stamp:
                    raise ValueError("product index belongs to a different universe or standardization version")
        except BaseException:
            self._connection.close()
            raise

    def __enter__(self) -> ProductIndex:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def close(self) -> None:
        self._connection.close()

    def add(self, records: Iterable[StandardizedReaction], *, batch_size: int = 1024) -> int:
        """Write in bounded batches and return the number of new records."""
        inserted = 0
        for batch in batched(records, batch_size):
            with self._connection:
                for record in batch:
                    if (not isinstance(record, StandardizedReaction) or record.universe_digest != self.universe_digest
                            or record.standardization_version != STANDARDIZATION_VERSION
                            or record.rdkit_version != rdBase.rdkitVersion or record.schema_version != SCHEMA_VERSION):
                        raise ValueError("product index requires compatible normalized records from its universe")
                    if record.source_record.record_type == "unclassified":
                        raise ValueError("unclassified corpus leads require evidence before route admission")
                    payload = _encode(record)
                    saved = self._connection.execute(
                        "INSERT OR IGNORE INTO reactions VALUES (?, ?)", (record.record_id, payload))
                    if not saved.rowcount:
                        existing = self._connection.execute(
                            "SELECT payload FROM reactions WHERE record_id = ?", (record.record_id,)).fetchone()[0]
                        if existing != payload:
                            raise ValueError("conflicting normalized record for existing record ID")
                        continue
                    inserted += 1
                    self._connection.executemany("INSERT INTO products VALUES (?, ?, ?)", (
                        (part.inchikey, record.record_id, index) for index, part in enumerate(record.participants)
                        if part.role == "products" and part.status == "standardized" and part.inchikey is not None
                    ))
        return inserted

    def get(self, record_id: str) -> StandardizedReaction | None:
        row = self._connection.execute("SELECT payload FROM reactions WHERE record_id = ?", (record_id,)).fetchone()
        return _decode(row[0]) if row is not None else None

    def producers(self, inchikey: str) -> Iterator[tuple[StandardizedReaction, int]]:
        """Yield exact product occurrences in stable record and participant order."""
        rows = self._connection.execute("""
            SELECT product.record_id, product.participant_index, reaction.payload
            FROM products AS product JOIN reactions AS reaction USING (record_id)
            WHERE product.inchikey = ?
            ORDER BY product.record_id, product.participant_index
        """, (inchikey,))
        current = None
        for record_id, index, payload in rows:
            if current is None or current.record_id != record_id:
                current = _decode(payload)
            yield current, index
