"""Immutable, content-bound post-acquisition SQLite evidence snapshots."""
from __future__ import annotations

import json
import os
import sqlite3
from collections.abc import Mapping
from pathlib import Path

from bromodomain_triage.ledger import Ledger

from .authority import ReadOnlyLedger
from .errors import SnapshotError
from .models import (
    CoverageRecord,
    EvidenceSnapshot,
    ImmutableInput,
    fingerprint,
    normalized_scientific_rows,
)
from .persistence import atomic_write_bytes, sha256_file


def current_rows_digest(ledger: Ledger | ReadOnlyLedger) -> str:
    """Hash current scientific content, not environment-local IDs or run timing.

    Fresh ledgers replaying the same evidence therefore receive the same snapshot
    identity. Local UUIDs are still present in the private read-only rows for
    algorithms (notably homology) that need a source-row join.
    """
    history = ledger.query(include_superseded=True)
    rows = normalized_scientific_rows(history, current_only=True)
    return fingerprint({"current_rows": rows})


def hash_input_path(path: str | Path) -> str:
    path = Path(path)
    if path.is_file():
        return sha256_file(path)
    if not path.is_dir():
        raise SnapshotError(f"immutable input is missing: {path}")
    entries: list[dict[str, str]] = []
    for child in sorted(item for item in path.rglob("*") if item.is_file()):
        entries.append({
            "path": child.relative_to(path).as_posix(),
            "sha256": sha256_file(child),
        })
    return fingerprint({"directory": entries})


def materialize_snapshot(
    ledger_path: str | Path,
    destination: str | Path,
    *,
    input_paths: Mapping[str, str | Path],
    input_versions: Mapping[str, str],
    motif_library_version: str,
    coverage: tuple[CoverageRecord, ...] = (),
    required_inputs: tuple[str, ...] = (),
    expected_input_hashes: Mapping[str, str] | None = None,
) -> EvidenceSnapshot:
    """Close the acquisition view, backup SQLite and hash every declared input.

    ``required_inputs`` is deliberately explicit at the call boundary: canonical
    runs name seed/group-map, motif/census, both stores, query structures,
    homology inputs, observations/availability and acquisition coverage.  Unit
    adapters may declare a smaller immutable algorithm-specific closure.
    """
    missing = sorted(set(required_inputs) - set(input_paths))
    if missing:
        raise SnapshotError(f"snapshot lacks required immutable inputs: {', '.join(missing)}")
    if set(input_versions) != set(input_paths):
        raise SnapshotError("every snapshot input requires exactly one version")
    expected_input_hashes = dict(expected_input_hashes or {})
    if set(expected_input_hashes) - set(input_paths):
        raise SnapshotError("expected hash names include an undeclared/missing input")

    inputs: list[ImmutableInput] = []
    for name in sorted(input_paths):
        try:
            digest = hash_input_path(input_paths[name])
        except OSError as exc:
            raise SnapshotError(f"cannot hash immutable input {name!r}: {exc}") from exc
        if name in expected_input_hashes and digest != expected_input_hashes[name]:
            raise SnapshotError(f"immutable input {name!r} hash is stale or missing")
        version = input_versions[name]
        if not isinstance(version, str) or not version.strip():
            raise SnapshotError(f"immutable input {name!r} has no non-empty version")
        inputs.append(ImmutableInput(name=name, sha256=digest, version=version))

    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        raise SnapshotError(f"snapshot destination already exists: {destination}")
    temporary = destination.with_name(destination.name + ".building")
    if temporary.exists():
        raise SnapshotError(f"stale snapshot build file exists: {temporary}")
    source = sqlite3.connect(Path(ledger_path).resolve().as_uri() + "?mode=ro", uri=True)
    target = sqlite3.connect(temporary)
    try:
        source.backup(target)
        target.execute("PRAGMA wal_checkpoint(FULL)")
        target.commit()
    except sqlite3.Error as exc:
        raise SnapshotError(f"SQLite snapshot backup failed: {exc}") from exc
    finally:
        target.close()  # the write side is closed before any worker receives a path
        source.close()
    os.chmod(temporary, 0o444)
    temporary.replace(destination)
    try:
        descriptor = os.open(destination.parent, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
    except OSError:
        # Atomic replacement is still required; directory fsync is best effort on
        # filesystems without directory descriptors (the regular checkpoint path
        # performs its own strict fsync).
        pass

    with ReadOnlyLedger(destination) as snapshot_ledger:
        row_digest = current_rows_digest(snapshot_ledger)
    snapshot = EvidenceSnapshot(
        snapshot_id="",
        database_path=str(destination.resolve()),
        row_digest=row_digest,
        inputs=tuple(inputs),
        motif_library_version=motif_library_version,
        coverage=coverage,
    )
    atomic_write_bytes(
        destination.with_suffix(destination.suffix + ".snapshot.json"),
        (json.dumps(snapshot.to_dict(), sort_keys=True, indent=2) + "\n").encode(),
        mode=0o400,
    )
    return snapshot


def verify_snapshot(
    snapshot: EvidenceSnapshot,
    *,
    input_paths: Mapping[str, str | Path] | None = None,
) -> None:
    path = Path(snapshot.database_path)
    if not path.is_file():
        raise SnapshotError("snapshot database is missing")
    try:
        with ReadOnlyLedger(path) as ledger:
            actual = current_rows_digest(ledger)
    except Exception as exc:
        if isinstance(exc, SnapshotError):
            raise
        raise SnapshotError(f"snapshot database cannot be opened read-only: {exc}") from exc
    if actual != snapshot.row_digest or snapshot.identity_digest() != snapshot.snapshot_id:
        raise SnapshotError("snapshot row digest or identity has been tampered")
    if input_paths is not None:
        by_name = {item.name: item for item in snapshot.inputs}
        if set(input_paths) != set(by_name):
            raise SnapshotError("snapshot immutable-input set differs from its manifest")
        for name, path in input_paths.items():
            if hash_input_path(path) != by_name[name].sha256:
                raise SnapshotError(f"snapshot input {name!r} is missing or tampered")


def worker_input_manifest(
    snapshot: EvidenceSnapshot,
    *,
    expected_snapshot_id: str,
    verify_inputs: Mapping[str, str | Path] | None = None,
) -> dict[str, object]:
    """Return the only input view an inference worker may consume."""
    if not expected_snapshot_id or expected_snapshot_id != snapshot.snapshot_id:
        raise SnapshotError("worker snapshot ID is missing or belongs to another inference pass")
    verify_snapshot(snapshot, input_paths=verify_inputs)
    manifest = snapshot.input_manifest()
    # InferenceResult/staged output locations are intentionally not representable
    # in this document; a caller cannot accidentally pass a sibling's result path.
    prohibited = [
        item.name for item in snapshot.inputs
        if item.name.startswith(("same_pass_", "inference_output", "staged_output"))
    ]
    if prohibited:
        raise SnapshotError(f"same-pass output paths are forbidden worker inputs: {prohibited}")
    return manifest


__all__ = [
    "current_rows_digest", "hash_input_path", "materialize_snapshot",
    "verify_snapshot", "worker_input_manifest",
]
