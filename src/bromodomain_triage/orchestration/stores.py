"""Isolated targeted-store merge using the existing complete-store compilers.

A scoped refresh replaces only its declared source scope in an in-memory union.
The complete result is compiled and read back beneath a fresh output path;
neither the canonical input nor the scoped acquisition store is mutated.
"""
from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

from bromodomain_triage.bioactivity.store import (
    compile_store as compile_bioactivity_store,
    read_records as read_bioactivity_records,
)
from bromodomain_triage.structures.store import (
    compile_store as compile_structure_store,
    read_records as read_structure_records,
)

from .errors import PublicationError


def _fresh_output(output: Path, inputs: Iterable[Path]) -> Path:
    output = output.resolve()
    if output in {path.resolve() for path in inputs}:
        raise PublicationError("a merged store must use a fresh staging path")
    if output.exists():
        raise PublicationError("merged store output already exists; refusing replacement")
    return output


def merge_targeted_bioactivity_store(
    canonical_path: str | Path,
    scoped_path: str | Path,
    output_path: str | Path,
    *,
    target_accessions: Iterable[str],
) -> int:
    """Replace only ``target_accessions`` and compile every retained shard."""
    canonical_path, scoped_path = Path(canonical_path), Path(scoped_path)
    output = _fresh_output(Path(output_path), (canonical_path, scoped_path))
    scope = frozenset(target_accessions)
    if not scope or any(not accession for accession in scope):
        raise PublicationError("targeted bioactivity merge requires an explicit non-empty scope")
    previous = read_bioactivity_records(canonical_path)
    scoped = read_bioactivity_records(scoped_path)
    outside = sorted({str(row["target_accession"]) for row in scoped} - scope)
    if outside:
        raise PublicationError(f"scoped bioactivity store contains out-of-scope targets: {outside}")
    complete = [row for row in previous if row["target_accession"] not in scope]
    complete.extend(dict(row) for row in scoped)
    count = compile_bioactivity_store(complete, output)
    # Compiling is not sufficient: cross-check the new manifest and every shard
    # before a coordinator is allowed to publish this complete store.
    verified = read_bioactivity_records(output)
    if len(verified) != count:
        raise PublicationError("merged bioactivity store changed during verification")
    return count


def merge_targeted_structure_store(
    canonical_path: str | Path,
    scoped_path: str | Path,
    output_path: str | Path,
    *,
    pdb_ids: Iterable[str],
) -> int:
    """Replace only the declared PDB entries in a fresh complete JSONL store."""
    canonical_path, scoped_path = Path(canonical_path), Path(scoped_path)
    output = _fresh_output(Path(output_path), (canonical_path, scoped_path))
    scope = frozenset(pdb_ids)
    if not scope or any(not pdb_id for pdb_id in scope):
        raise PublicationError("targeted structure merge requires an explicit non-empty scope")
    previous = read_structure_records(canonical_path)
    scoped = read_structure_records(scoped_path)
    outside = sorted({str(row["pdb_id"]) for row in scoped} - scope)
    if outside:
        raise PublicationError(f"scoped structure store contains out-of-scope entries: {outside}")
    complete = [row for row in previous if row["pdb_id"] not in scope]
    complete.extend(dict(row) for row in scoped)
    count = compile_structure_store(complete, output)
    verified = read_structure_records(output)
    if len(verified) != count:
        raise PublicationError("merged structure store changed during verification")
    return count


__all__ = ["merge_targeted_bioactivity_store", "merge_targeted_structure_store"]
