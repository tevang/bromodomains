"""Streaming adapters for pinned reaction distributions.

Each input is verified completely before emitting records.  Lowe's archive/member
relationship is an explicit operator attestation, not a proof from two hashes.
"""
from __future__ import annotations

import csv
import hashlib
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Literal

from .models import Licence, SourceManifest
from .sources import admit_source


@dataclass(frozen=True)
class AdapterInput:
    manifest: SourceManifest
    path: Path
    # For Lowe, manifest.sha256 authenticates the archive; member_sha256 pins
    # the separately extracted TSV.  The operator records the extraction link.
    archive_path: Path | None = None
    member_name: str | None = None
    member_sha256: str | None = None
    extraction_attestation: str | None = None


@dataclass(frozen=True)
class CorpusRecord:
    source: str
    source_record_id: str
    licence: Licence
    source_location: str
    raw: object
    fields: dict
    record_type: str = "text_mined"


@dataclass(frozen=True)
class AdapterEvent:
    status: Literal[
        "record", "parse_failure", "source_refused", "source_integrity_failed",
        "source_unavailable", "ligand_unresolved", "terms_unavailable",
        "review_budget_exceeded", "completed",
    ]
    source_location: str
    record: CorpusRecord | None = None
    reason: str | None = None
    expected_sha256: str | None = None
    observed_sha256: str | None = None


def _hash(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _preflight(item: AdapterInput, *, lowe: bool) -> AdapterEvent | None:
    m = item.manifest
    # No transport, and therefore no request, is possible during this policy check.
    policy = admit_source(m)
    if policy.status == "source_refused":
        return AdapterEvent(policy.status, m.source_uri, reason=policy.reason)
    if lowe and (item.archive_path is None or not item.member_name or
                 not item.member_sha256 or not item.extraction_attestation):
        return AdapterEvent("source_unavailable", m.source_uri, reason="Archive/member digest and extraction attestation required")
    candidates = [(item.archive_path if lowe else item.path, m.sha256)]
    if lowe:
        candidates.append((item.path, item.member_sha256))
    for path, expected in candidates:
        try:
            observed = _hash(Path(path))
        except OSError as exc:
            return AdapterEvent("source_unavailable", str(path), reason=f"Input unavailable: {type(exc).__name__}")
        if observed != expected:
            return AdapterEvent("source_integrity_failed", str(path), reason="Content digest mismatch", expected_sha256=expected, observed_sha256=observed)
    return None


def _pinned(revision: str) -> bool:
    # Full content-addressed commit or explicitly numbered release, not tags
    # such as main/latest or ambiguous shortened hashes.
    return bool(re.fullmatch(r"[0-9a-f]{40,64}", revision) or
                re.fullmatch(r"(?:v|release[-_])\d+(?:\.\d+)*(?:[-_]\d+)?", revision, re.I))


def iter_lowe(item: AdapterInput) -> Iterator[AdapterEvent]:
    if not _pinned(item.manifest.revision):
        yield AdapterEvent("source_refused", item.manifest.source_uri, reason="Immutable distribution revision required")
        return
    failure = _preflight(item, lowe=True)
    if failure:
        yield failure
        return
    required = ("ReactionSmiles", "PatentNumber", "ParagraphNum", "Year", "TextMinedYield", "CalculatedYield")
    try:
        with item.path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if tuple(reader.fieldnames or ()) != required:
                yield AdapterEvent("parse_failure", str(item.path), reason="Unexpected Lowe TSV header")
                return
            for row in reader:
                location = f"{item.member_name}:{reader.line_num}"
                try:
                    if None in row or any(v is None for v in row.values()):
                        raise ValueError("Invalid column count")
                    raw = row["ReactionSmiles"]
                    # The CXSMILES extension is retained in full, not split as a molecule.
                    core = raw.split(" ", 1)[0]
                    sides = core.split(">")
                    if len(sides) != 3 or not sides[0] or not sides[2]:
                        raise ValueError("Invalid reaction SMILES sides")
                    fields = {"reaction_smiles": raw,
                              "source_roles": {"reactants": sides[0], "agents": sides[1], "products": sides[2]},
                              "normalized_roles": None,
                              "patent_number": row["PatentNumber"] or None,
                              "paragraph_number": row["ParagraphNum"] or None,
                              "year": row["Year"] or None,
                              "reported_yield": row["TextMinedYield"] or None,
                              "calculated_yield": row["CalculatedYield"] or None}
                    record = CorpusRecord(item.manifest.source, location, item.manifest.licence, location, dict(row), fields)
                    yield AdapterEvent("record", location, record)
                except ValueError as exc:
                    yield AdapterEvent("parse_failure", location, reason=str(exc))
    except (OSError, UnicodeError, csv.Error) as exc:
        yield AdapterEvent("source_unavailable", str(item.path), reason=f"Input read failed: {type(exc).__name__}")
        return
    yield AdapterEvent("completed", str(item.path))


def iter_ord(item: AdapterInput) -> Iterator[AdapterEvent]:
    if not re.fullmatch(r"[0-9a-f]{40}", item.manifest.revision):
        yield AdapterEvent("source_refused", item.manifest.source_uri, reason="ORD requires a full immutable commit")
        return
    failure = _preflight(item, lowe=False)
    if failure:
        yield failure
        return
    try:
        from google.protobuf.json_format import MessageToDict
        from ord_schema.datasets import load_dataset
        view = load_dataset(str(item.path))
        for number, (record_id, reaction) in enumerate(view.iter_reactions(), 1):
            location = f"{item.path.name}:{number}"
            try:
                fields = MessageToDict(reaction, preserving_proto_field_name=True)
                if not record_id:
                    raise ValueError("Missing ORD reaction ID")
                # ORD false/absent does not distinguish an experimental record
                # from template enumeration. Retain the source record for exact
                # screening, but require additional evidence before curation.
                record_type = "text_mined" if reaction.provenance.is_mined else "unclassified"
                record = CorpusRecord(item.manifest.source, record_id, item.manifest.licence, location,
                                      reaction.SerializeToString(deterministic=True), fields, record_type)
                yield AdapterEvent("record", location, record)
            except (ValueError, TypeError) as exc:
                yield AdapterEvent("parse_failure", location, reason=str(exc))
    except Exception as exc:
        # Includes Parquet and protobuf decode failures: a partial scan cannot
        # be reported as a successful empty or complete input.
        yield AdapterEvent("source_unavailable", str(item.path), reason=f"ORD input failed: {type(exc).__name__}: {exc}")
        return
    yield AdapterEvent("completed", str(item.path))


def iter_cleaned(item: AdapterInput, *, format: Literal["lowe", "ord"]) -> Iterator[AdapterEvent]:
    if not _pinned(item.manifest.revision):
        yield AdapterEvent("source_refused", item.manifest.source_uri, reason="Cleaned redistribution requires an immutable revision")
        return
    if format == "lowe":
        yield from iter_lowe(item)
    elif format == "ord":
        yield from iter_ord(item)
    else:
        raise ValueError("Unsupported redistribution format")
