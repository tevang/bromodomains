"""SureChEMBL index lookup and independently licensed patent documents."""
from __future__ import annotations

import hashlib
import json
import re
from contextlib import ExitStack
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Iterable

from bromodomain_triage.chemistry import INCHIKEY_RE

from .adapters import AdapterEvent, AdapterInput, _pinned
from .egress import EgressRefused, EgressUnavailable, PublicResource, ReactionEgressPolicy, Sender
from .models import SourceManifest
from .sources import LICENCE_REGISTRY, admit_source

_INDEX_SCHEMA = "reactions.surechembl-index.v1"
_PATENT_ID = re.compile(r"(?:[A-Z]{2}[A-Z]{0,2}[0-9][A-Z0-9]*|[A-Z]{2}-[A-Z]{0,2}[0-9][A-Z0-9]*-[A-Z][A-Z0-9]*)")
_BULK_ROOT = "https://ftp.ebi.ac.uk/pub/databases/chembl/SureChEMBL/bulk_data"


def _dated_release(revision: str) -> bool:
    try:
        return date.fromisoformat(revision).isoformat() == revision
    except ValueError:
        return False


@dataclass(frozen=True)
class PatentDisclosure:
    """An index lead carrying no reaction or binding assertion."""

    compound_id: str
    publication_id: str
    family_id: str | None
    source_record_id: str
    index_manifest: SourceManifest
    companion_manifests: tuple[SourceManifest, ...] = ()
    source_compound_id: int | None = None
    source_patent_id: int | None = None
    source_field_id: int | None = None
    publication_date: str | None = None


@dataclass(frozen=True)
class PatentTextSnapshot:
    """Verified publication bytes for review, with terms distinct from the index."""

    publication_id: str
    manifest: SourceManifest
    content: bytes = field(repr=False)


def _load_bytes(
    manifest: SourceManifest, content: bytes | None, path: Path | None, *,
    egress: ReactionEgressPolicy | None, sender: Sender | None,
) -> bytes | AdapterEvent:
    outcome = admit_source(manifest)
    if outcome.status == "source_refused":
        return AdapterEvent(outcome.status, manifest.source_uri, reason=outcome.reason)
    if content is None and path is not None:
        try:
            content = path.read_bytes()
        except OSError:
            return AdapterEvent("source_unavailable", manifest.source_uri, reason="Pinned local input unavailable")
    if content is None and egress is not None:
        try:
            (content,), _ = egress.send_batch([PublicResource(manifest.source_uri)], sender=sender)
        except EgressRefused as exc:
            return AdapterEvent("source_refused", manifest.source_uri, reason=exc.audit.status)
        except EgressUnavailable:
            return AdapterEvent("source_unavailable", manifest.source_uri, reason="Public source unavailable")
    outcome = admit_source(manifest, content)
    if outcome.status != "admitted":
        return AdapterEvent(
            outcome.status, manifest.source_uri, reason=outcome.reason,
            expected_sha256=outcome.expected_sha256, observed_sha256=outcome.observed_sha256,
        )
    return content


def _index_entry(row: object, manifest: SourceManifest) -> PatentDisclosure:
    if not isinstance(row, dict):
        raise ValueError("Malformed SureChEMBL index entry")
    compound_id, publication_id, source_record_id = (
        row.get("compound_id"), row.get("publication_id"), row.get("source_record_id")
    )
    family_id = row.get("family_id")
    if (
        not isinstance(compound_id, str) or not INCHIKEY_RE.fullmatch(compound_id)
        or not isinstance(publication_id, str) or not _PATENT_ID.fullmatch(publication_id)
        or not isinstance(source_record_id, str) or not source_record_id.strip()
        or (family_id is not None and (not isinstance(family_id, str) or not family_id.strip()))
    ):
        raise ValueError("Incomplete SureChEMBL index identity or provenance")
    return PatentDisclosure(compound_id, publication_id, family_id, source_record_id, manifest)


def lookup_surechembl(
    manifest: SourceManifest, public_ligand_ids: Iterable[str], *,
    content: bytes | None = None, path: Path | None = None,
    egress: ReactionEgressPolicy | None = None, sender: Sender | None = None,
) -> tuple[PatentDisclosure | AdapterEvent, ...]:
    """Resolve exact full InChIKeys through a hash-bound index or verified excerpt.

    The normalized JSON index lists the original source-record identifier for each
    mapping. Its manifest records the pinned distribution or excerpt, the upstream
    release, and the attribution applicable to that input. Pass the frozen
    universe’s public identities as local filters. Downloads do not send those identities.
    """
    if not (_pinned(manifest.revision) or _dated_release(manifest.revision)):
        return (AdapterEvent("source_refused", manifest.source_uri, reason="Pinned SureChEMBL release required"),)
    selected = frozenset(public_ligand_ids)
    if any(not isinstance(key, str) or not INCHIKEY_RE.fullmatch(key) for key in selected):
        return (AdapterEvent("ligand_unresolved", manifest.source_uri, reason="Expected a full standardized InChIKey"),)
    source = _load_bytes(manifest, content, path, egress=egress, sender=sender)
    if isinstance(source, AdapterEvent):
        return (source,)
    try:
        index = json.loads(source)
        if not isinstance(index, dict) or index.get("schema") != _INDEX_SCHEMA or not isinstance(index.get("records"), list):
            raise ValueError("Unsupported SureChEMBL index schema")
        leads = [_index_entry(row, manifest) for row in index["records"]]
    except (UnicodeError, ValueError):
        return (AdapterEvent("parse_failure", manifest.source_uri, reason="Malformed pinned SureChEMBL index"),)

    matches = {lead for lead in leads if lead.compound_id in selected}
    found = {lead.compound_id for lead in matches}
    return (
        *sorted(matches, key=lambda match: (match.compound_id, match.publication_id, match.family_id or "", match.source_record_id)),
        *(AdapterEvent("ligand_unresolved", ligand, reason="No exact identity match in the pinned index input")
          for ligand in sorted(selected - found)),
        AdapterEvent("completed", manifest.source_uri),
    )


def acquire_patent_text(
    disclosure: PatentDisclosure, publication_id: str, manifest: SourceManifest | None, *,
    content: bytes | None = None, path: Path | None = None,
    egress: ReactionEgressPolicy | None = None, sender: Sender | None = None,
) -> PatentTextSnapshot | AdapterEvent:
    """Retrieve a verified public document for review under its own source terms."""
    if publication_id != disclosure.publication_id:
        return AdapterEvent("source_refused", disclosure.publication_id, reason="Patent publication differs from the index lead")
    index_manifests = (disclosure.index_manifest, *disclosure.companion_manifests)
    if manifest is None or manifest.licence == LICENCE_REGISTRY["surechembl_ebi_bulk"] or any(
        manifest.source_uri == index.source_uri
        or manifest.sha256 == index.sha256
        or manifest.licence == index.licence
        for index in index_manifests
    ):
        return AdapterEvent("terms_unavailable", publication_id, reason="Patent full-text requires separate verified source terms and digest")
    source = _load_bytes(manifest, content, path, egress=egress, sender=sender)
    if isinstance(source, AdapterEvent):
        return source
    if not source.strip():
        return AdapterEvent("source_unavailable", publication_id, reason="Patent full text is empty")
    return PatentTextSnapshot(publication_id, manifest, source)


def lookup_surechembl_bulk(
    compounds: AdapterInput, mapping: AdapterInput, patents: AdapterInput,
    public_ligand_ids: Iterable[str],
) -> tuple[PatentDisclosure | AdapterEvent, ...]:
    """Scan all rows of the three exact EBI release files using only join columns.

    The query is equality against SureChEMBL's indexed full InChIKey. Missing
    source family IDs remain unknown and each joined patent field is retained.
    An unresolved association is reported at its pinned mapping location.
    Source snapshots are supplied locally with independently recorded digests.
    """
    inputs = {
        "compounds": compounds, "patent_compound_map": mapping, "patents": patents,
    }
    source_uri = mapping.manifest.source_uri
    revision = mapping.manifest.revision
    if not _dated_release(revision):
        return (AdapterEvent("source_refused", source_uri, reason="Pinned dated EBI SureChEMBL release required"),)
    for name, item in inputs.items():
        manifest = item.manifest
        if (
            manifest.revision != revision
            or manifest.source_uri != f"{_BULK_ROOT}/{revision}/{name}.parquet"
            or manifest.licence != LICENCE_REGISTRY["surechembl_ebi_bulk"]
        ):
            return (AdapterEvent("source_refused", manifest.source_uri, reason="Asset does not identify the same licensed EBI bulk release"),)
        outcome = admit_source(manifest)
        if outcome.status == "source_refused":
            return (AdapterEvent(outcome.status, manifest.source_uri, reason=outcome.reason),)

    ligand_ids = frozenset(public_ligand_ids)
    if any(not isinstance(key, str) or not INCHIKEY_RE.fullmatch(key) for key in ligand_ids):
        return (AdapterEvent("ligand_unresolved", source_uri, reason="Expected a full standardized InChIKey"),)

    try:
        import pyarrow as pa
        import pyarrow.compute as compute
        import pyarrow.parquet as parquet
    except ImportError:
        return (AdapterEvent("source_unavailable", source_uri, reason="PyArrow is required to read the pinned bulk release"),)

    def matching_rows(table, columns, key, values, datatype):
        if not values:
            return
        selected = pa.array(sorted(values), type=datatype)
        for batch in table.iter_batches(columns=columns):
            matches = compute.is_in(batch[key], value_set=selected)
            yield from batch.filter(matches).to_pylist()

    try:
        with ExitStack() as stack:
            tables = {}
            for name, item in inputs.items():
                current_uri = item.manifest.source_uri
                handle = stack.enter_context(item.path.open("rb"))
                expected = item.manifest.sha256
                observed = hashlib.file_digest(handle, "sha256").hexdigest()
                if observed != expected:
                    return (AdapterEvent(
                        "source_integrity_failed", current_uri, reason="Content digest mismatch",
                        expected_sha256=expected, observed_sha256=observed,
                    ),)
                handle.seek(0)
                tables[name] = parquet.ParquetFile(handle)

            current_uri = compounds.manifest.source_uri
            keys = {
                row["id"]: row["inchi_key"]
                for row in matching_rows(tables["compounds"], ["id", "inchi_key"], "inchi_key", ligand_ids, pa.string())
            }
            current_uri = source_uri
            links = {
                (row["patent_id"], row["compound_id"], row["field_id"])
                for row in matching_rows(
                    tables["patent_compound_map"], ["patent_id", "compound_id", "field_id"],
                    "compound_id", keys, pa.int64(),
                )
            }
            current_uri = patents.manifest.source_uri
            documents = {
                row["id"]: row for row in matching_rows(
                    tables["patents"], ["id", "patent_number", "family_id", "publication_date"],
                    "id", {patent_id for patent_id, _, _ in links}, pa.int64(),
                )
            }
            leads = []
            reference_failures = []
            unresolved_keys = set()
            for patent_id, compound_id, field_id in sorted(links):
                row = documents.get(patent_id)
                publication_id = row["patent_number"] if row is not None else None
                source_record_id = f"{patent_id}:{compound_id}:{field_id}"
                if not isinstance(publication_id, str) or not _PATENT_ID.fullmatch(publication_id):
                    reason = ("Patent association references a missing document in the pinned release"
                              if row is None else "Patent association has an invalid source publication identifier")
                    reference_failures.append(AdapterEvent(
                        "parse_failure", f"{source_uri}#association={source_record_id}", reason=reason,
                    ))
                    unresolved_keys.add(keys[compound_id])
                    continue
                family_id = row["family_id"]
                published = row["publication_date"]
                leads.append(PatentDisclosure(
                    compound_id=keys[compound_id], publication_id=publication_id,
                    family_id=str(family_id) if family_id is not None and family_id >= 0 else None,
                    source_record_id=source_record_id,
                    index_manifest=mapping.manifest,
                    companion_manifests=(compounds.manifest, patents.manifest),
                    source_compound_id=compound_id, source_patent_id=patent_id, source_field_id=field_id,
                    publication_date=published.isoformat() if published is not None else None,
                ))
    except (OSError, pa.ArrowException):
        return (AdapterEvent("source_unavailable", current_uri, reason="Verified SureChEMBL Parquet input could not be read"),)
    except (AttributeError, KeyError, TypeError, ValueError):
        return (AdapterEvent("parse_failure", current_uri, reason="Malformed bulk index identity or unresolved release table reference"),)

    found = {lead.compound_id for lead in leads}
    return (
        *leads,
        *reference_failures,
        *(AdapterEvent("ligand_unresolved", ligand, reason=(
            "Exact source compound has patent associations without a verified publication record"
            if ligand in unresolved_keys else "No exact full-InChIKey patent disclosure in the three scanned release tables"
        ))
          for ligand in sorted(ligand_ids - found)),
        AdapterEvent("completed", source_uri),
    )
