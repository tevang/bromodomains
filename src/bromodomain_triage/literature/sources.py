"""Immutable Europe PMC and licensed-local full-text admission."""
from __future__ import annotations

import hashlib
import json
from collections.abc import Callable, Mapping
from pathlib import Path
from urllib.parse import quote

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.persistence import atomic_write_json

from .models import RetrievalRecord, SourceDocument, fingerprint, normalize_doi
from .network import (
    EUROPE_PMC_HOST,
    ClassifiedPayload,
    EgressPolicy,
    ServiceUnavailable,
)


def sha256_bytes(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def _metadata_document(response: bytes | Mapping[str, object], expected_doi: str) -> dict[str, object]:
    try:
        document = json.loads(response) if isinstance(response, bytes) else dict(response)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ContractError("Europe PMC metadata response is malformed") from exc
    try:
        results = document["resultList"]["result"]
    except (KeyError, TypeError) as exc:
        raise ContractError("Europe PMC metadata lacks resultList.result") from exc
    if not isinstance(results, list):
        raise ContractError("Europe PMC metadata result list is malformed")
    expected = normalize_doi(expected_doi)
    matches = [result for result in results if isinstance(result, Mapping) and normalize_doi(str(result.get("doi", ""))) == expected]
    if len(matches) != 1 or len(results) != 1:
        raise ContractError("metadata must retrieve exactly one exact-DOI publication")
    result = dict(matches[0])
    title = result.get("title")
    journal = result.get("journalTitle")
    if journal is None and isinstance(result.get("journalInfo"), Mapping):
        journal_info = result["journalInfo"]
        nested = journal_info.get("journal")
        if isinstance(nested, Mapping):
            journal = nested.get("title")
    if not isinstance(title, str) or not title.strip() or not isinstance(journal, str) or not journal.strip():
        raise ContractError("retrieved publication title/container metadata is incomplete")
    result["title"] = title
    result["journalTitle"] = journal
    result["doi"] = expected
    return result


def _content_checks(content: bytes, media_type: str, content_form: str) -> None:
    if not content:
        raise ContractError("empty full text cannot be admitted")
    if content_form == "abstract" or media_type in {"text/abstract", "application/abstract+json"}:
        raise ContractError("an abstract is not a full-text extraction snapshot")
    if content_form == "pdf":
        if media_type != "application/pdf" or not content.startswith(b"%PDF-"):
            raise ContractError("admitted PDF bytes/media type are inconsistent")
    elif content_form == "full_text_xml":
        if media_type not in {"application/xml", "text/xml"} or b"<article" not in content[:2000]:
            raise ContractError("admitted XML is not a full-text article snapshot")
    else:
        raise ContractError("unsupported content; only full-text XML or PDF can be admitted")


def _source_from_parts(
    metadata: Mapping[str, object],
    content: bytes,
    *,
    content_uri: str,
    retrieved_at: str,
    media_type: str,
    content_form: str,
    licence: str,
    terms: str,
    request_sha256: str,
    version: str | None,
    excerpt_permitted: bool = False,
) -> SourceDocument:
    _content_checks(content, media_type, content_form)
    if not licence.strip() or not terms.strip():
        raise ContractError("content licence and processing terms are required")
    digest = sha256_bytes(content)
    ids = {"doi": str(metadata["doi"])}
    for key in ("pmid", "pmcid", "id"):
        value = metadata.get(key)
        if value is not None and str(value).strip():
            ids[key] = str(value)
    actual_version = str(version or metadata.get("version") or f"content-{digest[:16]}")
    return SourceDocument(
        doi=str(metadata["doi"]),
        title=str(metadata["title"]),
        container=str(metadata["journalTitle"]),
        version=actual_version,
        content_sha256=digest,
        byte_count=len(content),
        media_type=media_type,
        content_form=content_form,
        publication_ids=ids,
        excerpt_permitted=excerpt_permitted,
        retrieval=RetrievalRecord(
            source_uri=content_uri,
            retrieved_at=retrieved_at,
            media_type=media_type,
            request_sha256=request_sha256,
            response_sha256=digest,
            licence=licence,
            terms=terms,
        ),
    )


class EuropePMCSourceAdapter:
    """Small Europe PMC adapter; XML/PDF bytes are never parsed into evidence here."""

    host = EUROPE_PMC_HOST

    def __init__(self, policy: EgressPolicy | None = None) -> None:
        self.policy = policy or EgressPolicy()

    def admit_cached(
        self,
        expected_doi: str,
        metadata_response: bytes | Mapping[str, object],
        content: bytes,
        *,
        content_uri: str,
        retrieved_at: str,
        media_type: str = "application/xml",
        content_form: str = "full_text_xml",
        licence: str,
        terms: str,
        request_sha256: str,
        version: str | None = None,
        excerpt_permitted: bool = False,
    ) -> SourceDocument:
        metadata = _metadata_document(metadata_response, expected_doi)
        # Open-access admission requires the exact retrieved metadata, not a
        # hard-coded assumption about an entire publisher or journal.
        if str(metadata.get("isOpenAccess", "")).upper() != "Y":
            raise ContractError("Europe PMC full text is not declared open access; use licensed-local admission")
        return _source_from_parts(
            metadata, content, content_uri=content_uri, retrieved_at=retrieved_at,
            media_type=media_type, content_form=content_form, licence=licence,
            terms=terms, request_sha256=request_sha256, version=version,
            excerpt_permitted=excerpt_permitted,
        )

    def fetch(
        self,
        doi: str,
        *,
        retrieved_at: str,
        licence: str,
        terms: str,
        sender: Callable[[str, float, int], tuple[int, Mapping[str, str], bytes]] | None = None,
        media_type: str = "application/xml",
        content_form: str = "full_text_xml",
    ) -> SourceDocument:
        source, _content = self.fetch_with_content(
            doi, retrieved_at=retrieved_at, licence=licence, terms=terms,
            sender=sender, media_type=media_type, content_form=content_form,
        )
        return source

    def fetch_with_content(
        self,
        doi: str,
        *,
        retrieved_at: str,
        licence: str,
        terms: str,
        sender: Callable[[str, float, int], tuple[int, Mapping[str, str], bytes]] | None = None,
        media_type: str = "application/xml",
        content_form: str = "full_text_xml",
    ) -> tuple[SourceDocument, bytes]:
        normalized = normalize_doi(doi)
        public = [ClassifiedPayload({"doi": normalized, "kind": "public_metadata_and_full_text"}, "public")]
        metadata_url = (
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:"
            + quote(normalized, safe="") + "&format=json"
        )
        metadata_bytes, _ = self.policy.send_bytes(metadata_url, public, sender)
        metadata = _metadata_document(metadata_bytes, normalized)
        pmcid = metadata.get("pmcid")
        if not isinstance(pmcid, str) or not pmcid.startswith("PMC"):
            raise ServiceUnavailable("open full-text XML identifier is unavailable")
        if content_form == "full_text_xml":
            content_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{quote(pmcid, safe='')}/fullTextXML"
        elif content_form == "pdf":
            content_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{quote(pmcid, safe='')}/fullTextPDF"
        else:
            raise ContractError("only full-text XML/PDF retrieval is supported")
        # Preflight the same whole public source batch before full text is read.
        content, _ = self.policy.send_bytes(content_url, public, sender)
        source = self.admit_cached(
            normalized, metadata_bytes, content, content_uri=content_url,
            retrieved_at=retrieved_at, media_type=media_type, content_form=content_form,
            licence=licence, terms=terms,
            request_sha256=fingerprint({"metadata_url": metadata_url, "content_url": content_url}),
        )
        return source, content


class LicensedLocalSourceAdapter:
    """Admit a lawfully supplied local full text only after metadata retrieval."""

    def admit(
        self,
        expected_doi: str,
        separately_retrieved_metadata: bytes | Mapping[str, object],
        local_content: bytes,
        *,
        local_source_uri: str,
        metadata_retrieved_at: str,
        licence: str,
        terms: str,
        local_processing_authorized: bool,
        media_type: str,
        content_form: str,
        request_sha256: str,
        version: str | None = None,
        excerpt_permitted: bool = False,
    ) -> SourceDocument:
        if not local_processing_authorized:
            raise ContractError("local full-text processing was not explicitly authorized")
        metadata = _metadata_document(separately_retrieved_metadata, expected_doi)
        return _source_from_parts(
            metadata, local_content, content_uri=local_source_uri,
            retrieved_at=metadata_retrieved_at, media_type=media_type,
            content_form=content_form, licence=licence, terms=terms,
            request_sha256=request_sha256, version=version,
            excerpt_permitted=excerpt_permitted,
        )


class SourceSnapshotStore:
    """Content-addressed immutable JSON+bytes snapshots with restart validation."""

    def __init__(self, root: str | Path) -> None:
        self.root = Path(root)

    def save(self, source: SourceDocument, content: bytes) -> SourceDocument:
        if sha256_bytes(content) != source.content_sha256 or len(content) != source.byte_count:
            raise ContractError("snapshot bytes do not match source content identity")
        directory = self.root / source.content_sha256
        directory.mkdir(parents=True, exist_ok=True)
        content_path = directory / "content.bin"
        if content_path.exists() and content_path.read_bytes() != content:
            raise ContractError("content-addressed snapshot collision/substitution refused")
        if not content_path.exists():
            # Exclusive creation prevents replacing a previously admitted version.
            with content_path.open("xb") as handle:
                handle.write(content)
                handle.flush()
                import os
                os.fsync(handle.fileno())
        manifest = directory / "source.json"
        expected = source.to_dict()
        if manifest.exists():
            if json.loads(manifest.read_text(encoding="utf-8")) != expected:
                raise ContractError("source snapshot metadata substitution refused")
        else:
            atomic_write_json(manifest, expected)
        return self.load(source.doi, source.content_sha256)

    def load(self, doi: str, content_sha256: str) -> SourceDocument:
        manifest = self.root / content_sha256 / "source.json"
        content_path = self.root / content_sha256 / "content.bin"
        try:
            source = SourceDocument.from_dict(json.loads(manifest.read_text(encoding="utf-8")))
            content = content_path.read_bytes()
        except FileNotFoundError as exc:
            raise ServiceUnavailable("offline source cache miss") from exc
        except (json.JSONDecodeError, UnicodeDecodeError) as exc:
            raise ContractError("source snapshot manifest is malformed") from exc
        if source.doi != normalize_doi(doi) or source.content_sha256 != content_sha256:
            raise ContractError("offline source replay cross-bound a different version")
        if sha256_bytes(content) != source.content_sha256 or len(content) != source.byte_count:
            raise ContractError("offline source snapshot digest/byte length changed")
        return source

    def content(self, source: SourceDocument) -> bytes:
        loaded = self.load(source.doi, source.content_sha256)
        if loaded.snapshot_fingerprint != source.snapshot_fingerprint:
            raise ContractError("snapshot metadata is not the admitted source")
        return (self.root / source.content_sha256 / "content.bin").read_bytes()


__all__ = [
    "EuropePMCSourceAdapter", "LicensedLocalSourceAdapter", "SourceSnapshotStore", "sha256_bytes",
]
