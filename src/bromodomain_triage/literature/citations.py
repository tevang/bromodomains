"""Retrieved-only citations and source-bound retraction/withdrawal checks."""
from __future__ import annotations

import hashlib
import json
from collections.abc import Callable, Mapping
from urllib.parse import quote

from bromodomain_triage.orchestration.errors import ContractError

from .models import CitationRecord, RetractionCheck, SourceDocument, normalize_doi
from .network import ClassifiedPayload, EgressPolicy, ServiceUnavailable

_NO_FLAG = "no_retraction_flag_found"
_RETRACTED = frozenset({"retracted", "retracted-publication", "retracted publication", "retraction-of-publication", "retraction of publication"})
_WITHDRAWN = frozenset({"withdrawn", "withdrawn-publication", "withdrawn publication", "withdrawal"})
_UNRELATED_CORRECTIONS = frozenset({"erratum", "erratum-for", "corrected-and-republished-in", "correction", "expression-of-concern", "comment-in", "comments"})


def _extract_records(document: object) -> tuple[list[str], list[str]]:
    if not isinstance(document, Mapping):
        raise ContractError("retraction response must be an object")
    results = document.get("resultList", {}).get("result")
    if not isinstance(results, list):
        raise ContractError("retraction response lacks resultList.result")
    publication_types: list[str] = []
    correction_types: list[str] = []
    for result in results:
        if not isinstance(result, Mapping):
            raise ContractError("retraction result entry is malformed")
        raw_types = result.get("pubTypeList", {}).get("pubType", [])
        if isinstance(raw_types, str):
            raw_types = [raw_types]
        if not isinstance(raw_types, list) or any(not isinstance(value, str) for value in raw_types):
            raise ContractError("publication-type vocabulary is malformed")
        publication_types.extend(value.strip().casefold() for value in raw_types)
        raw_corrections = result.get("commentCorrectionList", {}).get("commentCorrection", [])
        if isinstance(raw_corrections, Mapping):
            raw_corrections = [raw_corrections]
        if not isinstance(raw_corrections, list):
            raise ContractError("retraction-link list is malformed")
        for correction in raw_corrections:
            if not isinstance(correction, Mapping) or not isinstance(correction.get("type"), str):
                raise ContractError("retraction-link entry is malformed")
            correction_types.append(str(correction["type"]).strip().casefold())
    return publication_types, correction_types


class EuropePMCRetractionAdapter:
    endpoint_origin = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

    def __init__(self, policy: EgressPolicy | None = None) -> None:
        self.policy = policy or EgressPolicy()

    def check_cached(
        self,
        source: SourceDocument,
        response: bytes | Mapping[str, object] | None,
        *,
        checked_at: str,
        endpoint: str = "offline-europe-pmc-cache",
        unavailable_detail: str | None = None,
    ) -> RetractionCheck:
        raw = b"{}" if response is None else response if isinstance(response, bytes) else json.dumps(response, sort_keys=True).encode()
        response_hash = hashlib.sha256(raw).hexdigest()
        common = dict(
            doi=source.doi,
            source_content_sha256=source.content_sha256,
            source_version=source.version,
            endpoint=endpoint,
            checked_at=checked_at,
            response_sha256=response_hash,
        )
        if unavailable_detail is not None:
            return RetractionCheck(**common, status="check_unavailable", detail=unavailable_detail)
        try:
            document = json.loads(raw)
            results = document["resultList"]["result"]
            if len(results) != 1:
                raise ContractError("retraction lookup must identify exactly one retrieved publication")
            result = results[0]
            if not isinstance(result, Mapping):
                raise ContractError("retraction result is malformed")
            doi = normalize_doi(str(result.get("doi", "")))
            if doi != source.doi:
                raise ContractError("retraction lookup DOI differs from admitted source")
            for key in ("pmid", "pmcid"):
                if key in source.publication_ids and key in result and str(result[key]) != source.publication_ids[key]:
                    raise ContractError("retraction lookup publication identifiers disagree")
            publication_types, correction_types = _extract_records(document)
        except (ValueError, TypeError, KeyError, json.JSONDecodeError, ContractError):
            return RetractionCheck(**common, status="check_unavailable", detail="malformed_or_inconsistent_response")
        vocabulary = publication_types + correction_types
        if any(value in _RETRACTED for value in vocabulary):
            return RetractionCheck(**common, status="retracted", detail="explicit Europe PMC retraction type/link")
        if any(value in _WITHDRAWN for value in vocabulary):
            return RetractionCheck(**common, status="withdrawn", detail="explicit Europe PMC withdrawal type/link")
        unknown = [value for value in correction_types if value not in _UNRELATED_CORRECTIONS]
        if unknown:
            return RetractionCheck(**common, status="check_unavailable", detail="unknown_correction_vocabulary")
        return RetractionCheck(**common, status=_NO_FLAG)

    def fetch(
        self,
        source: SourceDocument,
        *,
        checked_at: str,
        sender: Callable[[str, float, int], tuple[int, Mapping[str, str], bytes]] | None = None,
    ) -> RetractionCheck:
        query = f"DOI:{source.doi}"
        url = self.endpoint_origin + "?query=" + quote(query, safe="") + "&format=json&resultType=core"
        public = [ClassifiedPayload({"doi": source.doi, "kind": "public_retraction_check"}, "public")]
        try:
            raw, _ = self.policy.send_bytes(url, public, sender)
        except ServiceUnavailable:
            return self.check_cached(
                source, None, checked_at=checked_at, endpoint=self.endpoint_origin,
                unavailable_detail="retraction_service_unavailable",
            )
        return self.check_cached(source, raw, checked_at=checked_at, endpoint=self.endpoint_origin)


def render_primary_citation(source: SourceDocument, citation: CitationRecord, check: RetractionCheck) -> str:
    """Primary citations need the exact retrieved source and a successful check."""
    if not check.binds(source):
        raise ContractError("retraction check does not bind the admitted source version/content")
    if not check.publication_eligible:
        state = "retraction_check_unavailable" if check.status == "check_unavailable" else check.status
        raise ContractError(state)
    return citation.render(source)


__all__ = ["EuropePMCRetractionAdapter", "render_primary_citation"]
