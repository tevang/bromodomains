"""Default-deny external requests for public reaction sources."""
from __future__ import annotations

import re
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, replace
from typing import Literal
from urllib.error import HTTPError, URLError
from urllib.parse import SplitResult, urlencode, urlsplit
from urllib.request import HTTPRedirectHandler, ProxyHandler, Request, build_opener

from bromodomain_triage.chemistry import INCHIKEY_RE, CompoundRegistry


@dataclass(frozen=True)
class PublicResource:
    """A source URL from an admitted manifest or public source index."""

    url: str = field(repr=False)


@dataclass(frozen=True)
class LigandRequest:
    """A lookup whose full or first-block identifier is derived from one ligand."""

    endpoint: str = field(repr=False)
    compound_id: str = field(repr=False)
    parameter: str = field(default="inchikey", repr=False)
    connectivity_only: bool = False


RequestSpec = PublicResource | LigandRequest
Sender = Callable[[str, float, int], tuple[int, bytes]]


@dataclass(frozen=True)
class BatchAudit:
    status: Literal[
        "authorized", "disabled", "empty_batch", "excluded_ligands",
        "destination_refused", "redirect_refused", "source_unavailable",
    ]
    request_count: int
    excluded_confidential: int = 0
    excluded_unclassified: int = 0

    @property
    def excluded_count(self) -> int:
        return self.excluded_confidential + self.excluded_unclassified


class EgressRefused(PermissionError):
    def __init__(self, audit: BatchAudit):
        self.audit = audit
        super().__init__(f"Reaction egress refused ({audit.status}).")


class EgressUnavailable(RuntimeError):
    def __init__(self, audit: BatchAudit):
        self.audit = audit
        super().__init__("The public reaction source request failed.")


@dataclass(frozen=True)
class ReactionEgressPolicy:
    """Use a frozen public ligand set and the registry's confidential connectivity guard.

    Allowed URLs are taken from the run's public source manifest or index. Ligand
    adapters pass only a declared lookup endpoint and a full standardized identity.
    The policy constructs any structure-bearing URL after classifying the whole batch.
    """

    allow_external_egress: bool = False
    allowed_public_hosts: frozenset[str] = field(default_factory=frozenset)
    public_urls: frozenset[str] = field(default_factory=frozenset, repr=False)
    public_compound_ids: frozenset[str] = field(default_factory=frozenset, repr=False)
    registry: CompoundRegistry | None = field(default=None, repr=False)
    timeout_seconds: float = 30.0
    max_response_bytes: int = 2_000_000

    def __post_init__(self) -> None:
        if type(self.allow_external_egress) is not bool:
            raise ValueError("allow_external_egress must be boolean")
        if not 0 < self.timeout_seconds <= 120 or self.max_response_bytes <= 0:
            raise ValueError("network timeout and response bound must be positive")
        object.__setattr__(self, "allowed_public_hosts", frozenset(self.allowed_public_hosts))
        object.__setattr__(self, "public_urls", frozenset(self.public_urls))
        object.__setattr__(self, "public_compound_ids", frozenset(self.public_compound_ids))

    def _destination(self, url: str, audit: BatchAudit) -> SplitResult:
        refused = EgressRefused(replace(audit, status="destination_refused"))
        if not isinstance(url, str) or url not in self.public_urls or re.search(r"[\\#\x00-\x20\x7f]", url):
            raise refused
        try:
            parts = urlsplit(url)
        except ValueError:
            parts = None
        if parts is None or parts.scheme != "https" or not parts.hostname:
            raise refused
        host = parts.hostname
        if (
            host not in self.allowed_public_hosts
            or not re.fullmatch(r"(?:[a-z0-9](?:[a-z0-9-]*[a-z0-9])?\.)+[a-z][a-z0-9-]*", host)
            or parts.netloc.lower() not in {host, f"{host}:443"}
        ):
            raise refused
        return parts

    def _preflight(self, requests: Sequence[RequestSpec]) -> tuple[tuple[str, ...], BatchAudit]:
        confidential = 0
        unclassified = 0
        for request in requests:
            if isinstance(request, PublicResource):
                continue
            if (
                not isinstance(request, LigandRequest)
                or not isinstance(request.compound_id, str)
                or not INCHIKEY_RE.fullmatch(request.compound_id)
                or self.registry is None
            ):
                unclassified += 1
                continue
            if self.registry.inhouse_compound_ids_on_skeleton(request.compound_id[:14]):
                confidential += 1
            elif request.compound_id not in self.public_compound_ids:
                unclassified += 1
        audit = BatchAudit("authorized", len(requests), confidential, unclassified)
        if not self.allow_external_egress:
            raise EgressRefused(replace(audit, status="disabled"))
        if audit.excluded_count:
            raise EgressRefused(replace(audit, status="excluded_ligands"))
        if not requests:
            raise EgressRefused(replace(audit, status="empty_batch"))

        urls = []
        for request in requests:
            if isinstance(request, PublicResource):
                self._destination(request.url, audit)
                urls.append(request.url)
                continue
            endpoint = self._destination(request.endpoint, audit)
            if not isinstance(request.parameter, str) or not re.fullmatch(
                r"[a-zA-Z][a-zA-Z0-9_]*", request.parameter
            ):
                raise EgressRefused(replace(audit, status="destination_refused"))
            key = request.compound_id[:14] if request.connectivity_only else request.compound_id
            identifier = urlencode({request.parameter: key})
            query = f"{endpoint.query}&{identifier}" if endpoint.query else identifier
            urls.append(endpoint._replace(query=query).geturl())
        return tuple(urls), audit

    def send_batch(
        self, requests: Sequence[RequestSpec], *, sender: Sender | None = None,
    ) -> tuple[tuple[bytes, ...], BatchAudit]:
        """Validate all requests before the first I/O call and block all redirects."""
        urls, audit = self._preflight(tuple(requests))
        transport = sender or _send
        responses = []
        for url in urls:
            try:
                status, body = transport(url, self.timeout_seconds, self.max_response_bytes)
            except (OSError, ValueError):
                status, body = 0, b""
            if 300 <= status <= 399:
                raise EgressRefused(replace(audit, status="redirect_refused"))
            if status != 200 or not isinstance(body, bytes) or len(body) > self.max_response_bytes:
                raise EgressUnavailable(replace(audit, status="source_unavailable"))
            responses.append(body)
        return tuple(responses), audit


class _RejectRedirects(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def _send(url: str, timeout: float, bound: int) -> tuple[int, bytes]:
    request = Request(url, headers={"User-Agent": "bromodomain-triage-reaction-mining/0.1"})
    opener = build_opener(ProxyHandler({}), _RejectRedirects())
    try:
        with opener.open(request, timeout=timeout) as response:
            return response.status, response.read(bound + 1)
    except HTTPError as error:
        with error:
            return error.code, b""
    except URLError:
        return 0, b""
