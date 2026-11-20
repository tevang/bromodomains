"""Whole-batch, default-deny egress control with safe audit records."""
from __future__ import annotations

import hashlib
import json
import socket
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

from .models import canonical_json, fingerprint

EUROPE_PMC_HOST = "www.ebi.ac.uk"
PUBCHEM_HOST = "pubchem.ncbi.nlm.nih.gov"
CHEMBL_HOST = "www.ebi.ac.uk"
PUBLIC_HOSTS = frozenset({EUROPE_PMC_HOST, PUBCHEM_HOST})
_SECRET_NAMES = frozenset({"secret", "secrets", "password", "passwd", "token", "access_token", "api_key", "authorization", "credentials"})
_STRUCTURE_NAMES = frozenset({"smiles", "raw_smiles", "inchi", "inchikey", "connectivity", "structure", "molblock"})


class EgressRefused(PermissionError):
    """The entire affected external batch was refused before transport."""


class ServiceUnavailable(RuntimeError):
    """A service/cache is unavailable; this is never a zero-evidence result."""


@dataclass(frozen=True)
class ClassifiedPayload:
    """An outer classification applies recursively to every nested derived value."""

    value: object
    classification: str = "unclassified"

    def __post_init__(self) -> None:
        if self.classification not in {"public", "confidential", "unclassified", "secret"}:
            raise ValueError("unknown payload classification")


@dataclass(frozen=True)
class TransportDecision:
    transport_id: str
    origin: str
    allowed_hosts: tuple[str, ...]
    payload_count: int
    request_fingerprint: str

    def safe_trace(self) -> dict[str, object]:
        return {
            "transport_id": self.transport_id,
            "origin": self.origin,
            "allowed_hosts": self.allowed_hosts,
            "payload_count": self.payload_count,
            "request_fingerprint": self.request_fingerprint,
            "status": "authorized",
        }


@dataclass
class EgressPolicy:
    """Exact public HTTPS origins; no wildcards, redirect trust or fallback hosts."""

    allow_external_egress: bool = False
    allowed_public_hosts: tuple[str, ...] = ()
    max_response_bytes: int = 2_000_000
    timeout_seconds: float = 20.0

    def __post_init__(self) -> None:
        if not isinstance(self.allow_external_egress, bool):
            raise ValueError("allow_external_egress must be boolean")
        self.allowed_public_hosts = tuple(sorted(set(self.allowed_public_hosts)))
        unknown = set(self.allowed_public_hosts) - PUBLIC_HOSTS
        if unknown:
            raise ValueError("only exact declared public chemistry/literature hosts are supported")
        if not 1 <= self.max_response_bytes <= 20_000_000:
            raise ValueError("response bound must be between 1 and 20,000,000 bytes")
        if not 0 < self.timeout_seconds <= 120:
            raise ValueError("network timeout must be between 0 and 120 seconds")

    @staticmethod
    def _assert_no_sensitive_nested_values(value: object, path: str = "payload") -> None:
        if isinstance(value, Mapping):
            for key, item in value.items():
                name = str(key).casefold()
                if name in _SECRET_NAMES:
                    raise EgressRefused("whole batch refused: prohibited credential field")
                if name == "classification" and item != "public":
                    raise EgressRefused("whole batch refused: non-public nested payload")
                EgressPolicy._assert_no_sensitive_nested_values(item, f"{path}.{name}")
        elif isinstance(value, (list, tuple, set, frozenset)):
            for item in value:
                EgressPolicy._assert_no_sensitive_nested_values(item, path)

    def preflight(self, url: str, payloads: Sequence[ClassifiedPayload]) -> TransportDecision:
        """Validate all records and derived lookup keys before the first I/O call."""
        if not payloads:
            raise EgressRefused("whole batch refused: no explicitly classified payloads")
        # Refuse before parsing/constructing a URL whose query may itself contain
        # confidential connectivity. The exception never includes payload or URL text.
        if not self.allow_external_egress:
            raise EgressRefused("whole batch refused: external egress is disabled")
        for payload in payloads:
            if payload.classification != "public":
                raise EgressRefused("whole batch refused: confidential or unclassified content/connectivity")
            self._assert_no_sensitive_nested_values(payload.value)
        parts = urlsplit(url)
        host = (parts.hostname or "").rstrip(".").casefold()
        if (
            parts.scheme != "https"
            or not host
            or host not in self.allowed_public_hosts
            or parts.username is not None
            or parts.password is not None
            or parts.port not in (None, 443)
            or parts.fragment
        ):
            raise EgressRefused("whole batch refused: destination is not an exact authorized public HTTPS origin")
        origin = f"https://{host}"
        return TransportDecision(
            transport_id="transport-" + fingerprint({"origin": origin, "url": url, "count": len(payloads)})[:24],
            origin=origin,
            allowed_hosts=self.allowed_public_hosts,
            payload_count=len(payloads),
            # URL is hashed, never copied: it can contain a public structure lookup key.
            request_fingerprint=fingerprint({"url": url, "payloads": [canonical_json(p.value) for p in payloads]}),
        )

    def engine_endpoint(self, endpoint: str | None, payloads: Sequence[ClassifiedPayload]) -> TransportDecision | None:
        """Network engines use the same boundary; a local executable needs no transport."""
        if endpoint is None or endpoint in {"", "local"}:
            return None
        if urlsplit(endpoint).scheme == "http":
            raise EgressRefused("network engine refused: plain HTTP is never authorized")
        return self.preflight(endpoint, payloads)

    def send_bytes(
        self,
        url: str,
        payloads: Sequence[ClassifiedPayload],
        sender: Callable[[str, float, int], tuple[int, Mapping[str, str], bytes]] | None = None,
    ) -> tuple[bytes, TransportDecision]:
        """Preflight once, then perform one bounded request with no alternate service."""
        decision = self.preflight(url, payloads)
        sender = sender or _urllib_sender
        try:
            status, headers, body = sender(url, self.timeout_seconds, self.max_response_bytes)
        except EgressRefused:
            raise
        except (OSError, HTTPError, URLError, socket.timeout) as exc:
            raise ServiceUnavailable("public service unavailable") from exc
        if status != 200:
            raise ServiceUnavailable(f"public service returned status {status}")
        if len(body) > self.max_response_bytes:
            raise ServiceUnavailable("public service response exceeded configured bound")
        return body, decision


def _urllib_sender(url: str, timeout: float, bound: int) -> tuple[int, Mapping[str, str], bytes]:
    request = Request(url, headers={"Accept": "application/json, application/xml, application/pdf"}, method="GET")
    with urlopen(request, timeout=timeout) as response:  # noqa: S310 - EgressPolicy.preflight owns exact-origin control.
        final_url = response.geturl()
        initial = urlsplit(url)
        final = urlsplit(final_url)
        if (final.scheme, (final.hostname or "").casefold(), final.port) != (
            initial.scheme, (initial.hostname or "").casefold(), initial.port
        ):
            raise EgressRefused("redirect to another origin refused")
        body = response.read(bound + 1)
        return int(response.status), dict(response.headers), body


def safe_public_trace(value: object) -> object:
    """Recursively remove content/structure-bearing fields from traces and errors."""
    if isinstance(value, Mapping):
        result: dict[str, object] = {}
        for key, item in value.items():
            name = str(key)
            folded = name.casefold()
            if folded in _SECRET_NAMES:
                result[name] = "[redacted]"
            elif folded in _STRUCTURE_NAMES or folded in {"content", "content_bytes", "excerpt", "raw_output", "url", "query"}:
                result[name + "_sha256"] = fingerprint(item)
            else:
                result[name] = safe_public_trace(item)
        return result
    if isinstance(value, (list, tuple)):
        return [safe_public_trace(item) for item in value]
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return {"type": type(value).__name__, "sha256": fingerprint(repr(value))}


__all__ = [
    "CHEMBL_HOST", "ClassifiedPayload", "EUROPE_PMC_HOST", "EgressPolicy", "EgressRefused",
    "PUBLIC_HOSTS", "PUBCHEM_HOST", "ServiceUnavailable", "TransportDecision", "safe_public_trace",
]
