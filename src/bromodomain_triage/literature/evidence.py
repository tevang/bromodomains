"""Immutable offline receipts for retrieved structure/retraction evidence."""
from __future__ import annotations

import hashlib
import json
import os
from collections.abc import Mapping
from pathlib import Path

from bromodomain_triage.orchestration.errors import ContractError
from bromodomain_triage.orchestration.persistence import atomic_write_json

from .models import RetractionCheck, _sha256
from .structures import StructureVerification


def _response_bytes(response: bytes | Mapping[str, object]) -> bytes:
    # This is the same cached-response encoding used by the verification and
    # retraction adapters, so their recorded response hashes remain reproducible.
    return response if isinstance(response, bytes) else json.dumps(response, sort_keys=True).encode()


class RetrievedEvidenceStore:
    """Content-addressed response bytes plus the typed receipt they produced."""

    def __init__(self, root: str | Path) -> None:
        self.root = Path(root)

    def _save(
        self,
        kind: str,
        response_sha256: str,
        receipt: dict[str, object],
        response: bytes | Mapping[str, object],
    ) -> None:
        _sha256(response_sha256, f"{kind} response digest")
        raw = _response_bytes(response)
        if hashlib.sha256(raw).hexdigest() != response_sha256:
            raise ContractError(f"{kind} response bytes do not match their retrieval receipt")
        directory = self.root / kind / response_sha256
        directory.mkdir(parents=True, exist_ok=True)
        payload_path = directory / "response.bin"
        if payload_path.exists() and payload_path.read_bytes() != raw:
            raise ContractError(f"{kind} content-addressed response substitution refused")
        if not payload_path.exists():
            with payload_path.open("xb") as handle:
                handle.write(raw)
                handle.flush()
                os.fsync(handle.fileno())
        receipt_path = directory / "receipt.json"
        if receipt_path.exists():
            if json.loads(receipt_path.read_text(encoding="utf-8")) != receipt:
                raise ContractError(f"{kind} retrieval receipt substitution refused")
        else:
            atomic_write_json(receipt_path, receipt)

    def _load(self, kind: str, response_sha256: str) -> tuple[dict[str, object], bytes]:
        _sha256(response_sha256, f"{kind} response digest")
        directory = self.root / kind / response_sha256
        try:
            receipt = json.loads((directory / "receipt.json").read_text(encoding="utf-8"))
            raw = (directory / "response.bin").read_bytes()
        except (FileNotFoundError, json.JSONDecodeError, UnicodeDecodeError) as exc:
            raise ContractError(f"{kind} durable retrieval receipt is missing or malformed") from exc
        if not isinstance(receipt, dict) or hashlib.sha256(raw).hexdigest() != response_sha256:
            raise ContractError(f"{kind} durable retrieval receipt digest drift")
        return receipt, raw

    def save_structure_verification(
        self,
        verification: StructureVerification,
        response: bytes | Mapping[str, object],
    ) -> None:
        if verification.method == "independent_ocsr":
            raise ContractError("OCSR agreement has independent reading records, not a database response")
        if verification.response_sha256 is None:
            raise ContractError("database verification receipt needs a response digest")
        self._save(
            "structures", verification.response_sha256,
            verification.to_dict(), response,
        )

    def load_structure_verification(
        self,
        expected: StructureVerification,
    ) -> tuple[StructureVerification, bytes]:
        if expected.method == "independent_ocsr" or expected.response_sha256 is None:
            raise ContractError("database verification receipt is unavailable")
        receipt, raw = self._load("structures", expected.response_sha256)
        stored = StructureVerification.from_dict(receipt)
        if stored != expected:
            raise ContractError("imported structure verification differs from its durable retrieval receipt")
        return stored, raw

    def save_retraction_check(
        self,
        check: RetractionCheck,
        response: bytes | Mapping[str, object],
    ) -> None:
        self._save("retractions", check.response_sha256, check.to_dict(), response)

    def load_retraction_check(self, expected: RetractionCheck) -> tuple[RetractionCheck, bytes]:
        receipt, raw = self._load("retractions", expected.response_sha256)
        stored = RetractionCheck.from_dict(receipt)
        if stored != expected:
            raise ContractError("imported retraction check differs from its durable retrieval receipt")
        return stored, raw


__all__ = ["RetrievedEvidenceStore"]
