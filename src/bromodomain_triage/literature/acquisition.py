"""Candidate-only acquisition, OCSR result adaptation, and safe child traces."""
from __future__ import annotations

import hashlib
import json
import subprocess
from dataclasses import dataclass
from typing import Callable, Mapping

from bromodomain_triage.orchestration.errors import AuthorizationError, ContractError

from .engines import BioMinerEngine, EngineManifest, validate_external_engine
from .models import (
    AcquisitionBatch,
    ExtractionCandidate,
    LiteratureDocument,
    SourceDocument,
    fingerprint,
)
from .network import safe_public_trace


@dataclass(frozen=True)
class OCSRReading(LiteratureDocument):
    distribution: str
    engine_version: str
    source_revision: str
    manifest_sha256: str
    engine_run_id: str
    source_content_sha256: str
    depiction_sha256: str
    depiction_region: str
    raw_smiles: str
    raw_output_sha256: str

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (
            "distribution", "engine_version", "source_revision", "engine_run_id",
            "depiction_region", "raw_smiles",
        ):
            value = getattr(self, name)
            if not isinstance(value, str) or not value.strip():
                raise ContractError(f"OCSR {name} must be non-empty")
        for name in ("manifest_sha256", "source_content_sha256", "depiction_sha256", "raw_output_sha256"):
            value = getattr(self, name)
            if not isinstance(value, str) or len(value) != 64 or any(char not in "0123456789abcdef" for char in value):
                raise ContractError(f"OCSR {name} must be SHA-256")


@dataclass(frozen=True)
class OCSRResult:
    status: str
    reading: OCSRReading | None = None
    reason: str | None = None


class OCSRResultAdapter:
    """Validate output of an independent MARCUS-compatible engine, never synthesize SMILES."""

    def read_cached(
        self,
        manifest: EngineManifest,
        raw_result: bytes,
        *,
        engine_run_id: str,
        expected: ExtractionCandidate,
        handshake_runner: Callable[..., subprocess.CompletedProcess[bytes]] | None = None,
    ) -> OCSRResult:
        if manifest.engine_kind != "ocsr":
            return OCSRResult("refused", reason="manifest_is_not_marcus_compatible_ocsr")
        kwargs = {} if handshake_runner is None else {"runner": handshake_runner}
        availability = validate_external_engine(manifest, **kwargs)
        if availability.status != "available":
            return OCSRResult(availability.status, reason=availability.reason)
        if expected.depiction_sha256 is None:
            return OCSRResult("refused", reason="candidate_has_no_source_bound_depiction")
        try:
            payload = json.loads(raw_result)
            if not isinstance(payload, Mapping):
                raise ValueError("not an object")
            required = {
                "schema", "distribution", "engine_version", "source_revision",
                "source_content_sha256", "depiction_sha256", "depiction_region", "raw_smiles",
            }
            if set(payload) != required or payload["schema"] != "literature.ocsr-result.v1":
                raise ValueError("wrong OCSR result schema")
            reading = OCSRReading(
                distribution=str(payload["distribution"]),
                engine_version=str(payload["engine_version"]),
                source_revision=str(payload["source_revision"]),
                manifest_sha256=manifest.fingerprint,
                engine_run_id=engine_run_id,
                source_content_sha256=str(payload["source_content_sha256"]),
                depiction_sha256=str(payload["depiction_sha256"]),
                depiction_region=str(payload["depiction_region"]),
                raw_smiles=str(payload["raw_smiles"]),
                raw_output_sha256=hashlib.sha256(raw_result).hexdigest(),
            )
        except (UnicodeDecodeError, json.JSONDecodeError, ValueError, TypeError, ContractError):
            return OCSRResult("failed", reason="malformed_ocsr_result")
        if (
            reading.distribution != manifest.distribution
            or reading.engine_version != manifest.engine_version
            or reading.source_revision != manifest.source_revision
            or reading.source_content_sha256 != expected.source_content_sha256
            or reading.depiction_sha256 != expected.depiction_sha256
            or reading.depiction_region != expected.location.depiction_region
        ):
            return OCSRResult("failed", reason="ocsr_engine_identity_or_depiction_mismatch")
        return OCSRResult("completed", reading=reading)


@dataclass(frozen=True)
class AcquisitionTrace(LiteratureDocument):
    trace_id: str
    run_id: str
    parent_run_id: str
    tool: str
    adapter_version: str
    phase: str
    status: str
    input_fingerprint: str
    output_fingerprint: str | None = None
    refusal_fingerprint: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.phase != "acquisition":
            raise ContractError("literature acquisition trace phase must be acquisition")
        if self.tool != "literature-acquisition" or self.adapter_version != "1.0.0":
            raise ContractError("literature acquisition registry binding drift")
        if self.status not in {"completed", "zero_rows", "failed", "refused", "unavailable"}:
            raise ContractError("unknown acquisition child trace status")

    @classmethod
    def from_batch(cls, batch: AcquisitionBatch, *, parent_run_id: str) -> "AcquisitionTrace":
        status = {"completed": "completed", "completed_empty": "zero_rows"}.get(batch.status, batch.status)
        refusal = None if batch.reason is None else fingerprint({"reason_code": batch.reason})
        logical = {
            "run_id": batch.run_id, "parent_run_id": parent_run_id,
            "tool": batch.tool, "status": status,
            "input": source_input_fingerprint(batch),
            "output": batch.content_fingerprint,
        }
        return cls(
            trace_id="trace-" + fingerprint(logical)[:24],
            run_id=batch.run_id,
            parent_run_id=parent_run_id,
            tool=batch.tool,
            adapter_version="1.0.0",
            phase="acquisition",
            status=status,
            input_fingerprint=source_input_fingerprint(batch),
            output_fingerprint=None if batch.status in {"failed", "refused", "unavailable"} else batch.content_fingerprint,
            refusal_fingerprint=refusal,
        )


def source_input_fingerprint(batch: AcquisitionBatch) -> str:
    """Input identity without raw source candidates or payload text."""
    return fingerprint({
        "schema_version": batch.schema_version,
        "run_id": batch.run_id,
        "tool": batch.tool,
        "candidate_count": len(batch.candidates),
        "reason_code": batch.reason,
    })


class LiteratureAcquisitionAdapter:
    """Small explicit-scope supervisor adapter with no ledger or chemistry writer."""

    tool_name = "literature-acquisition"
    adapter_version = "1.0.0"
    phase = "acquisition"
    input_schema = "literature.acquisition-input.v1"
    output_schema = "literature.candidate-batch.v1"
    egress = True

    def __init__(self, engine: BioMinerEngine) -> None:
        self.engine = engine

    def acquire(self, source: SourceDocument, content: bytes, *, parent_run_id: str) -> tuple[AcquisitionBatch, AcquisitionTrace]:
        batch = self.engine.extract(source, content)
        trace = AcquisitionTrace.from_batch(batch, parent_run_id=parent_run_id)
        return batch, trace

    def acquire_registered(
        self,
        registry: "ToolRegistry",
        source: SourceDocument,
        content: bytes,
        *,
        parent_run_id: str,
    ) -> tuple[AcquisitionBatch, AcquisitionTrace, dict[str, object]]:
        """Resolve the closed static declaration before any engine invocation."""
        tool = registry.resolve(self.tool_name, phase=self.phase, adapter_version=self.adapter_version)
        expected = {
            "input_schema": self.input_schema,
            "output_schema": self.output_schema,
            "egress": self.egress,
        }
        if any(getattr(tool.definition, name) != value for name, value in expected.items()):
            raise ContractError("literature acquisition declaration differs from adapter")
        batch, trace = self.acquire(source, content, parent_run_id=parent_run_id)
        record = {
            **self.manifest_record(batch, trace),
            "registry_version": registry.registry_version,
            "registry_fingerprint": registry.fingerprint_for(self.tool_name),
            "declared_tool": tool.name,
        }
        return batch, trace, record

    def manifest_record(self, batch: AcquisitionBatch, trace: AcquisitionTrace) -> dict[str, object]:
        return safe_public_trace({
            "tool": self.tool_name,
            "adapter_version": self.adapter_version,
            "phase": self.phase,
            "input_schema": self.input_schema,
            "output_schema": self.output_schema,
            "egress": self.egress,
            "child": trace.to_dict(),
            "batch_status": batch.status,
            "batch_content_fingerprint": batch.content_fingerprint,
            # Candidate structures/raw source content deliberately omitted.
        })


class CandidateOnlyWorker:
    """Compatibility guard proving accidental direct publication is denied."""

    def __init__(self, batch: AcquisitionBatch) -> None:
        self.batch = batch
        self.refused_attempt_fingerprints: list[str] = []

    def _refuse(self, operation: str, payload: object = None) -> None:
        self.refused_attempt_fingerprints.append(fingerprint({"operation": operation, "payload": payload}))
        raise AuthorizationError("literature acquisition is candidate-only; coordinator publication required")

    def append(self, rows: object = ()) -> None:
        self._refuse("ledger.append", rows)

    def publish(self, rows: object = ()) -> None:
        self._refuse("coordinator.publish", rows)

    def curate(self, source_form: object = "") -> None:
        self._refuse("chemistry_registry.curate", source_form)

    def atomic(self) -> None:
        self._refuse("ledger.atomic")


__all__ = [
    "AcquisitionTrace", "CandidateOnlyWorker", "LiteratureAcquisitionAdapter", "OCSRReading",
    "OCSRResult", "OCSRResultAdapter",
]
