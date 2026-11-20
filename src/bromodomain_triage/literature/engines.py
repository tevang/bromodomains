"""Separately installed immutable-revision engine manifests and handshakes.

No BioMiner/MARCUS implementation, model, weights or substitute extractor lives in
this repository.  All engine processes use argument vectors with ``shell=False``.
"""
from __future__ import annotations

import json
import os
import selectors
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Callable, Mapping

from bromodomain_triage.orchestration.errors import ContractError

from .models import LiteratureDocument, REVISION_RE, SEMVER_RE, _nonempty, _sha256

ENGINE_HANDSHAKE_SCHEMA = "literature.engine-handshake.v1"
BIOMINER_INVOCATION = "biominer.pdf-arguments.v1"
BIOMINER_OUTPUT = "biominer.tabular-candidates.v1"
OCSR_INVOCATION = "marcus-compatible.ocsr-arguments.v1"
OCSR_OUTPUT = "marcus-compatible.depiction-smiles.v1"


@dataclass(frozen=True)
class EngineManifest(LiteratureDocument):
    distribution: str
    engine_kind: str
    engine_version: str
    source_revision: str
    repository_url: str
    code_license: str
    install_root: str
    entry_point: str
    invocation_schema: str
    output_schema: str
    configuration_sha256: str
    test_double: bool = False
    network_endpoint: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        for name in (
            "distribution", "engine_version", "source_revision", "repository_url",
            "code_license", "install_root", "entry_point", "invocation_schema", "output_schema",
        ):
            _nonempty(getattr(self, name), f"engine {name}")
        if self.engine_kind not in {"biominer", "ocsr"}:
            raise ContractError("engine_kind must be biominer or ocsr")
        if self.engine_kind == "biominer" and self.distribution != "BioMiner":
            raise ContractError("the BioMiner engine kind requires distribution=BioMiner")
        if self.engine_kind == "ocsr" and "marcus" not in self.distribution.casefold():
            raise ContractError("OCSR engines must declare a named MARCUS-compatible distribution")
        if SEMVER_RE.fullmatch(self.engine_version) is None:
            raise ContractError("engine semantic version is required")
        if REVISION_RE.fullmatch(self.source_revision) is None:
            raise ContractError("engine source_revision must be a full immutable hexadecimal revision")
        if not self.repository_url.startswith("https://"):
            raise ContractError("engine repository/source URL must be HTTPS")
        if not Path(self.install_root).is_absolute():
            raise ContractError("engine install_root must be absolute and separately installed")
        path = PurePosixPath(self.entry_point)
        if path.is_absolute() or ".." in path.parts or not path.parts:
            raise ContractError("engine entry_point must be a safe install-root-relative path")
        if self.invocation_schema != (BIOMINER_INVOCATION if self.engine_kind == "biominer" else OCSR_INVOCATION):
            raise ContractError("engine invocation schema does not match its distribution kind")
        if self.output_schema != (BIOMINER_OUTPUT if self.engine_kind == "biominer" else OCSR_OUTPUT):
            raise ContractError("engine output schema does not match its distribution kind")
        _sha256(self.configuration_sha256, "engine configuration_sha256")
        if not isinstance(self.test_double, bool):
            raise ContractError("engine test_double must be boolean")

    @property
    def executable(self) -> Path:
        return Path(self.install_root) / Path(*PurePosixPath(self.entry_point).parts)

    @property
    def identity(self) -> dict[str, str]:
        return {
            "distribution": self.distribution,
            "version": self.engine_version,
            "source_revision": self.source_revision,
            "manifest_sha256": self.fingerprint,
        }


@dataclass(frozen=True)
class EngineAvailability:
    status: str
    reason: str
    handshake_sha256: str | None = None

    def __post_init__(self) -> None:
        if self.status not in {"available", "unavailable", "failed"}:
            raise ValueError("unknown engine availability status")
        if self.status == "available" and self.handshake_sha256 is None:
            raise ValueError("available engine needs authenticated handshake digest")
        if self.status != "available" and self.handshake_sha256 is not None:
            raise ValueError("failed/unavailable engine has no successful handshake")


def _bounded_process(
    argv: list[str],
    *,
    timeout: float,
    output_bound: int,
    cwd: Path | None = None,
) -> subprocess.CompletedProcess[bytes]:
    """Drain both pipes concurrently and kill immediately when either is oversize."""
    with subprocess.Popen(
        argv,
        cwd=cwd,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        shell=False,
        bufsize=0,
    ) as process:
        assert process.stdout is not None and process.stderr is not None
        streams = (process.stdout, process.stderr)
        descriptors = tuple(stream.fileno() for stream in streams)
        captured = {descriptor: bytearray() for descriptor in descriptors}
        with selectors.DefaultSelector() as selector:
            for stream in streams:
                os.set_blocking(stream.fileno(), False)
                selector.register(stream, selectors.EVENT_READ)
            deadline = time.monotonic() + timeout
            try:
                while selector.get_map():
                    remaining_time = deadline - time.monotonic()
                    if remaining_time <= 0:
                        process.kill()
                        process.wait()
                        raise subprocess.TimeoutExpired(argv, timeout)
                    events = selector.select(remaining_time)
                    for key, _ in events:
                        stream = key.fileobj
                        descriptor = stream.fileno()
                        try:
                            chunk = os.read(descriptor, 64 * 1024)
                        except BlockingIOError:
                            continue
                        if not chunk:
                            selector.unregister(stream)
                            continue
                        buffer = captured[descriptor]
                        # One excess byte retains the existing typed-bound check
                        # without buffering an unbounded or malicious stream.
                        capacity = max(0, output_bound + 1 - len(buffer))
                        if capacity:
                            buffer.extend(chunk[:capacity])
                        if len(buffer) > output_bound and process.poll() is None:
                            process.kill()
            except BaseException:
                if process.poll() is None:
                    process.kill()
                process.wait()
                raise
        try:
            returncode = process.wait(timeout=max(0.0, deadline - time.monotonic()))
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
            raise
    return subprocess.CompletedProcess(
        argv, returncode, bytes(captured[descriptors[0]]), bytes(captured[descriptors[1]]),
    )


def _handshake(argv: list[str], timeout: float, output_bound: int) -> subprocess.CompletedProcess[bytes]:
    return _bounded_process(argv, timeout=timeout, output_bound=output_bound)


def validate_external_engine(
    manifest: EngineManifest,
    *,
    timeout_seconds: float = 10.0,
    output_bound: int = 65_536,
    runner: Callable[..., subprocess.CompletedProcess[bytes]] = _handshake,
) -> EngineAvailability:
    """Perform actual version/revision/schema/license handshakes before extraction."""
    if manifest.test_double:
        return EngineAvailability("failed", "test_double_cannot_validate_production_engine")
    if manifest.code_license != "MIT":
        return EngineAvailability("failed", "proprietary_or_unknown_engine_code_license")
    if manifest.network_endpoint is not None:
        return EngineAvailability("failed", "network_engine_endpoint_requires_separate_egress_preflight")
    executable = manifest.executable
    try:
        if not Path(manifest.install_root).is_dir() or not executable.is_file():
            return EngineAvailability("unavailable", "engine_not_installed")
        resolved_root = Path(manifest.install_root).resolve()
        resolved_executable = executable.resolve()
        if resolved_root not in resolved_executable.parents:
            return EngineAvailability("failed", "engine_entry_point_escapes_install_root")
    except OSError:
        return EngineAvailability("unavailable", "engine_install_unreadable")
    argv = [str(resolved_executable), "--literature-engine-handshake"]
    try:
        completed = runner(argv, timeout_seconds, output_bound)
    except (FileNotFoundError, PermissionError):
        return EngineAvailability("unavailable", "engine_executable_unavailable")
    except (subprocess.TimeoutExpired, OSError):
        return EngineAvailability("failed", "engine_handshake_timeout_or_io_failure")
    if len(completed.stdout) > output_bound or len(completed.stderr) > output_bound:
        return EngineAvailability("failed", "engine_handshake_output_exceeded_bound")
    if completed.returncode != 0:
        return EngineAvailability("failed", "engine_handshake_failed")
    try:
        receipt = json.loads(completed.stdout)
    except (UnicodeDecodeError, json.JSONDecodeError):
        return EngineAvailability("failed", "engine_handshake_malformed")
    expected = {
        "schema": ENGINE_HANDSHAKE_SCHEMA,
        "distribution": manifest.distribution,
        "version": manifest.engine_version,
        "source_revision": manifest.source_revision,
        "code_license": "MIT",
        "invocation_schema": manifest.invocation_schema,
        "output_schema": manifest.output_schema,
    }
    if receipt != expected:
        # Includes revision/version/license/schema drift; no extraction fallback.
        return EngineAvailability("failed", "engine_handshake_identity_revision_or_schema_mismatch")
    from .models import fingerprint
    return EngineAvailability("available", "validated", fingerprint(receipt))


class BioMinerEngine:
    """Pinned local BioMiner PDF command and strict candidate-only TSV adapter."""

    def __init__(
        self,
        manifest: EngineManifest,
        work_root: str | Path,
        *,
        timeout_seconds: float = 300.0,
        output_bound: int = 10_000_000,
        process_runner: Callable[..., subprocess.CompletedProcess[bytes]] | None = None,
        handshake_runner: Callable[..., subprocess.CompletedProcess[bytes]] = _handshake,
    ) -> None:
        if manifest.engine_kind != "biominer":
            raise ValueError("BioMinerEngine requires a BioMiner manifest")
        self.manifest = manifest
        self.work_root = Path(work_root)
        self.timeout_seconds = timeout_seconds
        self.output_bound = output_bound
        self.process_runner = process_runner or _biominer_process
        self.handshake_runner = handshake_runner

    def _batch(self, run_id: str, status: str, reason: str | None = None) -> "AcquisitionBatch":
        from .models import AcquisitionBatch
        return AcquisitionBatch(
            batch_id="batch-" + run_id,
            run_id=run_id,
            tool="literature-acquisition",
            status=status,
            reason=reason,
        )

    def extract(self, source: "SourceDocument", content: bytes) -> "AcquisitionBatch":
        from .models import AcquisitionBatch, ExtractionCandidate, fingerprint
        from .sources import sha256_bytes

        run_id = "biominer-" + fingerprint({
            "source": source.snapshot_fingerprint,
            "manifest": self.manifest.fingerprint,
            "invocation": self.manifest.invocation_schema,
        })[:24]
        if content_form_unsupported(source):
            return self._batch(run_id, "refused", "biominer_requires_exact_pdf_snapshot_no_xml_conversion")
        if sha256_bytes(content) != source.content_sha256 or len(content) != source.byte_count:
            return self._batch(run_id, "failed", "source_bytes_do_not_match_admitted_snapshot")
        availability = validate_external_engine(
            self.manifest,
            timeout_seconds=min(self.timeout_seconds, 30.0),
            runner=self.handshake_runner,
        )
        if availability.status != "available":
            return self._batch(run_id, availability.status, availability.reason)
        run_dir = self.work_root / run_id
        run_dir.mkdir(parents=True, exist_ok=True)
        input_path = run_dir / "input.pdf"
        output_path = run_dir / "candidates.tsv"
        receipt_path = run_dir / "engine-run.json"
        if input_path.exists() and (not input_path.is_file() or input_path.read_bytes() != content):
            return self._batch(run_id, "failed", "isolated_run_input_substitution")
        if receipt_path.exists():
            try:
                receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
                output = output_path.read_bytes()
            except (OSError, json.JSONDecodeError):
                return self._batch(run_id, "failed", "engine_run_receipt_or_output_unavailable")
            if not self._valid_receipt(receipt, source, output, availability, run_id):
                return self._batch(run_id, "failed", "engine_run_receipt_authentication_failed")
            return self._adapt(source, output, run_id, receipt)
        if output_path.exists():
            return self._batch(run_id, "failed", "unauthenticated_preexisting_engine_output")
        if not input_path.exists():
            input_path.write_bytes(content)
        argv = [
            str(self.manifest.executable.resolve()),
            "--pdf", str(input_path.resolve()),
            "--output", str(output_path.resolve()),
            "--configuration-sha256", self.manifest.configuration_sha256,
        ]
        try:
            completed = self.process_runner(
                argv,
                cwd=run_dir,
                timeout=self.timeout_seconds,
                output_bound=self.output_bound,
            )
        except subprocess.TimeoutExpired:
            return self._batch(run_id, "failed", "engine_invocation_timeout")
        except OSError:
            return self._batch(run_id, "failed", "engine_invocation_io_failure")
        if len(completed.stdout) > self.output_bound or len(completed.stderr) > self.output_bound:
            return self._batch(run_id, "failed", "engine_standard_output_exceeded_bound")
        if completed.returncode != 0 or not output_path.is_file():
            return self._batch(run_id, "failed", "engine_invocation_failed_no_candidate_claim")
        output = output_path.read_bytes()
        if len(output) > self.output_bound:
            return self._batch(run_id, "failed", "engine_tabular_output_exceeded_bound")
        receipt = {
            "schema": "literature.engine-run.v1",
            "engine_run_id": run_id,
            "engine": self.manifest.identity,
            "source_content_sha256": source.content_sha256,
            "source_snapshot_fingerprint": source.snapshot_fingerprint,
            "raw_input_sha256": sha256_bytes(content),
            "raw_output_sha256": sha256_bytes(output),
            "handshake_sha256": availability.handshake_sha256,
            "argv_schema": self.manifest.invocation_schema,
        }
        from bromodomain_triage.orchestration.persistence import atomic_write_json
        atomic_write_json(receipt_path, receipt)
        return self._adapt(source, output, run_id, receipt)

    def _valid_receipt(
        self, receipt: object, source: "SourceDocument", output: bytes,
        availability: EngineAvailability, run_id: str,
    ) -> bool:
        from .sources import sha256_bytes
        expected = {
            "schema": "literature.engine-run.v1",
            "engine_run_id": run_id,
            "source_content_sha256": source.content_sha256,
            "source_snapshot_fingerprint": source.snapshot_fingerprint,
            "raw_input_sha256": source.content_sha256,
            "raw_output_sha256": sha256_bytes(output),
            "handshake_sha256": availability.handshake_sha256,
            "argv_schema": self.manifest.invocation_schema,
        }
        return isinstance(receipt, Mapping) and all(
            receipt.get(key) == value for key, value in expected.items()
        ) and receipt.get("engine") == self.manifest.identity

    def _adapt(self, source: "SourceDocument", output: bytes, run_id: str, receipt: Mapping[str, object]) -> "AcquisitionBatch":
        import csv
        import io
        from .models import AcquisitionBatch, ExtractionCandidate, SourceLocation, fingerprint
        try:
            text = output.decode("utf-8")
            reader = csv.DictReader(io.StringIO(text), delimiter="\t")
            required = (
                "protein", "ligand", "assay_method", "assay_observable", "relation",
                "value", "units", "outcome", "threshold_value", "threshold_comparator",
                "raw_smiles", "depiction_sha256", "section", "paragraph", "table",
                "page", "figure", "region", "excerpt",
            )
            if reader.fieldnames != list(required):
                raise ContractError("BioMiner output columns do not match the pinned bounded tabular schema")
            candidates = []
            for raw in reader:
                if None in raw or any(value is None for value in raw.values()):
                    raise ContractError("BioMiner tabular row has missing/extra fields")
                location = SourceLocation(
                    section=raw["section"] or None,
                    paragraph=int(raw["paragraph"]) if raw["paragraph"] else None,
                    table=raw["table"] or None,
                    page=int(raw["page"]) if raw["page"] else None,
                    figure=raw["figure"] or None,
                    region=raw["region"] or None,
                    excerpt=(raw["excerpt"] or None) if source.excerpt_permitted else None,
                )
                if raw["excerpt"] and not source.excerpt_permitted:
                    raise ContractError("engine excerpt storage is prohibited by source terms")
                candidates.append(ExtractionCandidate(
                    doi=source.doi,
                    source_content_sha256=source.content_sha256,
                    source_version=source.version,
                    source_snapshot_fingerprint=source.snapshot_fingerprint,
                    protein=raw["protein"],
                    ligand=raw["ligand"],
                    raw_smiles=raw["raw_smiles"] or None,
                    depiction_sha256=raw["depiction_sha256"] or None,
                    assay_method=raw["assay_method"],
                    assay_observable=raw["assay_observable"],
                    relation=raw["relation"] or None,
                    value=float(raw["value"]) if raw["value"] else None,
                    units=raw["units"] or None,
                    outcome=raw["outcome"] if raw["outcome"] in {"active", "inactive", "inconclusive"} else "inconclusive",
                    source_outcome=raw["outcome"] or None,
                    threshold_value=float(raw["threshold_value"]) if raw["threshold_value"] else None,
                    threshold_comparator=raw["threshold_comparator"] or None,
                    location=location,
                    engine_name=self.manifest.distribution,
                    engine_version=self.manifest.engine_version,
                    engine_revision=self.manifest.source_revision,
                    engine_run_id=run_id,
                    engine_manifest_sha256=self.manifest.fingerprint,
                    raw_input_sha256=source.content_sha256,
                    raw_output_sha256=receipt["raw_output_sha256"],
                ))
        except (csv.Error, UnicodeDecodeError, ValueError, TypeError, ContractError) as exc:
            return AcquisitionBatch(
                batch_id="batch-" + run_id,
                run_id=run_id,
                tool="literature-acquisition",
                status="failed",
                reason="engine_tabular_output_validation_failed",
                trace_fingerprints=(fingerprint(receipt),),
            )
        return AcquisitionBatch(
            batch_id="batch-" + run_id,
            run_id=run_id,
            tool="literature-acquisition",
            status="completed" if candidates else "completed_empty",
            candidates=tuple(candidates),
            trace_fingerprints=(fingerprint(receipt),),
        )


def content_form_unsupported(source: "SourceDocument") -> bool:
    return source.content_form != "pdf" or source.media_type != "application/pdf"


def _biominer_process(argv: list[str], *, cwd: Path, timeout: float, output_bound: int) -> subprocess.CompletedProcess[bytes]:
    return _bounded_process(argv, cwd=cwd, timeout=timeout, output_bound=output_bound)


__all__ = [
    "BIOMINER_INVOCATION", "BIOMINER_OUTPUT", "ENGINE_HANDSHAKE_SCHEMA", "BioMinerEngine",
    "EngineAvailability", "EngineManifest", "OCSR_INVOCATION", "OCSR_OUTPUT",
    "validate_external_engine",
]
