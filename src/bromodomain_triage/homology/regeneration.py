"""Deterministic production composition and committed-artefact verification.

The reference manifest and transfer records are produced by the existing public
coordinate-aware builders. This module is the single composition point for
writing them with the alignment, projection, identity, and calibration stores;
it does not retrieve coordinates or invent calibration observations.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

from bromodomain_triage.targets.seed import load_seed

from .alignment import (
    build_curated_family_alignment,
    build_identity_report,
    write_family_alignment,
    write_identity_report,
)
from .artefacts import (
    awaiting_calibration_status,
    atomic_write_text,
    canonical_json,
    read_json,
    read_jsonl,
    sha256_bytes,
    sha256_text,
    validate_family_alignment,
    validate_pocket_projection,
    validate_reference_manifest,
    validate_transfer_record,
)
from .calibration import write_calibration_status
from .errors import ArtefactValidationError
from .pocket import select_experimental_reference, write_reference_manifest
from .projection import project_domains, write_pocket_projection
from .transfer import residue_differences, sequence_components, write_transfer_records

CORE_FILENAMES = (
    "family_alignment.fasta",
    "family_alignment.json",
    "reference_manifest.json",
    "pocket_projections.json",
    "whole_domain_identity_report.json",
    "calibration_status.json",
)
TRANSFER_FILENAME = "transfer_records.jsonl"


def _stage_artefacts(
    staging: Path,
    reference_manifest: Mapping[str, Any],
    transfer_records: Iterable[Mapping[str, Any]] | None,
) -> tuple[dict, dict, dict[str, bytes]]:
    family = build_curated_family_alignment()
    projection = project_domains(family, reference_manifest)
    identity = build_identity_report(load_seed().records)
    write_family_alignment(family, staging)
    write_reference_manifest(reference_manifest, staging / "reference_manifest.json")
    write_pocket_projection(projection, staging / "pocket_projections.json")
    write_identity_report(identity, staging / "whole_domain_identity_report.json")
    write_calibration_status(
        awaiting_calibration_status(), staging / "calibration_status.json"
    )
    if transfer_records is not None:
        write_transfer_records(transfer_records, staging / TRANSFER_FILENAME)
    names = CORE_FILENAMES + ((TRANSFER_FILENAME,) if transfer_records is not None else ())
    payloads = {name: (staging / name).read_bytes() for name in names}
    return family, projection, payloads


def _projection_rows(document: Mapping[str, Any]) -> dict[str, Mapping[str, Any]]:
    return {row["target_domain_id"]: row for row in document["projections"]}


def _verify_transfer_links(
    records: Iterable[Mapping[str, Any]],
    projection: Mapping[str, Any],
) -> None:
    rows = _projection_rows(projection)
    expected = {
        "rule_version": projection["rule_version"],
        "family_alignment_sha256": projection["family_alignment_sha256"],
        "reference_manifest_sha256": projection["reference_manifest_sha256"],
        "reference_target_domain_id": projection["reference_target_domain_id"],
    }
    for record in records:
        validate_transfer_record(record)
        links = record["pocket_projection"]
        for field, value in expected.items():
            if links[field] != value:
                raise ArtefactValidationError(
                    f"transfer record {record['record_hash']}: stale/tampered projection {field}"
                )
        source = rows[record["source_target"]["target_domain_id"]]
        target = rows[record["claimed_target"]["target_domain_id"]]
        for field, row, key in (
            ("source_projection_sha256", source, "source_target"),
            ("claimed_projection_sha256", target, "claimed_target"),
        ):
            expected_hash = sha256_text(canonical_json(row))
            if links[field] != expected_hash:
                raise ArtefactValidationError(
                    f"transfer record {record['record_hash']}: stale/tampered {field}"
                )
        if record["sequence"] != sequence_components(source, target):
            raise ArtefactValidationError(
                f"transfer record {record['record_hash']}: sequence contradicts committed projection"
            )
        if record["differences"] != residue_differences(source, target):
            raise ArtefactValidationError(
                f"transfer record {record['record_hash']}: differences contradict committed projection"
            )


def regenerate_artefacts(
    reference_manifest: Mapping[str, Any] | None = None,
    output_directory: str | Path = "data/homology",
    *,
    transfer_records: Iterable[Mapping[str, Any]] | None = None,
    reference_records: Iterable[Mapping[str, object]] | None = None,
    mmcif_loader: Callable[[str], tuple[str, Mapping[str, object]]] | None = None,
) -> dict[str, str]:
    """Write one deterministic production set through the existing validators.

    Pass either an already validated ``reference_manifest`` or committed ALY
    ``reference_records`` plus an injected/cached ``mmcif_loader``. The latter
    is the production selection + audited-loop + manifest regeneration path.
    ``transfer_records=None`` preserves an existing store; an empty iterable
    deliberately writes an empty store. No transport or calibration is added.
    """
    if reference_manifest is None:
        if reference_records is None or mmcif_loader is None:
            raise ArtefactValidationError(
                "reference regeneration needs either a manifest or ALY records plus an mmCIF loader"
            )
        reference_manifest = select_experimental_reference(
            reference_records, mmcif_loader=mmcif_loader,
        )
    elif reference_records is not None or mmcif_loader is not None:
        raise ArtefactValidationError(
            "pass either reference_manifest or reference_records/mmcif_loader, not both"
        )
    output = Path(output_directory)
    output.parent.mkdir(parents=True, exist_ok=True)
    records = None if transfer_records is None else list(transfer_records)
    with TemporaryDirectory(prefix=".homology-regenerate-", dir=output.parent) as scratch:
        _family, projection, payloads = _stage_artefacts(Path(scratch), reference_manifest, records)
        if records is not None:
            _verify_transfer_links(records, projection)
        for name, payload in payloads.items():
            atomic_write_text(output / name, payload.decode("utf-8"))
    return {name: sha256_bytes(payload) for name, payload in payloads.items()}


def verify_committed_artefacts(directory: str | Path = "data/homology") -> dict[str, str]:
    """Rebuild from committed/curated inputs and verify actual bytes and links."""
    source = Path(directory)
    manifest = read_json(source / "reference_manifest.json", validate_reference_manifest)
    committed_family = read_json(source / "family_alignment.json", validate_family_alignment)
    committed_projection = read_json(
        source / "pocket_projections.json", validate_pocket_projection
    )
    records = read_jsonl(source / TRANSFER_FILENAME, validate_transfer_record)
    with TemporaryDirectory(prefix=".homology-verify-", dir=source.parent) as scratch:
        staging = Path(scratch)
        _fresh_family, fresh_projection, payloads = _stage_artefacts(staging, manifest, records)
        _verify_transfer_links(records, fresh_projection)

    expected_family_hash = sha256_bytes(payloads["family_alignment.json"])
    expected_manifest_hash = sha256_bytes(payloads["reference_manifest.json"])
    actual_family_hash = sha256_bytes((source / "family_alignment.json").read_bytes())
    actual_manifest_hash = sha256_bytes((source / "reference_manifest.json").read_bytes())
    if actual_family_hash != expected_family_hash or actual_manifest_hash != expected_manifest_hash:
        raise ArtefactValidationError("committed alignment/reference inputs differ from regeneration")
    if committed_family != _fresh_family:
        raise ArtefactValidationError("committed family alignment differs from curated-target regeneration")
    for field, expected in (
        ("family_alignment_sha256", expected_family_hash),
        ("reference_manifest_sha256", expected_manifest_hash),
    ):
        if committed_projection[field] != expected:
            raise ArtefactValidationError(f"committed projection has stale/tampered {field}")
    for name, payload in payloads.items():
        actual_path = source / name
        try:
            actual = actual_path.read_bytes()
        except OSError as exc:
            raise ArtefactValidationError(f"committed artefact is unreadable: {actual_path}") from exc
        if actual != payload:
            raise ArtefactValidationError(
                f"committed artefact reproduction mismatch: {name}; "
                f"actual_sha256={sha256_bytes(actual)}, regenerated_sha256={sha256_bytes(payload)}"
            )
    return {
        name: sha256_bytes((source / name).read_bytes())
        for name in CORE_FILENAMES + (TRANSFER_FILENAME,)
    }
