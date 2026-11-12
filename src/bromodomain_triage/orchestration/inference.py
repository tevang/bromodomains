"""Snapshot-bound, side-effect-free inference workers and post-barrier publication.

Every worker opens its own read-only ledger and writes only below its assigned
staging directory. Same-pass sibling paths are neither accepted nor returned as
worker inputs; :class:`InferenceResult` separates public derived artifacts from
private curation request files consumed after the complete barrier.
"""
from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from pathlib import Path

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes import census as census_module
from bromodomain_triage.chemotypes.library import load_library
from bromodomain_triage.chemotypes.matches import (
    build_binder_sets,
    build_match_rows,
    load_fixture_hits,
    write_match_rows,
)
from bromodomain_triage.homology.artefacts import (
    read_json,
    read_jsonl,
    validate_calibration_status,
    validate_pocket_projection,
    validate_reference_manifest,
    validate_transfer_record,
)
from bromodomain_triage.homology.ledger import build_inferred_ledger_row
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.promiscuity.observations import read_observations
from bromodomain_triage.promiscuity.recurrence import assess_recurrence
from bromodomain_triage.triage.evidence import refs_from_rows

from .authority import ReadOnlyLedger
from .errors import PublicationError, SnapshotError
from .models import EvidenceSnapshot, InferenceResult, canonical_json, content_key
from .persistence import atomic_write_bytes, atomic_write_json
from .snapshot import verify_snapshot, worker_input_manifest


def _inputs(payload: Mapping[str, object], context) -> tuple[EvidenceSnapshot, dict[str, Path]]:
    snapshot = payload.get("snapshot")
    input_paths = payload.get("input_paths")
    if not isinstance(snapshot, EvidenceSnapshot) or not isinstance(input_paths, Mapping):
        raise SnapshotError("inference needs an EvidenceSnapshot and explicit immutable input paths")
    paths = {str(name): Path(path) for name, path in input_paths.items()}
    supplied_id = payload.get("snapshot_id")
    if supplied_id != snapshot.snapshot_id:
        raise SnapshotError("payload snapshot ID contradicts its snapshot object")
    if context.snapshot_input is not payload:
        raise SnapshotError("worker did not receive its declared snapshot-bound input envelope")
    worker_input_manifest(snapshot, expected_snapshot_id=snapshot.snapshot_id, verify_inputs=paths)
    verify_snapshot(snapshot)
    if any("staging" in path.parts or "inference_output" in path.parts for path in paths.values()):
        raise SnapshotError("same-pass staged output cannot be an immutable worker input")
    return snapshot, paths


def _required(paths: Mapping[str, Path], *names: str) -> None:
    missing = sorted(set(names) - set(paths))
    if missing:
        raise SnapshotError("worker input closure is missing: " + ", ".join(missing))


def _jsonl(path: Path, rows: Sequence[Mapping[str, object]]) -> Path:
    payload = "".join(canonical_json(row) + "\n" for row in rows).encode("utf-8")
    return atomic_write_bytes(path, payload)


def _citations(rows) -> dict[str, list[dict[str, str]]]:
    output: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        key = canonical_json(content_key(row))
        output[key] = [dict(content_key(row))]
    return output


def chemotype_inference(payload: Mapping[str, object], context) -> InferenceResult:
    snapshot, paths = _inputs(payload, context)
    _required(paths, "structure_store", "chembl_dir", "seed", "library", "census", "query_structures")
    library = load_library(paths["library"])
    census = census_module.load_census(paths["census"], library)
    # Pure standardisation replaces registry.curate: inference has no registry
    # write capability and never emits the query structure to its artifact.
    queries = [
        (standardise_structure(hit.smiles).inchikey,
         standardise_structure(hit.smiles).parent_mol, hit.hit)
        for hit in load_fixture_hits(paths["query_structures"])
    ]
    if len({compound_id for compound_id, _mol, _hit in queries}) != len(queries):
        raise SnapshotError("chemotype query compounds are not unique")
    with ReadOnlyLedger(snapshot.database_path) as ledger:
        binder_sets = build_binder_sets(
            ledger, structure_store_path=paths["structure_store"],
            chembl_dir=paths["chembl_dir"], seed_path=paths["seed"],
        )
        cited_rows = [
            row for evidence_type in ("structural_pose", "direct_measurement")
            for row in ledger.query({"evidence_type": evidence_type})
        ]
    rows = build_match_rows(
        queries, binder_sets, library, census,
        str(payload.get("universe_id") or "fragment_hit_evidence_dossier_v1"),
    )
    output = write_match_rows(rows, context.staging_dir / "matches.jsonl")
    return InferenceResult(
        snapshot_id=snapshot.snapshot_id, tool="chemotype-inference",
        rows=(), artifacts={"public": [str(output)], "private": []},
        status="completed",
    )


def homology_inference(payload: Mapping[str, object], context) -> InferenceResult:
    snapshot, paths = _inputs(payload, context)
    _required(paths, "homology_dir")
    source = paths["homology_dir"]
    documents = {
        "reference_manifest.json": read_json(source / "reference_manifest.json", validate_reference_manifest),
        "pocket_projections.json": read_json(source / "pocket_projections.json", validate_pocket_projection),
        "calibration_status.json": read_json(source / "calibration_status.json", validate_calibration_status),
    }
    transfers = read_jsonl(source / "transfer_records.jsonl", validate_transfer_record)
    outputs = []
    for name in (
        "family_alignment.fasta", "family_alignment.json", "reference_manifest.json",
        "pocket_projections.json", "whole_domain_identity_report.json",
        "calibration_status.json", "transfer_records.jsonl",
    ):
        outputs.append(str(atomic_write_bytes(
            context.staging_dir / name, (source / name).read_bytes(),
        )))
    requests: list[dict[str, object]] = []
    with ReadOnlyLedger(snapshot.database_path) as ledger:
        direct_rows = ledger.query({"evidence_type": "direct_measurement"})
        by_domain: dict[str, list[Mapping[str, object]]] = {}
        for row in direct_rows:
            by_domain.setdefault(str(row["target_domain_id"]), []).append(row)
        for transfer in transfers:
            domain = transfer["source_target"]["target_domain_id"]
            for source_row in by_domain.get(domain, ()):
                # Building here performs the complete transfer/source validation
                # before any row becomes a publication candidate.
                build_inferred_ledger_row(source_row, transfer, run_id=context.child_run_id)
                requests.append({"source_row": dict(source_row), "transfer_record": transfer})
    requests.sort(key=lambda item: (
        item["source_row"]["id"], item["transfer_record"]["claimed_target"]["target_domain_id"],
        item["transfer_record"]["record_hash"],
    ))
    private = _jsonl(context.staging_dir / "homology_requests.jsonl", requests)
    citations: dict[str, list[dict[str, str]]] = {}
    for request in requests:
        candidate = build_inferred_ledger_row(
            request["source_row"], request["transfer_record"], run_id=context.child_run_id,
        )
        citations[canonical_json(content_key(candidate))] = [dict(content_key(candidate))]
    return InferenceResult(
        snapshot_id=snapshot.snapshot_id, tool="homology-inference",
        artifacts={"public": outputs, "private": [str(private)]},
        rows=tuple(citations[key][0] for key in sorted(citations)), status="completed",
    )


def promiscuity_inference(payload: Mapping[str, object], context) -> InferenceResult:
    snapshot, paths = _inputs(payload, context)
    _required(paths, "observations", "exact_lookup", "query_structures")
    observations = read_observations(
        paths["observations"], exact_lookup_path=paths["exact_lookup"],
    )
    compound_ids = sorted({
        standardise_structure(hit.smiles).inchikey
        for hit in load_fixture_hits(paths["query_structures"])
    })
    rows = []
    citations: dict[str, list[dict[str, str]]] = {}
    with ReadOnlyLedger(snapshot.database_path) as ledger:
        for compound_id in compound_ids:
            selected = sorted(
                (record for record in observations if record.get("compound_id") == compound_id),
                key=lambda record: (str(record["pdb_id"]), str(record["observation_id"])),
            )
            recurrence = assess_recurrence(compound_id, selected)
            resolved = []
            for ref in recurrence.evidence_refs:
                key = canonical_json(ref)
                matches = ledger.query({
                    "evidence_type": ref["evidence_type"],
                    "provenance_kind": ref["provenance_kind"],
                    "provenance_ref": ref["provenance_ref"],
                    "compound_id": ref["compound_id"],
                    "target_domain_id": ref["target_domain_id"],
                })
                if len(matches) != 1:
                    raise SnapshotError(
                        f"recurrence observation does not resolve to one current snapshot row: {key}"
                    )
                citation = dict(content_key(matches[0]))
                citations[canonical_json(citation)] = [citation]
                resolved.append(citation)
            rows.append({
                "schema_version": 1,
                "snapshot_id": snapshot.snapshot_id,
                "compound_id": compound_id,
                "pdb_entry_count": recurrence.pdb_entry_count,
                "observed_class_count": recurrence.observed_class_count,
                "unrelated_group_count": recurrence.unrelated_group_count,
                "target_classes": list(recurrence.target_classes),
                "unrelated_groups": list(recurrence.unrelated_groups),
                "observation_ids": list(recurrence.observation_ids),
                "promiscuity_liability": recurrence.promiscuity_liability,
                "evidence_refs": resolved,
            })
    document = {
        "schema_version": 1, "snapshot_id": snapshot.snapshot_id,
        "rule_version": "observed-bound-recurrence.v1", "rows": rows,
    }
    output = context.staging_dir / "recurrence.json"
    atomic_write_json(output, document, safe=True)
    return InferenceResult(
        snapshot_id=snapshot.snapshot_id, tool="promiscuity-inference",
        artifacts={"public": [str(output)], "private": []},
        rows=(), status="completed",
    )


def read_homology_requests(result: InferenceResult) -> list[dict[str, object]]:
    if result.tool != "homology-inference":
        raise PublicationError("homology publication requires the homology result")
    private = result.artifacts.get("private")
    if not isinstance(private, list) or len(private) != 1:
        raise PublicationError("homology publication requires exactly one private request path")
    path = Path(str(private[0]))
    if not path.is_file():
        raise PublicationError("homology private request artifact is missing")
    requests = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line]
    for request in requests:
        # The lower-level builder validates source, transfer and calibration again
        # inside the coordinator write path; never trust staged private JSON alone.
        build_inferred_ledger_row(
            request["source_row"], request["transfer_record"], run_id="validation-only",
        )
    return requests


__all__ = [
    "chemotype_inference", "homology_inference", "promiscuity_inference",
    "read_homology_requests",
]
