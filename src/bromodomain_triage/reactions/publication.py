"""Publish verified typed reaction outputs with an explicit acquisition scope."""

from __future__ import annotations

import csv
import json
import os
from collections import defaultdict
from pathlib import Path
from shutil import copy2, copytree
from tempfile import TemporaryDirectory

from bromodomain_triage.orchestration.models import canonical_json, fingerprint, to_jsonable
from bromodomain_triage.orchestration.persistence import atomic_write_bytes, sha256_file

from .annotations import TaxonomyPin, build_annotations
from .exports import export_dataset
from .models import SCHEMA_VERSION
from .overlap import IDENTITY_VERSION, OverlapResult
from .sources import LICENCE_REGISTRY
from .store import RECORD_TYPES, ReactionStore
from .universe import load_universe

_PATENT_DISCLOSURES_FILE = "disclosures/surechembl.jsonl.gz"


def _write(path: Path, value: object) -> None:
    atomic_write_bytes(path, (canonical_json(value) + "\n").encode(), mode=0o644)


def load_taxonomy(directory: Path) -> dict[str, tuple[TaxonomyPin, bytes]]:
    sources = {}
    for row in json.loads((directory / "inventory.json").read_bytes()):
        if row["status"] != "retrieved":
            continue
        accession = row["accession"]
        if accession in sources or Path(row["file"]).name != row["file"]:
            raise ValueError(f"duplicate or invalid taxonomy entry for {accession}")
        pin = TaxonomyPin(accession, row["source_uri"], row["retrieved_at"], row["sha256"], row.get("release"))
        raw = (directory / row["file"]).read_bytes()
        pin.read(raw)
        sources[accession] = pin, raw
    return sources


def _read_route_run(directory: Path) -> dict:
    run = json.loads((directory / "route-run.json").read_bytes())
    digest = run.pop("run_digest")
    if fingerprint(run) != digest:
        raise ValueError("route run digest mismatch")
    return run | {"run_digest": digest}


def verify_publication(directory: Path) -> dict:
    manifest = json.loads((directory / "manifest.json").read_bytes())
    digest = manifest.pop("digest")
    if fingerprint(manifest) != digest:
        raise ValueError("publication manifest digest mismatch")
    for relative, expected in manifest["files"].items():
        path = Path(relative)
        if path.is_absolute() or ".." in path.parts or sha256_file(directory / path) != expected:
            raise ValueError(f"invalid or changed publication file: {relative}")
    joined_artifact = manifest["additional_coverage"].get("surechembl", {}).get("joined_artifact")
    if joined_artifact and joined_artifact["path"] == _PATENT_DISCLOSURES_FILE:
        if manifest["files"].get(_PATENT_DISCLOSURES_FILE) != joined_artifact["sha256"]:
            raise ValueError("published patent disclosures disagree with the acquisition receipt")
    store = ReactionStore(directory / "store").manifest()
    if store["digest"] != manifest["store_manifest_digest"] or store["record_counts"] != manifest["record_counts"]:
        raise ValueError("publication counts or store digest disagree")
    run = _read_route_run(directory)
    if (run["coverage_scope"] != manifest["coverage_scope"] or run["record_counts"] != store["record_counts"]
            or run["store_manifest_digest"] != store["digest"] or run["universe_digest"] != manifest["universe_digest"]
            or run["run_id"] != manifest["route_run_id"]
            or run["route_metadata_sha256"] != sha256_file(directory / "route-metadata.json")):
        raise ValueError("publication coverage disagrees with the verified route run")
    load_universe(directory / "snapshots", manifest["universe_digest"])
    for kind, counts in manifest["exports"].items():
        path = directory / "exports" / kind
        for name, count_key in (("steps.csv", "steps"), ("annotations.csv", "annotation_rows")):
            with (path / name).open(encoding="utf-8", newline="") as handle:
                total = sum(1 for _ in csv.DictReader(handle))
            if total != counts[count_key]:
                raise ValueError(f"export count mismatch: {kind}/{name}")
        routes = json.loads((path / "routes.json").read_bytes())
        if len(routes) != counts["routes"] or counts["steps"] != store["record_counts"][kind]:
            raise ValueError(f"export route or step count mismatch: {kind}")
        if "distinct_source_record_counts" in manifest:
            distinct = {(step["record"]["source_manifest_digest"], step["source_record_id"])
                        for route in routes for step in route["steps"]}
            if len(distinct) != manifest["distinct_source_record_counts"][kind]:
                raise ValueError(f"export source record count mismatch: {kind}")
    return manifest | {"digest": digest}


def publish_run(run_directory: Path, snapshot_path: Path, taxonomy_directory: Path, output: Path, *,
                coverage_notes: dict, training_pin: dict | None = None,
                patent_disclosures_path: Path | None = None) -> dict:
    """Create a publication atomically from a verified route run."""
    snapshot = load_universe(snapshot_path.parent, snapshot_path.stem)
    if any(row["egress_classification"] != "public" for row in snapshot.document["members"]):
        raise ValueError("a public publication cannot include confidential snapshot members")
    run = _read_route_run(run_directory)
    route_path = run_directory / "route-metadata.json"
    store = ReactionStore(run_directory / "store")
    original = store.manifest()
    if (run["universe_digest"] != snapshot.digest or original["digest"] != run["store_manifest_digest"]
            or original["record_counts"] != run["record_counts"]
            or sha256_file(route_path) != run["route_metadata_sha256"]):
        raise ValueError("route run, store, ligand universe or route metadata do not agree")
    coverage_scope = run["coverage_scope"]
    if coverage_scope not in {"pilot_excerpt", "complete_named_inputs"}:
        raise ValueError("route coverage scope is missing or unsupported")
    joined_artifact = coverage_notes.get("surechembl", {}).get("joined_artifact")
    if patent_disclosures_path is not None:
        if not joined_artifact or sha256_file(patent_disclosures_path) != joined_artifact["sha256"]:
            raise ValueError("patent disclosure file does not match the acquisition receipt")
        surechembl = coverage_notes["surechembl"] | {
            "joined_artifact": joined_artifact | {"path": _PATENT_DISCLOSURES_FILE},
        }
        coverage_notes = coverage_notes | {"surechembl": surechembl}
    if output.exists():
        existing = verify_publication(output)
        if (existing["route_run_id"], existing["additional_coverage"], existing["training_input"]) != (
            run["run_id"], to_jsonable(coverage_notes), to_jsonable(training_pin),
        ):
            raise ValueError("publication directory already represents a different run")
        return existing
    taxonomy = load_taxonomy(taxonomy_directory)
    metadata = json.loads(route_path.read_bytes())
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".reaction-publication-", dir=output.parent) as temp:
        stage = Path(temp) / "dataset"
        stage.mkdir()
        (stage / "snapshots").mkdir()
        copy2(snapshot_path, stage / "snapshots" / snapshot_path.name)
        copy2(taxonomy_directory / "inventory.json", stage / "uniprot-inventory.json")
        copy2(run_directory / "route-run.json", stage / "route-run.json")
        copy2(route_path, stage / "route-metadata.json")
        copytree(store.path, stage / "store")
        if patent_disclosures_path is not None:
            destination = stage / _PATENT_DISCLOSURES_FILE
            destination.parent.mkdir()
            copy2(patent_disclosures_path, destination)
            if sha256_file(destination) != joined_artifact["sha256"]:
                raise ValueError("patent disclosure file changed during publication")
        attributions = sorted({
            (source["licence"]["token"], source["licence"]["attribution"])
            for source in original["sources"].values()
        })
        disclosure_note = (
            f"`{_PATENT_DISCLOSURES_FILE}` contains SureChEMBL patent disclosure leads. "
            "Its source terms and joins are recorded in the manifest.\n\n"
        ) if patent_disclosures_path is not None else ""
        (stage / "README.md").write_text(
            "# Bromodomain synthesis reactions\n\n"
            f"The structured-corpus scope for this publication is `{coverage_scope}`. "
            "`complete_named_inputs` covers the pinned Lowe and ORD members listed in "
            "`route-run.json`. `pilot_excerpt` covers only the specified sample. "
            "The run lists the processed archives, shards and partition counts. "
            "`manifest.json` lists the separate coverage of the patent index, patent full text, "
            "and reviewed articles, including omissions, source failures and pending terms.\n\n"
            "Each record carries its source licence. The manifest lists pinned source revisions, "
            "terms and attribution. Restricted sources and their redistributions are refused. "
            "Network access defaults to deny. Enabled requests use a fixed host allowlist and "
            "only ledger-verified public ligand identities can be transmitted.\n\n"
            "`exports/` contains separate per-step, route, annotation and coverage files by record type. "
            "The manifest counts step occurrences across routes and gives distinct pinned source record counts. "
            "The tables distinguish full InChIKey matches from first-block candidates. "
            "Patent disclosure leads are tracked in the acquisition coverage. "
            "Known gaps in precursor routes and unresolved training overlap are recorded explicitly.\n\n"
            + disclosure_note +
            "Run `bromodomain-triage-reactions verify data/reactions` from the repository root "
            "to check file digests and record counts.\n\n"
            "## Source attribution\n\n"
            + "\n".join(f"- **{token}**. {attribution}" for token, attribution in attributions) + "\n",
            encoding="utf-8",
        )
        exports = {}
        distinct_sources = {}
        for kind in RECORD_TYPES:
            records = store.records(kind)
            distinct_sources[kind] = len({(row.source_manifest_digest, row.source_record_id) for row in records})
            annotations = build_annotations(snapshot, {r.match.ligand_inchikey for r in records}, taxonomy)
            export_path = stage / "exports" / kind
            export = export_dataset(store, kind, annotations, export_path, route_metadata=metadata)
            exports[kind] = export["counts"]
            roots = defaultdict(set)
            for record in records:
                if record.route_position == 1 and record.record_type != "generated":
                    roots[record.match.ligand_inchikey, record.match.comparison].add(
                        (record.source_manifest_digest, record.source_record_id))
            _write(export_path / "ligand-coverage.json", {
                "coverage_scope": coverage_scope, "record_type": kind, "universe_digest": snapshot.digest,
                "ligands": [{"inchikey": ligand,
                             "exact_root_source_records": len(roots.get((ligand, "full_inchikey"), ())),
                             "connectivity_candidate_root_source_records": len(roots.get((ligand, "inchikey_block"), ()))}
                            for ligand in sorted(snapshot.public_compound_ids)] if kind != "generated" else [],
            })
            if training_pin and training_pin.get("original_source_mapping") == "unavailable":
                reason = "The pinned training split contains generated steps without original source IDs or verified overall reactions."
                report = {
                    "record_type": kind, "identity_version": IDENTITY_VERSION,
                    "training_input": training_pin, "disjoint_split_created": False,
                    "results": [to_jsonable(OverlapResult(r.record_id, "unresolved", (), (reason,))) for r in records],
                }
                _write(export_path / "training-overlap.json", report)
        files = {path.relative_to(stage).as_posix(): sha256_file(path)
                 for path in sorted(stage.rglob("*")) if path.is_file()}
        document = {
            "schema_version": SCHEMA_VERSION, "coverage_scope": coverage_scope,
            "route_run_id": run["run_id"], "universe_digest": snapshot.digest,
            "ligand_filter": snapshot.document["evidence_filter"],
            "record_counts": original["record_counts"], "store_manifest_digest": original["digest"],
            "distinct_source_record_counts": distinct_sources,
            "sources": original["sources"], "additional_coverage": coverage_notes,
            "known_source_terms": to_jsonable(LICENCE_REGISTRY),
            "exports": exports, "training_input": training_pin, "files": files,
        }
        _write(stage / "manifest.json", document | {"digest": fingerprint(document)})
        result = verify_publication(stage)
        stage.rename(output)
        descriptor = os.open(output.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
    return result
