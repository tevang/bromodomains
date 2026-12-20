"""Prepare, scan and export the public bromodomain reaction dataset."""

from __future__ import annotations

import argparse
from collections.abc import Mapping
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry.schema import init_db as init_registry
from bromodomain_triage.ledger import Ledger, init_db
from bromodomain_triage.orchestration.models import fingerprint
from bromodomain_triage.orchestration.persistence import sha256_file

from .annotations import build_annotations
from .exports import export_dataset
from .materialize import committed_input_pins, materialize_public_evidence
from .publication import load_taxonomy, publish_run, verify_publication
from .route_run import main as routes_main
from .scan import scan_inventory
from .store import RECORD_TYPES, ReactionStore
from .universe import EvidenceFilter, freeze_universe, load_universe


class _PublicReplayLedger(Ledger):
    """Use reproducible identities in the scratch ledger of committed public evidence."""

    def _append_row_id(self, row: Mapping[str, object]) -> str:
        return fingerprint(("public-reaction-ledger-v1", dict(row)))


def _freeze(args: argparse.Namespace) -> dict:
    pins = committed_input_pins(args.project)
    evidence_filter = EvidenceFilter(
        evidence_types=tuple(args.evidence_type) if args.evidence_type else EvidenceFilter().evidence_types,
        minimum_pactivity=args.minimum_pactivity,
    )
    args.snapshots.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".public-evidence-", dir=args.snapshots) as temp:
        ledger_path = Path(temp) / "ledger.sqlite"
        registry_path = Path(temp) / "compounds.sqlite"
        init_db(ledger_path)
        init_registry(registry_path)
        with _PublicReplayLedger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
            materialized = materialize_public_evidence(
                args.project, ledger, registry, pins=pins,
                max_bioactivity_records=args.max_bioactivity_records,
                max_structure_records=args.max_structure_records,
            )
            universe = freeze_universe(
                args.project, ledger, registry, materialized, evidence_filter=evidence_filter,
                snapshot_dir=args.snapshots,
            )
    return {"digest": universe.digest, "snapshot": str(universe.path),
            "public_ligands": len(universe.public_compound_ids), "counts": universe.document["counts"]}


def _export(args: argparse.Namespace) -> dict:
    snapshot = load_universe(args.snapshot.parent, args.snapshot.stem)
    route_run = json.loads((args.run / "route-run.json").read_bytes())
    route_path = args.run / "route-metadata.json"
    store = ReactionStore(args.run / "store")
    if route_run["universe_digest"] != snapshot.digest:
        raise ValueError("the route run does not belong to this ligand universe")
    if (store.manifest()["digest"] != route_run["store_manifest_digest"]
            or sha256_file(route_path) != route_run["route_metadata_sha256"]):
        raise ValueError("route metadata or reaction store differs from the route receipt")
    metadata = json.loads(route_path.read_bytes())
    taxonomy = load_taxonomy(args.taxonomy)
    manifests = {}
    for kind in args.record_type or RECORD_TYPES:
        ligands = {r.match.ligand_inchikey for r in store.records(kind)}
        annotations = build_annotations(snapshot, ligands, taxonomy)
        manifests[kind] = export_dataset(store, kind, annotations, args.output / kind, route_metadata=metadata)
    return {"universe_digest": snapshot.digest, "coverage_scope": route_run["coverage_scope"],
            "store_manifest_digest": route_run["store_manifest_digest"], "exports": manifests}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    freeze = commands.add_parser("freeze", help="materialize and freeze committed public binding evidence")
    freeze.add_argument("--project", type=Path, default=Path("."))
    freeze.add_argument("--snapshots", type=Path, required=True)
    freeze.add_argument("--evidence-type", choices=("direct_measurement", "structural_pose"), action="append")
    freeze.add_argument("--minimum-pactivity", type=float, default=6.0)
    freeze.add_argument("--max-bioactivity-records", type=int, default=1_000_000)
    freeze.add_argument("--max-structure-records", type=int, default=1_000_000)
    scan = commands.add_parser("scan", help="normalize and match verified Lowe and ORD inputs")
    for key in ("inventory", "sources", "snapshot", "output"):
        scan.add_argument(f"--{key}", type=Path, required=True)
    scan.add_argument("--workers", type=int, default=8)
    scan.add_argument("--sample", type=int, help="limit adapter events per selected input")
    commands.add_parser("routes", help="reconstruct bounded routes and verify the store", add_help=False)
    export = commands.add_parser("export", help="export typed routes and ligand annotations")
    for key in ("run", "snapshot", "taxonomy", "output"):
        export.add_argument(f"--{key}", type=Path, required=True)
    export.add_argument("--record-type", choices=RECORD_TYPES, action="append")
    publish = commands.add_parser("publish", help="assemble a verified dataset directory from a route run")
    for key in ("run", "snapshot", "taxonomy", "coverage-notes", "output"):
        publish.add_argument(f"--{key}", type=Path, required=True)
    publish.add_argument("--training-pin", type=Path)
    publish.add_argument("--patent-disclosures", type=Path, help="verified SureChEMBL disclosure leads archive")
    verify = commands.add_parser("verify", help="verify dataset hashes and counts")
    verify.add_argument("directory", type=Path)
    args, remainder = parser.parse_known_args(argv)
    if args.command == "routes":
        return routes_main(remainder)
    if remainder:
        parser.error(f"unrecognized arguments: {' '.join(remainder)}")
    if args.command == "freeze":
        result = _freeze(args)
    elif args.command == "scan":
        result = scan_inventory(args.inventory, args.sources, args.snapshot, args.output,
                                workers=args.workers, sample=args.sample)
    elif args.command == "export":
        result = _export(args)
    elif args.command == "publish":
        result = publish_run(
            args.run, args.snapshot, args.taxonomy, args.output,
            coverage_notes=json.loads(args.coverage_notes.read_bytes()),
            training_pin=json.loads(args.training_pin.read_bytes()) if args.training_pin else None,
            patent_disclosures_path=args.patent_disclosures,
        )
    else:
        result = verify_publication(args.directory)
    if args.command in {"publish", "verify"}:
        result = {key: result[key] for key in ("digest", "coverage_scope", "record_counts", "universe_digest")}
    print(json.dumps(result, indent=2, sort_keys=True))
    return int(args.command == "scan" and bool(result["failed"]))


if __name__ == "__main__":
    raise SystemExit(main())
