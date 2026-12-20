"""Reconstruct routes from completed, pinned normalization partitions."""

from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Iterable, Iterator
from contextlib import ExitStack
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from heapq import merge
import json
import os
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from rdkit import rdBase

from bromodomain_triage.orchestration.models import canonical_json, fingerprint, to_jsonable
from bromodomain_triage.orchestration.persistence import atomic_write_bytes, sha256_file

from . import _participants, adapters, matching, product_index
from .matching import LigandMatch, LigandMatcher, ReactionStandardizer, StandardizedReaction
from .models import SCHEMA_VERSION, Licence, SourceManifest
from .product_index import ProductIndex
from .reported import ReportedInput, load_reported_inputs
from .routes import DocumentedLink, reconstruct_routes
from .store import RECORD_TYPES, ReactionStore, entries_from_route, require_record_type
from .universe import UniverseSnapshot, load_universe

_DIGEST = re.compile(r"[0-9a-f]{64}")
_ROOT_COMPARISONS = {"full_inchikey", "inchikey_block"}


def _digest(value: str) -> str:
    if not isinstance(value, str) or not _DIGEST.fullmatch(value):
        raise ValueError("a lowercase SHA-256 digest is required")
    return value


def _counts(value: dict) -> dict:
    if not isinstance(value, dict) or any(type(count) is not int or count < 0 for count in value.values()):
        raise ValueError("receipt counts must be nonnegative integers")
    return value


def _json_bytes(value: object) -> bytes:
    return (canonical_json(value) + "\n").encode("utf-8")


def normalizer_digest(script: str | Path) -> str:
    """Fingerprint the production normalizer code and its normalization dependencies."""
    return sha256(b"".join(Path(module.__file__).read_bytes()
                           for module in (adapters, matching, _participants, product_index))
                  + Path(script).read_bytes()).hexdigest()


@dataclass(frozen=True)
class _Input:
    name: str
    member: str
    source: str
    distribution: str
    revision: str
    uri: str
    digest: str
    member_digest: str | None
    offset: int
    adapter_counts: dict


@dataclass(frozen=True)
class CoveragePlan:
    inputs: tuple[_Input, ...]
    inventory_sha256: str
    census_sha256: str
    partition_size: int


def load_coverage_plan(inventory: Path, census: Path, *, partition_size: int = 100_000) -> CoveragePlan:
    """Use a verified inventory and adapter census to specify every expected partition."""
    if type(partition_size) is not int or partition_size < 1:
        raise ValueError("partition size must be a positive integer")
    inventory_bytes, census_bytes = Path(inventory).read_bytes(), Path(census).read_bytes()
    observed = {}
    for row in json.loads(census_bytes):
        key = (row["source"], row["name"])
        if key in observed:
            raise ValueError(f"duplicate adapter census entry: {key}")
        counts = _counts(row["counts"])
        if counts.get("completed") != 1 or counts.keys() - {"completed", "record", "parse_failure"}:
            raise ValueError(f"adapter census did not complete: {key}")
        observed[key] = counts

    result = []
    for spec in json.loads(inventory_bytes):
        source, member = spec["source"], spec["member"]
        key = (source, Path(member).name)
        if source not in {"uspto", "ord"} or key not in observed:
            raise ValueError(f"inventory member lacks an unambiguous supported adapter census: {key}")
        lowe = source == "uspto"
        digest = _digest(spec["archive_sha256"] if lowe else spec["sha256"])
        member_digest = _digest(spec["member_sha256"]) if lowe else None
        counts = observed.pop(key)
        total = counts.get("record", 0) + counts.get("parse_failure", 0)
        if lowe and not total:
            raise ValueError(f"Lowe archive has no partitionable input rows: {member}")
        offsets = range(0, total, partition_size) if lowe else (0,)
        for offset in offsets:
            name = f"{member}:{offset}" if lowe else member
            result.append(_Input(name, member, source, spec["distribution"], spec["revision"], spec["url"],
                                 digest, member_digest, offset, counts))
    if observed or not result or len({item.name for item in result}) != len(result):
        raise ValueError("the source inventory and adapter census must describe the same distinct inputs")
    return CoveragePlan(tuple(sorted(result, key=lambda item: item.name)), sha256(inventory_bytes).hexdigest(),
                        sha256(census_bytes).hexdigest(), partition_size)


@dataclass(frozen=True)
class _Partition:
    input: _Input
    directory: Path
    manifest: SourceManifest
    receipt_digest: str
    summary: dict


def _read_partition(path: Path, data: bytes, report: dict, expected: _Input, plan: CoveragePlan,
                    universe_digest: str, implementation: str, sample_limit: int | None) -> _Partition:
    if (report.get("sample_limit") != sample_limit or report.get("universe_digest") != universe_digest
            or report.get("implementation_sha256") != implementation):
        raise ValueError(f"stale or incompatible normalization receipt: {path}")
    manifest_data = dict(report["manifest"])
    manifest_data["licence"] = Licence(**manifest_data["licence"])
    manifest = SourceManifest(**manifest_data)
    if (manifest.source, manifest.distribution, manifest.revision, manifest.source_uri, manifest.sha256) != (
        expected.source, expected.distribution, expected.revision, expected.uri, expected.digest
    ) or report["source"] != expected.source or report["member"] != expected.member:
        raise ValueError(f"normalization receipt source differs from inventory: {path}")

    adapter_counts = _counts(report["adapter"])
    normalized_counts = _counts(report["normalized"])
    if (adapter_counts.keys() - {"completed", "record", "parse_failure", "record_type_unresolved"}
            or sum(normalized_counts.values()) != adapter_counts.get("record", 0)):
        raise ValueError(f"normalization receipt contains failed or unaccounted events: {path}")
    for name in ("matches", "unclassified_matches"):
        if _counts(report[name]).keys() - _ROOT_COMPARISONS:
            raise ValueError(f"invalid ligand match counts in normalization receipt: {path}")

    lowe_partition = expected.source == "uspto" and sample_limit is None
    rows = expected.adapter_counts.get("record", 0) + expected.adapter_counts.get("parse_failure", 0)
    if lowe_partition:
        rows = min(plan.partition_size, rows - expected.offset)
        partition_digest = _digest(report["partition_sha256"])
        accounted = adapter_counts.get("record", 0) + adapter_counts.get("parse_failure", 0)
        if (report["line_offset"], report["partition_rows"], report["coverage_scope"], accounted) != (
            expected.offset, rows, "partition", rows
        ):
            raise ValueError(f"partition receipt does not account for its entire range: {path}")
    else:
        partition_digest = expected.member_digest
        if (report["line_offset"], report["partition_rows"], report["coverage_scope"], report["partition_sha256"]) != (
            0, None, "source_input", None
        ) or (sample_limit is None and any(adapter_counts.get(key, 0) != value
                                          for key, value in expected.adapter_counts.items())):
            raise ValueError(f"unexpected whole-input receipt coverage: {path}")
    if report["member_sha256"] != expected.member_digest:
        raise ValueError(f"original source member digest differs from inventory: {path}")
    if sample_limit is None and (report["complete"] is not True or adapter_counts.get("completed") != 1):
        raise ValueError(f"normalization receipt is incomplete: {path}")
    if sample_limit is not None and (report["complete"] is not False or
            sum(adapter_counts.get(key, 0) for key in ("record", "parse_failure", "completed")) > sample_limit):
        raise ValueError(f"sample receipt exceeds its declared limit: {path}")
    context = (universe_digest, implementation, manifest.fingerprint, expected.name, partition_digest, sample_limit)
    if (path.parent.name != sha256(repr(context).encode()).hexdigest()
            or Path(report["index"]).name != "product-index.sqlite"
            or Path(report["match_path"]).name != "matches.jsonl"):
        raise ValueError(f"normalization receipt cache identity mismatch: {path}")
    if "artifact_sha256" in report:
        names = ("product-index.sqlite", "matches.jsonl", "unclassified-matches.jsonl")
        observed = {name: sha256_file(path.parent / name) for name in names}
        if report["artifact_sha256"] != observed:
            raise ValueError(f"normalization artifact digest mismatch: {path}")
    return _Partition(expected, path.parent, manifest, sha256(data).hexdigest(), report)


def _load_partitions(root: Path, plan: CoveragePlan, digest: str, implementation: str,
                     sample_limit: int | None) -> list[_Partition]:
    expected = {item.name: item for item in plan.inputs}
    if sample_limit is not None:
        expected = {item.member: _Input(item.member, item.member, item.source, item.distribution, item.revision,
                                        item.uri, item.digest, item.member_digest, 0, item.adapter_counts)
                    for item in plan.inputs if item.offset == 0}
    partitions = []
    observed = set()
    for path in sorted(root.glob("*/summary.json")):
        data = path.read_bytes()
        report = json.loads(data)
        if report.get("implementation_sha256") != implementation:
            raise ValueError(f"stale or incompatible normalization receipt: {path}")
        name = report["input"]
        if name not in expected or name in observed:
            raise ValueError(f"unexpected or duplicate normalization receipt for {name}")
        partitions.append(_read_partition(path, data, report, expected[name], plan, digest, implementation, sample_limit))
        observed.add(name)
    missing = expected.keys() - observed
    if not observed or (sample_limit is None and missing):
        detail = ", ".join(sorted(missing)[:5])
        raise ValueError(f"missing normalization receipts for {len(missing)} inputs: {detail}")
    if sample_limit is None:
        by_member: dict[str, Counter] = {}
        for part in partitions:
            by_member.setdefault(part.input.member, Counter()).update(part.summary["adapter"])
        for part in partitions:
            if any(by_member[part.input.member][kind] != part.input.adapter_counts.get(kind, 0)
                   for kind in ("record", "parse_failure")):
                raise ValueError(f"aggregate partition counts disagree with the adapter census: {part.input.member}")
    return sorted(partitions, key=lambda part: part.input.name)


class _CompletedIndex(ProductIndex):
    """Reuse product lookup methods against a completed, read-only database."""

    def __init__(self, path: Path, universe_digest: str):
        self.universe_digest = universe_digest
        if not path.is_file() or any(path.with_name(path.name + suffix).exists()
                                     for suffix in ("-wal", "-journal")):
            raise ValueError(f"completed normalization partition index unavailable: {path}")
        self._connection = sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
        try:
            stamp = canonical_json((SCHEMA_VERSION, matching.STANDARDIZATION_VERSION,
                                    rdBase.rdkitVersion, universe_digest))
            if self._connection.execute("SELECT id, stamp FROM index_metadata").fetchall() != [(1, stamp)]:
                raise ValueError(f"incompatible normalization partition index: {path}")
            self._connection.execute("SELECT record_id, payload FROM reactions LIMIT 0")
            self._connection.execute("SELECT inchikey, record_id, participant_index FROM products LIMIT 0")
        except BaseException:
            self.close()
            raise

    def contains_product(self, inchikey: str) -> bool:
        return self._connection.execute("SELECT 1 FROM products WHERE inchikey = ? LIMIT 1", (inchikey,)).fetchone() is not None


class _CombinedIndex:
    """Federate exact keys over partition B-trees without rewriting their contents."""

    def __init__(self, stack: ExitStack, partitions: list[_Partition], universe_digest: str):
        self.universe_digest = universe_digest
        self.partitions = partitions
        self.indexes = [stack.enter_context(_CompletedIndex(part.directory / "product-index.sqlite", universe_digest))
                        for part in partitions]
        self._producer_indexes = lru_cache(maxsize=16384)(self._lookup_partitions)
        self.source_manifests: dict[str, SourceManifest] = {}
        self.root: StandardizedReaction | None = None

    def _lookup_partitions(self, inchikey: str) -> tuple[int, ...]:
        return tuple(i for i, index in enumerate(self.indexes) if index.contains_product(inchikey))

    def _remember(self, record: StandardizedReaction, partition: int) -> None:
        part = self.partitions[partition]
        manifest = part.manifest
        source = record.source_record
        prefix, _, position = source.source_location.rpartition(":")
        if (source.source, source.licence) != (manifest.source, manifest.licence) or (
            record.universe_digest != self.universe_digest or prefix != Path(part.input.member).name
            or not position.isdecimal()
            or record.schema_version != SCHEMA_VERSION or record.rdkit_version != rdBase.rdkitVersion
            or record.standardization_version != matching.STANDARDIZATION_VERSION
        ):
            raise ValueError(f"indexed reaction disagrees with source partition: {record.record_id}")
        require_record_type(source.record_type)
        if part.input.source == "uspto" and part.summary["partition_rows"] is not None:
            offset = part.input.offset
            if not offset + 2 <= int(position) < offset + 2 + part.summary["partition_rows"]:
                raise ValueError(f"Lowe reaction lies outside its source partition: {record.record_id}")
        if self.source_manifests.setdefault(record.record_id, manifest) != manifest:
            raise ValueError(f"ambiguous pinned source for {record.record_id}")

    def select_root(self, record_id: str, partition: int) -> StandardizedReaction:
        self.source_manifests.clear()
        self.root = self.indexes[partition].get(record_id)
        if self.root is None:
            raise ValueError(f"ligand match has no reaction in the index: {record_id}")
        self._remember(self.root, partition)
        return self.root

    def get(self, record_id: str) -> StandardizedReaction | None:
        return self.root if self.root is not None and self.root.record_id == record_id else None

    def _producers(self, key: str, partition: int) -> Iterator[tuple[str, int, int, StandardizedReaction]]:
        for record, index in self.indexes[partition].producers(key):
            yield record.record_id, index, partition, record

    def producers(self, key: str) -> Iterator[tuple[StandardizedReaction, int]]:
        previous = None
        for record_id, index, partition, record in merge(
            *(self._producers(key, number) for number in self._producer_indexes(key)), key=lambda row: row[:3]
        ):
            self._remember(record, partition)
            if previous == (record_id, index):
                raise ValueError(f"indexed producer occurs in multiple partitions: {record_id}")
            previous = (record_id, index)
            yield record, index


def _match(data: dict) -> LigandMatch:
    return LigandMatch(**(data | {"ledger_row_ids": tuple(data["ledger_row_ids"])}))


def _verified_matches(part: _Partition, matcher: LigandMatcher, index: _CombinedIndex, number: int,
                      report: dict) -> Iterator[tuple[LigandMatch, str]]:
    expected, counted, digest = part.summary["matches"], Counter(), sha256()
    with (part.directory / "matches.jsonl").open("rb") as source:
        for line in source:
            digest.update(line)
            if not line.endswith(b"\n"):
                raise ValueError(f"truncated ligand match in {part.input.name}")
            match = _match(json.loads(line))
            root = index.select_root(match.record_id, number)
            if match not in matcher.match(root):
                raise ValueError(f"recorded ligand match disagrees with the frozen universe: {match.record_id}")
            counted[match.comparison] += 1
            yield match, root.source_record.record_type
    if counted != Counter(expected):
        raise ValueError(f"ligand match counts differ from the receipt: {part.input.name}")
    report["matches_sha256"] = digest.hexdigest()


def _verify_unclassified(part: _Partition) -> str:
    """Retain the lead inventory without admitting its unresolved reaction types."""
    counts, digest = Counter(), sha256()
    with (part.directory / "unclassified-matches.jsonl").open("rb") as source:
        for line in source:
            digest.update(line)
            row = json.loads(line)
            match = _match(row["match"])
            if (not line.endswith(b"\n") or match.universe_digest != part.summary["universe_digest"]
                    or match.comparison not in _ROOT_COMPARISONS
                    or not row["source_location"].startswith(Path(part.input.member).name + ":")):
                raise ValueError(f"invalid unclassified lead in {part.input.name}")
            counts[match.comparison] += 1
    if counts != Counter(part.summary["unclassified_matches"]):
        raise ValueError(f"unclassified lead counts differ from the receipt: {part.input.name}")
    return digest.hexdigest()


def _run_contents(snapshot: UniverseSnapshot, partitions: list[_Partition], output: Path, *, max_depth: int,
                  max_routes_per_match: int, documented_links: tuple[DocumentedLink, ...],
                  reported_inputs: tuple[ReportedInput, ...], max_reported_depth: int) -> dict:
    matcher = LigandMatcher(snapshot)
    metadata = {}
    roots = set()
    matches = {kind: Counter() for kind in RECORD_TYPES}
    route_counts = dict.fromkeys(RECORD_TYPES, 0)
    truncated = dict.fromkeys(RECORD_TYPES, 0)
    gaps = {kind: Counter() for kind in RECORD_TYPES}
    input_reports = []
    reported_sources = {}
    with ExitStack() as stack:
        index = _CombinedIndex(stack, partitions, snapshot.digest)

        def route_entries(lookup, match, kind, sources, depth):
            if match in roots:
                raise ValueError(f"duplicate root match: {match.record_id}")
            roots.add(match)
            matches[kind][match.comparison] += 1
            result = reconstruct_routes(lookup, match, max_depth=depth, max_routes=max_routes_per_match,
                                        documented_links=documented_links)
            route_counts[kind] += len(result.routes)
            truncated[kind] += result.truncated
            for route in result.routes:
                gaps[kind].update(end.state for end in route.termini)
                metadata[route.route_id] = to_jsonable({"links": route.links, "termini": route.termini,
                                                       "notes": route.notes})
                yield from entries_from_route(route, sources)

        def entries():
            for number, part in enumerate(partitions):
                report = {key: part.summary[key] for key in ("input", "source", "member", "member_sha256",
                          "partition_sha256", "partition_rows", "line_offset", "coverage_scope", "complete",
                          "adapter", "normalized", "matches", "unclassified_matches")}
                report |= {"receipt_sha256": part.receipt_digest, "manifest_digest": part.manifest.fingerprint}
                report["index_sha256"] = sha256_file(part.directory / "product-index.sqlite")
                report["unclassified_matches_sha256"] = _verify_unclassified(part)
                input_reports.append(report)
                for match, kind in _verified_matches(part, matcher, index, number, report):
                    yield from route_entries(index, match, kind, index.source_manifests, max_depth)
            if reported_inputs:
                standardizer = ReactionStandardizer(snapshot.digest)
                reviewed = []
                reviewed_index = stack.enter_context(ProductIndex(":memory:", snapshot.digest))
                for group in reported_inputs:
                    for record in group.records:
                        normalized = standardizer.standardize(record)
                        if normalized.record_id in reported_sources or normalized.status not in {"standardized", "partial"}:
                            raise ValueError(f"duplicate or unusable reviewed record: {record.source_record_id}")
                        reported_sources[normalized.record_id] = group.manifest
                        reviewed.append(normalized)
                reviewed_index.add(reviewed)
                for record in reviewed:
                    for match in matcher.match(record):
                        yield from route_entries(reviewed_index, match, "reported", reported_sources, max_reported_depth)

        manifests = [part.manifest for part in partitions] + [group.manifest for group in reported_inputs]
        store = ReactionStore(output / "store").append(entries(), sources=manifests)
    metadata_path = output / "route-metadata.json"
    atomic_write_bytes(metadata_path, _json_bytes(metadata), mode=0o644)
    return {"inputs": input_reports, "root_matches_by_type": matches, "routes_by_root_type": route_counts,
            "truncated_matches_by_root_type": truncated, "gaps_by_root_type": gaps,
            "record_counts": store["record_counts"], "store_manifest_digest": store["digest"],
            "route_metadata_sha256": sha256_file(metadata_path)}


def run_routes(snapshot: UniverseSnapshot, receipts_root: str | Path, output: str | Path, *, coverage: CoveragePlan,
               implementation_sha256: str, max_depth: int, max_routes_per_match: int,
               documented_links: Iterable[DocumentedLink] = (), sample_limit: int | None = None,
               reported_inputs: tuple[ReportedInput, ...] = (), max_reported_depth: int | None = None) -> dict:
    """Publish a run for all named inputs or an explicitly marked pilot excerpt."""
    _digest(implementation_sha256)
    reported_depth = max_depth if max_reported_depth is None else max_reported_depth
    bounds = (max_depth, max_routes_per_match, reported_depth)
    if sample_limit is not None:
        bounds += (sample_limit,)
    if any(type(value) is not int or value < 1 for value in bounds):
        raise ValueError("route and sample bounds must be positive integers")
    partitions = _load_partitions(Path(receipts_root), coverage, snapshot.digest, implementation_sha256, sample_limit)
    links = tuple(sorted(documented_links, key=lambda link: (link.downstream_record_id, link.upstream_record_id,
                                                            link.evidence)))
    configuration = {"schema_version": SCHEMA_VERSION, "universe_digest": snapshot.digest,
                     "implementation_sha256": implementation_sha256, "inventory_sha256": coverage.inventory_sha256,
                     "adapter_census_sha256": coverage.census_sha256, "partition_size": coverage.partition_size,
                     "coverage_scope": "pilot_excerpt" if sample_limit is not None else "complete_named_inputs",
                     "sample_limit": sample_limit, "max_depth": max_depth, "max_routes_per_match": max_routes_per_match,
                     "normalization_receipts": {p.input.name: p.receipt_digest for p in partitions},
                     "documented_links": links}
    if reported_inputs:
        configuration["max_reported_depth"] = reported_depth
        configuration["reported_inputs"] = sorted([
            {"manifest_digest": group.manifest.fingerprint, "records_sha256": fingerprint(group.records),
             "reviewed_records": len(group.records)} for group in reported_inputs
        ], key=lambda row: (row["manifest_digest"], row["records_sha256"]))
    run_id = fingerprint(configuration)
    output = Path(output)
    if (output / "route-run.json").exists():
        result = json.loads((output / "route-run.json").read_bytes())
        run_digest = result.pop("run_digest")
        if (result["run_id"] != run_id or result["route_metadata_sha256"] != sha256_file(output / "route-metadata.json")
                or result["store_manifest_digest"] != ReactionStore(output / "store").manifest()["digest"]
                or run_digest != fingerprint(result)):
            raise ValueError("existing route output belongs to a different or damaged run")
        for part, recorded in zip(partitions, result["inputs"], strict=True):
            if (recorded["input"] != part.input.name
                    or recorded["matches_sha256"] != sha256_file(part.directory / "matches.jsonl")
                    or recorded["unclassified_matches_sha256"] != sha256_file(part.directory / "unclassified-matches.jsonl")
                    or ("index_sha256" in recorded
                        and recorded["index_sha256"] != sha256_file(part.directory / "product-index.sqlite"))):
                raise ValueError(f"recorded normalization artifacts have changed: {part.input.name}")
        return result | {"run_digest": run_digest}
    if output.exists():
        raise ValueError(f"route output must be a new directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".route-run-", dir=output.parent) as temp:
        stage = Path(temp) / "run"
        stage.mkdir()
        result = _run_contents(snapshot, partitions, stage, max_depth=max_depth,
                               max_routes_per_match=max_routes_per_match, documented_links=links,
                               reported_inputs=reported_inputs, max_reported_depth=reported_depth)
        result = to_jsonable(configuration | result | {"run_id": run_id})
        result["run_digest"] = fingerprint(result)
        atomic_write_bytes(stage / "route-run.json", _json_bytes(result), mode=0o644)
        stage.rename(output)
        descriptor = os.open(output.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("snapshots", "receipts", "inventory", "adapter-census", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--universe-digest", required=True)
    pin = parser.add_mutually_exclusive_group(required=True)
    pin.add_argument("--normalizer", type=Path)
    pin.add_argument("--implementation-sha256")
    parser.add_argument("--partition-size", type=int, default=100_000)
    parser.add_argument("--max-depth", type=int, required=True)
    parser.add_argument("--max-routes-per-match", type=int, required=True)
    parser.add_argument("--sample-limit", type=int)
    parser.add_argument("--documented-links", type=Path)
    parser.add_argument("--reported-inputs", type=Path)
    parser.add_argument("--reported-review", type=Path, help="verified source and literature queue witnesses")
    parser.add_argument("--max-reported-depth", type=int)
    args = parser.parse_args(argv)
    if bool(args.reported_inputs) != bool(args.reported_review):
        parser.error("--reported-inputs and --reported-review must be provided together")
    links = (tuple(DocumentedLink(**row) for row in json.loads(args.documented_links.read_bytes()))
             if args.documented_links else ())
    coverage = load_coverage_plan(args.inventory, args.adapter_census, partition_size=args.partition_size)
    implementation = normalizer_digest(args.normalizer) if args.normalizer else args.implementation_sha256
    snapshot = load_universe(args.snapshots, args.universe_digest)
    result = run_routes(snapshot, args.receipts, args.output, coverage=coverage, implementation_sha256=implementation,
                        max_depth=args.max_depth, max_routes_per_match=args.max_routes_per_match, documented_links=links,
                        sample_limit=args.sample_limit,
                        reported_inputs=load_reported_inputs(args.reported_inputs, review=args.reported_review)
                        if args.reported_inputs else (),
                        max_reported_depth=args.max_reported_depth)
    print(canonical_json({key: result[key] for key in ("run_id", "coverage_scope", "record_counts", "routes_by_root_type")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
