"""Append-only, type-partitioned storage for curated synthesis reactions."""

from __future__ import annotations

import fcntl
import json
import os
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, fields, replace
from hashlib import sha256
from pathlib import Path
from typing import Literal, cast

from bromodomain_triage.orchestration.models import canonical_json, fingerprint, to_jsonable
from bromodomain_triage.orchestration.persistence import atomic_write_bytes

from .matching import LigandMatch, StandardizedParticipant
from .models import SCHEMA_VERSION, Licence, ReactionRecord, SourceManifest
from .routes import Route
from .sources import admit_source

DEFAULT_STORE_DIR = Path("data/reactions/store")
MANIFEST_NAME = "manifest.json"
MAX_SHARD_BYTES = 64 * 1024 * 1024
RECORD_TYPES = ("reported", "text_mined", "generated")
RecordType = Literal["reported", "text_mined", "generated"]
_DIGEST = re.compile(r"[0-9a-f]{64}")


class ReactionStoreError(ValueError):
    """The append or read was rejected because the store contract was violated."""


class RecordTypeError(ReactionStoreError):
    """A selection must identify a single reaction type."""


def require_record_type(record_type: str) -> RecordType:
    if not isinstance(record_type, str) or record_type not in RECORD_TYPES:
        raise RecordTypeError("select one reaction record type; pooled counts, statistics and splits are refused")
    return cast(RecordType, record_type)


@dataclass(frozen=True)
class GeneratorProvenance:
    identity: str
    version: str
    template: str
    overall_record_id: str
    step_index: int

    def __post_init__(self) -> None:
        if not all(isinstance(value, str) and value.strip()
                   for value in (self.identity, self.version, self.template)):
            raise ReactionStoreError("generated step requires generator identity, version and template")
        if not _is_digest(self.overall_record_id) or type(self.step_index) is not int or self.step_index < 0:
            raise ReactionStoreError("generated step requires an overall-record identifier and nonnegative step index")


def _is_digest(value: object) -> bool:
    return isinstance(value, str) and _DIGEST.fullmatch(value) is not None


@dataclass(frozen=True, kw_only=True)
class StoredReaction(ReactionRecord):
    """Immutable logical route step with the original match and source metadata."""

    source_manifest_digest: str
    source_origin: str
    source_location: str
    source_record_sha256: str
    standardized_record_id: str
    standardization_version: str
    rdkit_version: str
    participants: tuple[StandardizedParticipant, ...]
    route_id: str
    route_position: int
    parent_product: str
    product_participant_index: int
    match: LigandMatch
    publication_id: str | None
    year: int | None
    evidence_kind: str | None
    source_fields: dict
    generator: GeneratorProvenance | None = None
    generated_reaction_smiles: str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        require_record_type(self.record_type)
        if any(not _is_digest(value) for value in (
            self.record_id, self.source_manifest_digest, self.source_record_sha256,
            self.standardized_record_id, self.universe_digest,
        )):
            raise ReactionStoreError("route step requires logical, source, standardization and universe digests")
        if not all(isinstance(value, str) and value.strip() for value in (
            self.source_location, self.source_origin, self.standardization_version, self.rdkit_version,
            self.route_id, self.parent_product,
        )):
            raise ReactionStoreError("route step lacks source, route or standardization provenance")
        if type(self.route_position) is not int or self.route_position < 1:
            raise ReactionStoreError("route position must be a positive integer")
        if not isinstance(self.match, LigandMatch) or self.match.universe_digest != self.universe_digest:
            raise ReactionStoreError("route step and ligand match must use the same frozen universe")
        if self.publication_id is not None and not (
            isinstance(self.publication_id, str) and self.publication_id.strip()
        ):
            raise ReactionStoreError("publication identifier must be nonempty or unknown")
        if self.year is not None and (type(self.year) is not int or not 1 <= self.year <= 9999):
            raise ReactionStoreError("publication year must be an integer year or unknown")
        if type(self.product_participant_index) is not int or self.product_participant_index < 0:
            raise ReactionStoreError("a nonnegative route product index is required")
        if not isinstance(self.participants, tuple) or not all(
            isinstance(p, StandardizedParticipant) for p in self.participants
        ) or not isinstance(self.source_fields, dict):
            raise ReactionStoreError("route step requires typed participants and source fields")
        if self.evidence_kind is not None and not (
            isinstance(self.evidence_kind, str) and self.evidence_kind.strip()
        ):
            raise ReactionStoreError("invalid source evidence kind")
        self._validate_type()
        if self.record_id != self.logical_id():
            raise ReactionStoreError("reaction record identifier does not match its provenance")

    def _validate_type(self) -> None:
        if self.record_type == "generated":
            if not isinstance(self.generator, GeneratorProvenance) or not (
                isinstance(self.generated_reaction_smiles, str) and self.generated_reaction_smiles.strip()
            ):
                raise ReactionStoreError("generated elementary step requires its generator and reaction SMILES")
            if self.source_fields or self.evidence_kind is not None or self.participants:
                raise ReactionStoreError("generated elementary step cannot carry primary reaction evidence")
            return
        if self.generator is not None or self.generated_reaction_smiles is not None:
            raise ReactionStoreError("overall reaction cannot carry elementary-step generation data")
        if self.record_type == "reported" and self.evidence_kind not in {"experimental_procedure", "reported_scheme"}:
            raise ReactionStoreError("reported reaction requires a compound-specific source evidence kind")
        if self.product_participant_index >= len(self.participants):
            raise ReactionStoreError("route product participant is missing")
        product = self.participants[self.product_participant_index]
        if product.role != "products" or product.inchikey != self.parent_product:
            raise ReactionStoreError("route product provenance does not identify a product participant")

    @staticmethod
    def _id_for(record_type, source_manifest_digest, standardized_record_id, universe_digest,
                route_id, route_position, generator) -> str:
        return fingerprint((SCHEMA_VERSION, record_type, source_manifest_digest, standardized_record_id,
                            universe_digest, route_id, route_position, generator))

    def logical_id(self) -> str:
        return self._id_for(self.record_type, self.source_manifest_digest, self.standardized_record_id,
                            self.universe_digest, self.route_id, self.route_position, self.generator)

    def to_dict(self) -> dict:
        return cast(dict, to_jsonable(self))

    @classmethod
    def from_dict(cls, data: dict) -> StoredReaction:
        values = dict(data)
        values["licence"] = Licence(**values["licence"])
        match = dict(values["match"])
        match["ledger_row_ids"] = tuple(match["ledger_row_ids"])
        values["match"] = LigandMatch(**match)
        values["participants"] = tuple(
            StandardizedParticipant(**(participant | {"source_locations": tuple(participant["source_locations"])}))
            for participant in values["participants"]
        )
        if values["generator"] is not None:
            values["generator"] = GeneratorProvenance(**values["generator"])
        return cls(**values)

    @classmethod
    def generated_from(cls, overall: StoredReaction, *, identity: str, version: str, template: str,
                       step_index: int, reaction_smiles: str) -> StoredReaction:
        """Attach an elementary step to an existing curated overall reaction."""
        if overall.record_type == "generated":
            raise ReactionStoreError("generator provenance must point to an overall reaction")
        generator = GeneratorProvenance(identity, version, template, overall.record_id, step_index)
        record_id = cls._id_for("generated", overall.source_manifest_digest, overall.standardized_record_id,
                                overall.universe_digest, overall.route_id, overall.route_position, generator)
        return replace(overall, record_id=record_id, record_type="generated", generator=generator,
                       generated_reaction_smiles=reaction_smiles, evidence_kind=None, source_fields={},
                       participants=())


def _publication(fields: dict) -> tuple[str | None, int | None]:
    provenance = fields.get("provenance") or {}
    publication = next((value for value in (
        fields.get("publication_id"), fields.get("patent_number"), provenance.get("doi"),
        provenance.get("patent"),
    ) if isinstance(value, str) and value.strip()), None)
    year = fields.get("year")
    if isinstance(year, str) and re.fullmatch(r"[0-9]{4}", year):
        year = int(year)
    return publication, year if type(year) is int and 1 <= year <= 9999 else None


def entries_from_route(route: Route, source_manifests: Mapping[str, SourceManifest]) -> tuple[StoredReaction, ...]:
    """Project route steps once, using the exact pinned manifest mapped to each input record ID."""
    result = []
    for step in route.steps:
        record = step.record
        source = record.source_record
        manifest = source_manifests.get(record.record_id)
        if manifest is None or manifest.source != source.source or manifest.licence != source.licence:
            raise ReactionStoreError(f"missing or inconsistent source manifest for {record.record_id}")
        source_digest = manifest.fingerprint
        record_type = require_record_type(source.record_type)
        publication, year = _publication(source.fields)
        record_id = StoredReaction._id_for(record_type, source_digest, record.record_id,
                                           record.universe_digest, route.route_id, step.position, None)
        result.append(StoredReaction(
            record_id, record_type, source.source, source.source_record_id, source.licence, record.universe_digest,
            source_manifest_digest=source_digest, source_origin=manifest.origin, source_location=source.source_location,
            source_record_sha256=record.source_record_sha256, standardized_record_id=record.record_id,
            standardization_version=record.standardization_version, rdkit_version=record.rdkit_version,
            participants=record.participants, route_id=route.route_id, route_position=step.position,
            parent_product=step.parent_product, product_participant_index=step.product_participant_index,
            match=route.match, publication_id=publication, year=year, evidence_kind=source.fields.get("evidence_kind"),
            source_fields=cast(dict, to_jsonable(source.fields)),
        ))
    return tuple(result)


def _payload(value: object) -> bytes:
    return (canonical_json(value) + "\n").encode("utf-8")


def _decode(payload: bytes) -> dict:
    document = json.loads(payload)
    if not isinstance(document, dict) or _payload(document) != payload:
        raise ReactionStoreError("store documents must use canonical JSON")
    return document


def _shard_path(record_type: str, digest: str) -> str:
    return f"{record_type}/{digest}.jsonl"


def _manifest(sources: Mapping[str, SourceManifest], shards: list[dict]) -> dict:
    licences = {fingerprint(source.licence): source.licence for source in sources.values()}
    counts = dict.fromkeys(RECORD_TYPES, 0)
    for shard in shards:
        counts[shard["record_type"]] += shard["record_count"]
    document = {"schema_version": SCHEMA_VERSION, "record_counts": counts,
                "sources": sources, "licences": licences,
                "shards": sorted(shards, key=lambda shard: shard["path"])}
    return cast(dict, to_jsonable(document | {"digest": fingerprint(document)}))


def _source_from_dict(data: dict) -> SourceManifest:
    return SourceManifest(**(data | {"licence": Licence(**data["licence"])}))


def _validate_source(source: SourceManifest) -> None:
    policy = admit_source(source)
    if policy.status == "source_refused":
        raise ReactionStoreError(f"source_refused: {policy.reason}")


def _validate_history(records: Mapping[str, StoredReaction], sources: Mapping[str, SourceManifest]) -> None:
    derived_fields = {"record_id", "record_type", "generator", "generated_reaction_smiles",
                      "participants", "source_fields", "evidence_kind"}
    for record in records.values():
        source = sources.get(record.source_manifest_digest)
        if source is None or (record.source, record.source_origin, record.licence) != (
            source.source, source.origin, source.licence
        ):
            raise ReactionStoreError(f"record {record.record_id} disagrees with its source manifest")
        if record.generator is not None:
            overall = records.get(record.generator.overall_record_id)
            if overall is None or overall.generator is not None or any(
                getattr(record, field.name) != getattr(overall, field.name)
                for field in fields(record) if field.name not in derived_fields
            ):
                raise ReactionStoreError(f"generated record {record.record_id} lacks its matching overall reaction")


def _mkdir_durable(path: Path) -> None:
    if path.is_dir():
        return
    _mkdir_durable(path.parent)
    path.mkdir(exist_ok=True)
    descriptor = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


class ReactionStore:
    """Readers see one verified manifest; writers publish it after syncing all new shards.

    The manifest is the commit point. An interrupted writer can leave an
    unreferenced shard, which is invisible to readers and reusable on retry.
    """

    def __init__(self, path: str | Path = DEFAULT_STORE_DIR) -> None:
        self.path = Path(path)

    def _read(self) -> tuple[dict, dict[str, SourceManifest], dict[str, StoredReaction]]:
        try:
            document = _decode((self.path / MANIFEST_NAME).read_bytes())
            sources = {key: _source_from_dict(source) for key, source in document["sources"].items()}
            for digest, source in sources.items():
                if source.fingerprint != digest:
                    raise ReactionStoreError("source manifest digest mismatch")
                _validate_source(source)
            if _payload(document) != _payload(_manifest(sources, document["shards"])):
                raise ReactionStoreError("manifest schema, digest, counts or provenance mismatch")
            records: dict[str, StoredReaction] = {}
            for shard in document["shards"]:
                for record in self._read_shard(shard):
                    if record.record_id in records:
                        raise ReactionStoreError(f"duplicate history entry {record.record_id}")
                    records[record.record_id] = record
            _validate_history(records, sources)
            return document, sources, records
        except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
            raise ReactionStoreError(f"invalid reaction store history at {self.path}: {exc}") from exc

    def _read_shard(self, shard: dict) -> list[StoredReaction]:
        record_type = require_record_type(shard["record_type"])
        digest = shard["sha256"]
        if not _is_digest(digest) or shard["path"] != _shard_path(record_type, digest):
            raise ReactionStoreError("invalid shard path or digest")
        payload = (self.path / shard["path"]).read_bytes()
        if sha256(payload).hexdigest() != digest:
            raise ReactionStoreError(f"shard digest mismatch: {shard['path']}")
        lines = payload.splitlines(keepends=True)
        if _payload(shard) != _payload(self._descriptor(record_type, payload, len(lines))) or not lines:
            raise ReactionStoreError(f"shard metadata mismatch: {shard['path']}")
        records = [StoredReaction.from_dict(_decode(line)) for line in lines]
        if any(record.record_type != record_type or _payload(record) != line
               for record, line in zip(records, lines, strict=True)):
            raise ReactionStoreError(f"shard contains invalid or unpartitioned records: {shard['path']}")
        if [record.record_id for record in records] != sorted(record.record_id for record in records):
            raise ReactionStoreError(f"shard records are out of order: {shard['path']}")
        return records

    @staticmethod
    def _descriptor(record_type: RecordType, payload: bytes, count: int) -> dict:
        digest = sha256(payload).hexdigest()
        return {"record_type": record_type, "path": _shard_path(record_type, digest),
                "sha256": digest, "record_count": count, "bytes": len(payload)}

    def _write_shard(self, record_type: RecordType, lines: list[bytes]) -> dict:
        payload = b"".join(lines)
        shard = self._descriptor(record_type, payload, len(lines))
        path = self.path / shard["path"]
        if path.exists():
            if path.read_bytes() != payload:
                raise ReactionStoreError(f"existing shard digest mismatch: {shard['path']}")
        else:
            atomic_write_bytes(path, payload, mode=0o644)
        return shard

    def _append_locked(self, descriptor: int, entries: Iterable[StoredReaction],
                       sources: Iterable[SourceManifest]) -> dict:
        path = self.path / MANIFEST_NAME
        initializing = not path.exists()
        if initializing:
            if any(self.path.glob("*/*.jsonl")):
                raise ReactionStoreError("reaction store manifest missing for existing history")
            document, old_sources, history = _manifest({}, []), {}, {}
        else:
            document, old_sources, history = self._read()
        new_sources = old_sources.copy()
        for source in sources:
            _validate_source(source)
            new_sources[source.fingerprint] = source
        added = {}
        for entry in entries:
            if not isinstance(entry, StoredReaction):
                raise ReactionStoreError("curated store accepts only typed reaction records")
            previous = history.get(entry.record_id) or added.get(entry.record_id)
            if previous is None:
                # Normalize and validate again so a mutated source field is never written unverified.
                added[entry.record_id] = StoredReaction.from_dict(_decode(_payload(entry)))
            elif _payload(previous) != _payload(entry):
                raise ReactionStoreError(f"conflicting contents for logical reaction {entry.record_id}")
        if not initializing and not added and old_sources == new_sources:
            return document
        _validate_history(history | added, new_sources)

        if initializing and added:
            # Publish the empty starting generation before writing any shards.
            # A missing manifest beside shards then always means damaged history.
            atomic_write_bytes(path, _payload(document), mode=0o644)

        shards = list(document["shards"])
        by_type = {kind: [] for kind in RECORD_TYPES}
        for record_id in sorted(added):
            record = added[record_id]
            by_type[record.record_type].append(_payload(record))
        for record_type, records in by_type.items():
            lines: list[bytes] = []
            size = 0
            for line in records:
                if lines and size + len(line) > MAX_SHARD_BYTES:
                    shards.append(self._write_shard(record_type, lines))
                    lines, size = [], 0
                lines.append(line)
                size += len(line)
            if lines:
                shards.append(self._write_shard(record_type, lines))

        os.fsync(descriptor)
        manifest = _manifest(new_sources, shards)
        atomic_write_bytes(path, _payload(manifest), mode=0o644)
        return manifest

    def append(self, entries: Iterable[StoredReaction], *, sources: Iterable[SourceManifest] = ()) -> dict:
        """Append a verified batch and return its committed manifest."""
        _mkdir_durable(self.path)
        descriptor = os.open(self.path, os.O_RDONLY | os.O_DIRECTORY)
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX)
            return self._append_locked(descriptor, entries, sources)
        finally:
            os.close(descriptor)

    def manifest(self) -> dict:
        """Return the manifest after verifying all committed shards."""
        return self._read()[0]

    def records(self, record_type: str) -> tuple[StoredReaction, ...]:
        record_type = require_record_type(record_type)
        records = self._read()[2]
        return tuple(records[key] for key in sorted(records) if records[key].record_type == record_type)

    def counts(self) -> dict[str, int]:
        return self.manifest()["record_counts"]

    def count(self, record_type: str) -> int:
        record_type = require_record_type(record_type)
        return self.counts()[record_type]
