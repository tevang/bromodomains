"""Conservative overlap checks against named, content-pinned training inputs.

The decoder receives the verified bytes and must yield every standardized record;
parse errors must raise rather than silently skip records. Participant roles are
those assigned by the source adapters: reactants, agents, products. All three
roles contribute to identity, retaining multiplicity and ignoring within-role order.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
import re
from typing import Callable, Iterable, Literal

from .store import require_record_type

IDENTITY_VERSION = "overall-reaction-v1"


@dataclass(frozen=True)
class TrainingInput:
    name: str
    sha256: str
    content: bytes | None
    decode: Callable[[bytes], Iterable[object]]

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("training input must have a name")
        if not isinstance(self.sha256, str) or not re.fullmatch(r"[0-9a-f]{64}", self.sha256):
            raise ValueError("training input requires a SHA-256 pin")
        if self.content is not None and not isinstance(self.content, bytes):
            raise TypeError("training content must be bytes or unavailable")
        if not callable(self.decode):
            raise TypeError("training decoder must be callable")


@dataclass(frozen=True)
class OverlapMatch:
    training_input: str
    training_sha256: str
    source: str
    source_record_id: str
    record_id: str
    basis: Literal["source_record", "overall_reaction"]
    original_source: str | None = None
    original_source_record_id: str | None = None


@dataclass(frozen=True)
class OverlapResult:
    record_id: str
    status: Literal["overlap", "disjoint", "unresolved"]
    matches: tuple[OverlapMatch, ...]
    reasons: tuple[str, ...]


def _original(record: object, parents: dict[str, object]) -> object | None:
    generator = getattr(record, "generator", None)
    if getattr(record, "record_type", None) == "generated":
        parent = parents.get(getattr(generator, "overall_record_id", None))
        if parent is None or getattr(parent, "record_type", None) == "generated":
            return None
        return parent
    return record


def _source(record: object | None) -> tuple[str, str] | None:
    if record is None:
        return None
    source_record = getattr(record, "source_record", record)
    source = getattr(source_record, "source", None)
    identifier = getattr(source_record, "source_record_id", None)
    if not all(isinstance(value, str) and value.strip() for value in (source, identifier)):
        return None
    return source, identifier


def _mapped_source(record: object | None, resolver: Callable) -> tuple[str, str] | None:
    if record is None:
        return None
    value = resolver(record)
    if not isinstance(value, tuple) or len(value) != 2 or not all(
        isinstance(part, str) and part.strip() for part in value
    ):
        return None
    return value


def _identity(record: object | None) -> tuple | None:
    if record is None:
        return None
    version = getattr(record, "standardization_version", None)
    rdkit = getattr(record, "rdkit_version", None)
    participants = getattr(record, "participants", None)
    if not version or not rdkit or participants is None:
        return None
    sides: dict[str, list[str]] = {role: [] for role in ("reactants", "agents", "products")}
    for participant in participants:
        role = getattr(participant, "role", None)
        key = getattr(participant, "inchikey", None)
        if (role not in sides or getattr(participant, "status", None) != "standardized"
                or not isinstance(key, str) or not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key)):
            return None
        sides[role].append(key)
    if not sides["reactants"] or not sides["products"]:
        return None
    return (IDENTITY_VERSION, version, rdkit, *(tuple(sorted(sides[role])) for role in sides))


def compare_overlap(candidates: Iterable[object], training: Iterable[TrainingInput], *,
                    record_type: str, overall_records: Iterable[object] = (),
                    original_identity: Callable[[object], tuple[str, str] | None] = _source) -> tuple[OverlapResult, ...]:
    """Compare a single record type; failed/incomplete comparisons remain unresolved.

    ``overall_records`` supplies the original, non-generated store rows referenced
    by generated candidates. Training decoders must provide original overall rows.
    ``original_identity`` can map a redistributed record to its explicitly known
    original (namespace, record ID). The default uses its declared source and ID.
    Publication IDs are deliberately not treated as source-record identities.
    """
    require_record_type(record_type)
    candidates, training, overall_records = tuple(candidates), tuple(training), tuple(overall_records)
    if not training or len({item.name for item in training}) != len(training):
        raise ValueError("one or more uniquely named pinned training inputs are required")
    if any(getattr(row, "record_type", getattr(getattr(row, "source_record", None), "record_type", None)) != record_type for row in candidates):
        raise ValueError("candidates must all have the requested record type")
    parents = {row.record_id: row for row in overall_records}
    if len(parents) != len(overall_records):
        raise ValueError("overall record ids must be unique")
    loaded = []
    for item in training:
        rows = []
        failure = None
        if item.content is None:
            failure = "training bytes unavailable"
        elif sha256(item.content).hexdigest() != item.sha256:
            failure = "training digest mismatch"
        else:
            try:
                rows.extend(item.decode(item.content))
            except Exception:
                failure = "training decoding incomplete"
        loaded.append((item, rows, failure))

    results = []
    for candidate in candidates:
        original = _original(candidate, parents)
        source = _mapped_source(original, original_identity)
        identity = _identity(original)
        reasons = []
        matches = []
        if source is None or identity is None:
            reasons.append("candidate source or reaction identity unavailable")
        for item, rows, failure in loaded:
            if failure:
                reasons.append(f"{item.name}: {failure}")
            for row in rows:
                if getattr(row, "record_type", getattr(getattr(row, "source_record", None), "record_type", None)) == "generated":
                    reasons.append(f"{item.name}: generated training record has no resolved overall reaction")
                    continue
                training_source, training_identity = _mapped_source(row, original_identity), _identity(row)
                provenance = _source(row)
                if training_source is None or training_identity is None or provenance is None:
                    reasons.append(f"{item.name}: training record identity unavailable")
                elif identity is not None and identity[:3] != training_identity[:3]:
                    reasons.append(f"{item.name}: incompatible identity versions")
                for basis, equal in (("source_record", source is not None and source == training_source),
                                     ("overall_reaction", identity is not None and identity == training_identity)):
                    if equal and provenance is not None:
                        matches.append(OverlapMatch(item.name, item.sha256, *provenance,
                                                    str(getattr(row, "record_id", provenance[1])), basis,
                                                    *(training_source or (None, None))))
        status = "overlap" if matches else "unresolved" if reasons else "disjoint"
        results.append(OverlapResult(candidate.record_id, status, tuple(matches), tuple(dict.fromkeys(reasons))))
    return tuple(results)


def disjoint_split(candidates: Iterable[object], results: Iterable[OverlapResult], *, record_type: str) -> tuple[object, ...]:
    """Return only records whose complete comparisons found no overlap."""
    require_record_type(record_type)
    candidates, results = tuple(candidates), tuple(results)
    by_id = {result.record_id: result for result in results}
    if len(by_id) != len(results) or len({row.record_id for row in candidates}) != len(candidates):
        raise ValueError("record and result ids must be unique")
    if set(by_id) != {row.record_id for row in candidates}:
        raise ValueError("results must cover exactly the candidates")
    if any(getattr(row, "record_type", getattr(getattr(row, "source_record", None), "record_type", None)) != record_type for row in candidates):
        raise ValueError("candidates must all have the requested record type")
    return tuple(row for row in candidates if by_id[row.record_id].status == "disjoint")
