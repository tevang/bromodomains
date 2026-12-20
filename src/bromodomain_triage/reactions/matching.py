"""One-time reaction standardization and frozen-universe product matching."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from typing import Iterable, Iterator, Literal

from rdkit import Chem, rdBase

from bromodomain_triage.chemistry.errors import StandardisationError
from bromodomain_triage.chemistry.standardise import INCHIKEY_RE, standardise_structure, stereo_counts
from bromodomain_triage.orchestration.models import canonical_json, fingerprint
from ._participants import Role, SourceParticipant, identity_input, ord_participants, reaction_smiles_participants
from .adapters import AdapterEvent, CorpusRecord
from .models import SCHEMA_VERSION
from .universe import UniverseSnapshot

STANDARDIZATION_VERSION = "reaction-parent-v1"


@dataclass(frozen=True)
class StandardizedParticipant:
    role: Role
    source_role: str | None
    source_locations: tuple[str, ...]
    source_structure: str | None
    structure_format: str | None
    status: Literal["standardized", "missing_structure", "parse_failure"]
    before_sha256: str | None
    after_sha256: str | None = None
    parent_smiles: str | None = None
    inchikey: str | None = None
    reason: str | None = None


@dataclass(frozen=True)
class StandardizedReaction:
    source_record: CorpusRecord
    record_id: str
    universe_digest: str
    source_record_sha256: str
    participants: tuple[StandardizedParticipant, ...]
    status: Literal["standardized", "partial", "missing_product_structure", "parse_failure"]
    reason: str | None = None
    cx_fragment_groups: tuple[tuple[int, ...], ...] = ()
    standardization_version: str = STANDARDIZATION_VERSION
    rdkit_version: str = rdBase.rdkitVersion
    schema_version: int = SCHEMA_VERSION


@dataclass(frozen=True)
class LigandMatch:
    record_id: str
    universe_digest: str
    participant_index: int
    product_inchikey: str
    ligand_inchikey: str
    comparison: Literal["full_inchikey", "inchikey_block"]
    ledger_row_ids: tuple[str, ...]
    before_sha256: str
    after_sha256: str
    schema_version: int = SCHEMA_VERSION

    @property
    def is_candidate(self) -> bool:
        return self.comparison == "inchikey_block"

    @property
    def binding_subject_inchikey(self) -> str:
        """The original subject of the referenced ledger evidence."""
        return self.ligand_inchikey


@dataclass(frozen=True)
class NormalizedEvent:
    adapter_event: AdapterEvent
    record: StandardizedReaction | None = None
    matches: tuple[LigandMatch, ...] = ()


@dataclass(frozen=True)
class _Parent:
    smiles: str | None = None
    inchikey: str | None = None
    sha256: str | None = None
    error: str | None = None


def _raw_bytes(raw: object) -> bytes:
    if isinstance(raw, bytes):
        return raw
    if isinstance(raw, str):
        return raw.encode("utf-8")
    return canonical_json(raw).encode("utf-8")


def _parent_for(prepared: str) -> _Parent:
    try:
        result = standardise_structure(prepared)
        if any(marker in prepared for marker in ("@", "/", "\\")):
            before = stereo_counts(result.pre_tautomer_mol)
            after = stereo_counts(result.parent_mol)
            if after.assigned < before.assigned:
                return _Parent(error="standardization dropped assigned stereochemistry")
    except (StandardisationError, ValueError, RuntimeError) as exc:
        return _Parent(error=str(exc))
    digest = fingerprint((STANDARDIZATION_VERSION, rdBase.rdkitVersion, result.parent_smiles, result.inchikey))
    return _Parent(result.parent_smiles, result.inchikey, digest)


class ReactionStandardizer:
    """Consume raw adapter records, sharing results for identical map-free inputs."""

    def __init__(self, universe_digest: str, *, cache_size: int = 32768):
        if not universe_digest or cache_size < 0:
            raise ValueError("a universe digest and nonnegative cache size are required")
        self.universe_digest = universe_digest
        self._parent_for = lru_cache(maxsize=cache_size)(_parent_for)

    def _participant(self, source: SourceParticipant) -> StandardizedParticipant:
        raw = source.source_structure
        common = (source.role, source.source_role, source.locations, raw, source.structure_format)
        if raw is None:
            return StandardizedParticipant(*common, "missing_structure", None,
                                           reason="source supplies no supported structural identifier")
        before = (fingerprint((raw, source.cx_extension, source.locations)) if source.cx_extension
                  else sha256(raw.encode("utf-8")).hexdigest())
        try:
            assert source.identity_input is not None and source.structure_format is not None
            prepared = identity_input(source.identity_input, source.structure_format)
            parent = self._parent_for(prepared)
        except (ValueError, RuntimeError) as exc:
            parent = _Parent(error=str(exc))
        if parent.error:
            return StandardizedParticipant(*common, "parse_failure", before, reason=parent.error)
        return StandardizedParticipant(*common, "standardized", before, parent.sha256, parent.smiles, parent.inchikey)

    def standardize(self, record: CorpusRecord) -> StandardizedReaction:
        if not isinstance(record, CorpusRecord):
            raise TypeError("standardization requires a raw CorpusRecord and accepts it only on entry")
        content_sha256 = sha256(_raw_bytes(record.raw)).hexdigest()
        record_id = fingerprint((record.record_type, record.source, record.source_record_id,
                                 record.source_location, content_sha256))
        common = (record, record_id, self.universe_digest, content_sha256)
        cx_groups: tuple[tuple[int, ...], ...] = ()
        try:
            reaction_smiles = record.fields.get("reaction_smiles")
            if isinstance(reaction_smiles, str):
                source_participants, cx_groups = reaction_smiles_participants(reaction_smiles)
            else:
                source_participants = ord_participants(record.fields)
            participants = tuple(self._participant(source) for source in source_participants)
        except (ValueError, RuntimeError) as exc:
            return StandardizedReaction(*common, (), "parse_failure", str(exc))

        available_products = any(p.role == "products" and p.status == "standardized" for p in participants)
        if not available_products:
            failure = any(p.role == "products" and p.status == "parse_failure" for p in participants)
            status = "parse_failure" if failure else "missing_product_structure"
            reason = "source has no standardizable product structure"
        elif any(p.status != "standardized" for p in participants):
            status, reason = "partial", "some participant structures are unresolved"
        else:
            status, reason = "standardized", None
        return StandardizedReaction(*common, participants, status, reason, cx_groups)


def _graph_without_stereo_or_isotopes(smiles: str) -> str:
    """Compare already-standardized parent graphs, allowing only the named differences."""
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None or molecule.GetNumAtoms() == 0:
        raise ValueError("invalid standardized parent SMILES")
    Chem.RemoveStereochemistry(molecule)
    for atom in molecule.GetAtoms():
        atom.SetIsotope(0)
    return Chem.MolToSmiles(Chem.RemoveHs(molecule), isomericSmiles=False)


class LigandMatcher:
    """Resolve products to the original ligand and evidence rows in one snapshot."""

    def __init__(self, universe: UniverseSnapshot):
        self.universe_digest = universe.digest
        self._graph = lru_cache(maxsize=8192)(_graph_without_stereo_or_isotopes)
        self._parents: dict[str, str] = {}
        evidence = defaultdict(set)
        families = defaultdict(set)
        for member in universe.document["members"]:
            key, parent = member["compound_id"], member["parent_smiles"]
            if not INCHIKEY_RE.fullmatch(key) or not parent:
                raise ValueError("snapshot member has invalid standardized identity")
            if self._parents.setdefault(key, parent) != parent:
                raise ValueError("snapshot member has conflicting standardized parents")
            evidence[key].add(member["ledger_row_id"])
            families[key[:14]].add(key)
        self._evidence = {key: tuple(sorted(ids)) for key, ids in evidence.items()}
        self._families = {block: tuple(sorted(keys)) for block, keys in families.items()}

    def match(self, record: StandardizedReaction) -> tuple[LigandMatch, ...]:
        if not isinstance(record, StandardizedReaction) or record.universe_digest != self.universe_digest:
            raise ValueError("matching requires a record standardized for the same frozen universe")
        matches = []
        for index, product in enumerate(record.participants):
            key = product.inchikey
            if product.role != "products" or product.status != "standardized" or key is None:
                continue
            for ligand in self._families.get(key[:14], ()):
                if key == ligand:
                    comparison = "full_inchikey"
                else:
                    assert product.parent_smiles is not None
                    if self._graph(product.parent_smiles) != self._graph(self._parents[ligand]):
                        continue
                    comparison = "inchikey_block"
                assert product.before_sha256 is not None and product.after_sha256 is not None
                matches.append(LigandMatch(record.record_id, self.universe_digest, index, key, ligand,
                                           comparison, self._evidence[ligand], product.before_sha256,
                                           product.after_sha256))
        return tuple(matches)


def iter_normalized(
    events: Iterable[AdapterEvent], standardizer: ReactionStandardizer, matcher: LigandMatcher,
) -> Iterator[NormalizedEvent]:
    """Yield results lazily and retain all source-level completion and failure events."""
    if standardizer.universe_digest != matcher.universe_digest:
        raise ValueError("standardizer and matcher require the same frozen universe")
    for event in events:
        if event.status == "record":
            if event.record is None:
                raise ValueError("record event lacks a source record")
            record = standardizer.standardize(event.record)
            yield NormalizedEvent(event, record, matcher.match(record))
        else:
            yield NormalizedEvent(event)
