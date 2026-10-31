"""The committed, offline-first curated seed table and the resolution API.

All normal operations read the committed seed (design decision 1);
refreshing it from primary sources happens only inside the explicit online
entry point ``bromodomain_triage.targets.seed_builder``.

:func:`resolve` maps a target mention (UniProt accession, primary gene
name or synonym, or protein name) to the :class:`DomainTarget` records of
that protein — one record per domain occurrence, never collapsed to a
per-protein record. Ambiguous unqualified mentions raise an explicit
:class:`AmbiguousTargetError` listing the candidates; unknown mentions
raise :class:`TargetNotFoundError`. Resolution never guesses (design.md
risk section).
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from .model import DomainTarget

#: Default committed location of the curated seed (path is configurable).
DEFAULT_SEED_PATH = Path("data/targets/targets_seed.json")

#: On-disk schema version of the seed document.
SEED_SCHEMA_VERSION = 1


class TargetResolutionError(ValueError):
    """Base error for failed target-mention resolution."""


class TargetNotFoundError(TargetResolutionError):
    """No curated target matched the mention (optionally: organism)."""


class AmbiguousTargetError(TargetResolutionError):
    """An unqualified mention matched more than one curated accession.

    ``candidates`` lists ``(accession, protein_name, organism)`` tuples so
    the caller can re-resolve with an organism qualifier — resolution never
    silently guesses between proteins.
    """

    def __init__(self, mention: str, candidates: list[tuple[str, str, str]]) -> None:
        self.mention = mention
        self.candidates = candidates
        listing = "; ".join(
            f"{acc} ({name}, {org})" for acc, name, org in candidates
        )
        super().__init__(
            f"ambiguous target mention {mention!r}: matches {len(candidates)}"
            f" accessions: {listing}; re-resolve with an organism qualifier"
        )


@dataclass(frozen=True)
class TargetSeed:
    """The loaded curated seed: metadata plus one record per domain."""

    schema_version: int
    built_at: str
    retrieval_date: str
    records: tuple[DomainTarget, ...]

    def accessions(self) -> list[str]:
        """Distinct curated accessions, sorted."""
        return sorted({r.accession for r in self.records})


def load_seed(path: str | Path = DEFAULT_SEED_PATH) -> TargetSeed:
    """Load and validate the committed seed table."""
    with open(path, encoding="utf-8") as handle:
        document = json.load(handle)
    if document.get("schema_version") != SEED_SCHEMA_VERSION:
        raise TargetResolutionError(
            f"seed schema_version {document.get('schema_version')!r} not"
            f" supported by this reader ({SEED_SCHEMA_VERSION}); rebuild the"
            " seed with bromodomain_triage.targets.seed_builder"
        )
    records = tuple(DomainTarget.from_dict(r) for r in document["records"])
    ids = [r.target_domain_id for r in records]
    if len(ids) != len(set(ids)):
        raise TargetResolutionError(
            "seed contains duplicate target_domain_ids; one record per"
            " domain occurrence is required"
        )
    return TargetSeed(
        schema_version=document["schema_version"],
        built_at=document["built_at"],
        retrieval_date=document["retrieval_date"],
        records=records,
    )


def _matches(
    mention: str, seed: TargetSeed
) -> dict[str, list[DomainTarget]]:
    """Group records whose accession, gene name, or protein name matches."""
    mention_folded = mention.casefold()
    hits: dict[str, list[DomainTarget]] = {}

    def _add(record: DomainTarget) -> None:
        hits.setdefault(record.accession, [])
        if record not in hits[record.accession]:
            hits[record.accession].append(record)

    for record in seed.records:
        if record.accession.casefold() == mention_folded:
            _add(record)  # accession match
        if any(name.casefold() == mention_folded for name in record.gene_names):
            _add(record)  # gene name / synonym match
        if record.protein_name.casefold() == mention_folded:
            _add(record)  # protein name match
    return hits


def resolve(
    mention: str,
    organism: str | None = None,
    *,
    seed: TargetSeed | None = None,
) -> list[DomainTarget]:
    """Resolve a target mention to its curated domain records.

    ``mention`` may be a UniProt accession, a primary gene name or gene
    synonym, or a protein (recommended/submitted) name; matching is
    case-insensitive and exact. Returns exactly one record per annotated
    domain occurrence of the matched protein, sorted by start — e.g.
    Q5A4W8 (CaBdf1) resolves to two records, 206-317 and 383-494 (spec
    scenario), each carrying its own domain sequence.

    If the mention matches curated proteins in more than one organism,
    ``organism`` (UniProt scientific name, case-insensitive exact match)
    disambiguates. Without a qualifier an ambiguous mention raises
    :class:`AmbiguousTargetError` listing the candidate accessions;
    an unknown mention raises :class:`TargetNotFoundError`. Resolution
    never guesses.
    """
    if seed is None:
        seed = load_seed()
    mention = (mention or "").strip()
    if not mention:
        raise TargetResolutionError("empty target mention")

    hits = _matches(mention, seed)
    if organism is not None and hits:
        organism_folded = organism.strip().casefold()
        hits = {
            accession: records
            for accession, records in hits.items()
            if any(r.organism.casefold() == organism_folded for r in records)
        }
        if not hits:
            raise TargetNotFoundError(
                f"target mention {mention!r} with organism {organism!r}"
                " matches no curated record"
            )

    if not hits:
        raise TargetNotFoundError(
            f"unknown target mention {mention!r}: no curated accession, gene"
            " name, or protein name matches"
        )
    if len(hits) > 1:
        candidates = sorted(
            (accession, records[0].protein_name, records[0].organism)
            for accession, records in hits.items()
        )
        raise AmbiguousTargetError(mention, candidates)
    (records,) = hits.values()
    return sorted(records, key=lambda r: (r.start, r.end))
