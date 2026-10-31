"""The immutable domain-level target identity record (design decision 3).

A protein target in this workflow is identified by UniProt accession PLUS
bromodomain boundaries PLUS the domain sequence (project conventions):
:class:`DomainTarget` is the single object carrying that identity. Every
curated seed record, every resolution result, and every ledger row's
``target_domain_id``/``target_sequence`` pair derives from it.

``target_domain_id`` is a *derived* property — never stored separately —
so the ``<UniProt>:<start>-<end>`` format cannot drift (design.md).
"""

from __future__ import annotations

import re
from dataclasses import dataclass

#: ``<UniProt>:<start>-<end>`` — the same identity format the evidence
#: ledger validates against (ledger.validation.TARGET_DOMAIN_ID_RE).
TARGET_DOMAIN_ID_RE = re.compile(
    r"^(?P<uniprot>[A-Z0-9]+):(?P<start>[0-9]+)-(?P<end>[0-9]+)$"
)

#: Domain sequence: amino-acid letters only (same check as the ledger).
SEQUENCE_RE = re.compile(r"^[A-Z]+$")


@dataclass(frozen=True)
class DomainTarget:
    """One annotated bromodomain occurrence on one UniProt protein.

    Fields per design decision 3 (``gene_names`` is additionally required
    by the resolution API, task 2.1):

    - ``accession``: UniProt accession of the protein carrying the domain.
    - ``start`` / ``end``: 1-based inclusive annotated domain boundaries
      (InterPro IPR001487 / Pfam PF00439 in the curated seed).
    - ``domain_sequence``: the protein subsequence spanned by the
      boundaries; ``len == end - start + 1``.
    - ``organism`` / ``protein_name``: identity of the parent protein.
    - ``gene_names``: primary gene name(s) and synonyms for resolution.
    - ``interpro_match_id``: the InterPro entry the boundaries come from
      (``IPR001487`` in the seed).
    - ``source``: annotation provenance — source database(s).
    - ``retrieved_at``: ISO date the primary source was retrieved.
    """

    accession: str
    start: int
    end: int
    domain_sequence: str
    organism: str
    protein_name: str
    interpro_match_id: str
    source: str
    retrieved_at: str
    gene_names: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        match = TARGET_DOMAIN_ID_RE.match(f"{self.accession}:{self.start}-{self.end}")
        if match is None or not (1 <= self.start <= self.end):
            raise ValueError(
                f"invalid domain identity {self.accession!r}:{self.start}-{self.end}"
                " (expected UniProt accession and 1 <= start <= end)"
            )
        if not SEQUENCE_RE.match(self.domain_sequence):
            raise ValueError(
                f"{self.target_domain_id}: domain_sequence must contain"
                " amino-acid letters only"
            )
        if len(self.domain_sequence) != self.end - self.start + 1:
            raise ValueError(
                f"{self.target_domain_id}: sequence length"
                f" {len(self.domain_sequence)} != end - start + 1"
                f" ({self.end - self.start + 1}) — sequence must match the"
                " annotated boundaries exactly"
            )
        for field in ("organism", "protein_name", "interpro_match_id", "source", "retrieved_at"):
            value = getattr(self, field)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{self.target_domain_id}: {field} must be a non-empty string")
        object.__setattr__(self, "gene_names", tuple(self.gene_names))

    @property
    def target_domain_id(self) -> str:
        """Derived ``<UniProt>:<start>-<end>`` identity (never stored)."""
        return f"{self.accession}:{self.start}-{self.end}"

    def to_dict(self) -> dict:
        """JSON-serialisable form used by the seed table on disk."""
        return {
            "accession": self.accession,
            "start": self.start,
            "end": self.end,
            "domain_sequence": self.domain_sequence,
            "organism": self.organism,
            "protein_name": self.protein_name,
            "interpro_match_id": self.interpro_match_id,
            "source": self.source,
            "retrieved_at": self.retrieved_at,
            "gene_names": list(self.gene_names),
        }

    @classmethod
    def from_dict(cls, record: dict) -> DomainTarget:
        """Inverse of :meth:`to_dict`; validates on construction."""
        return cls(
            accession=record["accession"],
            start=int(record["start"]),
            end=int(record["end"]),
            domain_sequence=record["domain_sequence"],
            organism=record["organism"],
            protein_name=record["protein_name"],
            interpro_match_id=record["interpro_match_id"],
            source=record["source"],
            retrieved_at=record["retrieved_at"],
            gene_names=tuple(record.get("gene_names", ())),
        )
