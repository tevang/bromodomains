"""Bind reaction ligands to curated domains and pinned UniProt taxonomy."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from hashlib import sha256
import json

from bromodomain_triage.targets.model import DomainTarget

from .models import SCHEMA_VERSION
from .universe import UniverseSnapshot


@dataclass(frozen=True)
class TaxonomyPin:
    accession: str
    source_uri: str
    retrieved_at: str
    sha256: str
    release: str | None = None

    def read(self, content: bytes) -> dict:
        expected_uri = f"https://rest.uniprot.org/uniprotkb/{self.accession}.json"
        if self.source_uri != expected_uri or not self.retrieved_at:
            raise ValueError("a pinned UniProt accession URI and retrieval date are required")
        if sha256(content).hexdigest() != self.sha256:
            raise ValueError(f"UniProt content digest mismatch for {self.accession}")
        record = json.loads(content)
        if not isinstance(record, dict) or record.get("primaryAccession") != self.accession:
            raise ValueError(f"UniProt accession mismatch for {self.accession}")
        return record


@dataclass(frozen=True)
class LigandAnnotation:
    ligand_inchikey: str
    universe_digest: str
    target_domain_id: str
    uniprot_accession: str
    domain_start: int
    domain_end: int
    domain_sequence: str
    protein_name: str
    ncbi_taxon_id: int | None
    organism_scientific_name: str | None
    organism_resolution_status: str
    taxonomy_source: TaxonomyPin | None
    evidence_type: str
    ledger_row_ids: tuple[str, ...]
    schema_version: int = SCHEMA_VERSION


def _organism(domain: DomainTarget, record: dict | None) -> tuple[int | None, str | None, str]:
    if record is None:
        return None, None, "uniprot_unavailable"
    sequence_block = record.get("sequence")
    sequence = sequence_block.get("value") if isinstance(sequence_block, dict) else None
    if not isinstance(sequence, str) or sequence[domain.start - 1:domain.end] != domain.domain_sequence:
        return None, None, "domain_sequence_mismatch"
    organism = record.get("organism")
    if not isinstance(organism, dict):
        return None, None, "organism_unresolved"
    taxon_id = organism.get("taxonId")
    name = organism.get("scientificName")
    taxon_id = taxon_id if type(taxon_id) is int and taxon_id > 0 else None
    name = name if isinstance(name, str) and name.strip() else None
    if taxon_id is None and name is None:
        status = "organism_unresolved"
    elif taxon_id is None:
        status = "taxon_id_unavailable"
    elif name is None:
        status = "scientific_name_unavailable"
    else:
        status = "resolved"
    return taxon_id, name, status


def build_annotations(
    universe: UniverseSnapshot,
    ligand_ids: Iterable[str],
    taxonomy: Mapping[str, tuple[TaxonomyPin, bytes]],
) -> tuple[LigandAnnotation, ...]:
    """Emit one row for each ligand, curated domain and evidence type."""
    selected = set(ligand_ids)
    domains: dict[str, DomainTarget] = {}
    bindings: dict[tuple[str, str, str], set[str]] = {}
    for member in universe.document["members"]:
        ligand = member["compound_id"]
        if ligand not in selected:
            continue
        domain_id = member["target_domain_id"]
        domain = DomainTarget.from_dict(member["target"])
        if domain.target_domain_id != domain_id or domains.setdefault(domain_id, domain) != domain:
            raise ValueError("annotation requires a single consistent curated domain identity")
        bindings.setdefault((ligand, domain_id, member["evidence_type"]), set()).add(member["ledger_row_id"])
    if selected - {ligand for ligand, _, _ in bindings}:
        raise ValueError("annotation requires all selected ligands to belong to the frozen universe")

    sources: dict[str, tuple[TaxonomyPin, dict]] = {}
    for accession in sorted({domain.accession for domain in domains.values()} & taxonomy.keys()):
        pin, raw = taxonomy[accession]
        if pin.accession != accession:
            raise ValueError("UniProt taxonomy pin is filed under a different accession")
        sources[accession] = pin, pin.read(raw)

    rows = []
    for (ligand, domain_id, evidence), identifiers in sorted(bindings.items()):
        domain = domains[domain_id]
        pin, record = sources.get(domain.accession, (None, None))
        taxon_id, organism, status = _organism(domain, record)
        rows.append(LigandAnnotation(
            ligand, universe.digest, domain_id, domain.accession, domain.start, domain.end,
            domain.domain_sequence, domain.protein_name, taxon_id, organism, status, pin,
            evidence, tuple(sorted(identifiers)),
        ))
    return tuple(rows)
