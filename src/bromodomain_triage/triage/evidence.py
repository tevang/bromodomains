"""Offline adapters between committed triage artefacts and ledger content keys."""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.library import Library
from bromodomain_triage.chemotypes.matches import (
    FIXTURE_UNIVERSE_ID,
    load_fixture_hits,
    resolve_evidence_refs,
)
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.structures import store as structure_store
from bromodomain_triage.targets import TargetSeed, load_seed
from bromodomain_triage.triage.motifs import DisplayMotif
from bromodomain_triage.triage.tiers import CitationError, nearest_neighbours

REPO_ROOT = Path(__file__).resolve().parents[3]
MATCHES_PATH = (
    REPO_ROOT / "data" / "chemotypes" / f"matches_{FIXTURE_UNIVERSE_ID}.jsonl"
)
EXACT_LOOKUP_PATH = REPO_ROOT / "data" / "structures" / "exact_lookup_cache.json"


@dataclass(frozen=True)
class ExactStructureEvidence:
    bromodomain_entries: tuple[str, ...]
    non_bromodomain_entries: tuple[str, ...]
    retrieval_date: str
    label_basis: str

    @property
    def promiscuity_flag(self) -> str:
        if len(self.non_bromodomain_entries) >= 3:
            return "appears in ≥3 unrelated fragment campaigns"
        return ""


def load_match_rows(path: str | Path = MATCHES_PATH) -> dict[str, dict]:
    rows = [json.loads(line) for line in Path(path).read_text(encoding="utf-8").splitlines()]
    by_id = {str(row["compound_id"]): row for row in rows}
    if len(by_id) != len(rows):
        raise ValueError("match artefact contains duplicate compound IDs")
    if not rows:
        raise ValueError("match artefact is empty")
    provenance = {
        (row.get("library_version"), row.get("census_date"), row.get("census_fingerprint"))
        for row in rows
    }
    if len(provenance) != 1 or any(not value for value in next(iter(provenance))):
        raise ValueError("match artefact has missing or inconsistent census provenance")
    return by_id


def load_exact_structure_evidence(
    path: str | Path = EXACT_LOOKUP_PATH,
    *,
    fixture_csv: str | Path | None = None,
) -> dict[str, ExactStructureEvidence]:
    """Validate and read the eight public-fixture exact-structure lookups."""

    document = json.loads(Path(path).read_text(encoding="utf-8"))
    if document.get("schema_version") != 1:
        raise ValueError("unsupported exact-lookup cache schema")
    expected = {
        standardise_structure(hit.smiles).inchikey: hit.hit
        for hit in (load_fixture_hits() if fixture_csv is None else load_fixture_hits(fixture_csv))
    }
    lookups = document.get("lookups", {})
    if set(lookups) != set(expected):
        raise ValueError("exact-lookup cache does not cover exactly the disclosed eight hits")
    output: dict[str, ExactStructureEvidence] = {}
    for compound_id, hit_name in expected.items():
        record = lookups[compound_id]
        if record.get("compound_id") != compound_id or record.get("query", {}).get("name") != hit_name:
            raise ValueError(f"exact-lookup identity mismatch for {hit_name}")
        bromodomain: list[str] = []
        non_bromodomain: list[str] = []
        seen: set[str] = set()
        for entry in record["entries"]:
            pdb_id = str(entry["pdb_id"])
            if pdb_id in seen:
                raise ValueError(f"duplicate exact-lookup PDB entry {pdb_id} for {hit_name}")
            seen.add(pdb_id)
            label = entry.get("label")
            if label == "bromodomain":
                bromodomain.append(pdb_id)
            elif label == "non-bromodomain":
                non_bromodomain.append(pdb_id)
            else:
                raise ValueError(f"unknown exact-lookup label {label!r} for {hit_name}")
        output[compound_id] = ExactStructureEvidence(
            tuple(sorted(bromodomain)),
            tuple(sorted(non_bromodomain)),
            str(record["retrieval_date"]),
            str(record["label_basis"]),
        )
    return output


def refs_from_rows(rows: Sequence[Mapping[str, object]]) -> tuple[dict, ...]:
    """Copy the stable five-field citation key; never export ledger UUIDs."""

    fields = (
        "evidence_type",
        "provenance_kind",
        "provenance_ref",
        "compound_id",
        "target_domain_id",
    )
    return tuple({field: str(row[field]) for field in fields} for row in rows)


def direct_pose_refs(
    ledger: Ledger, compound_id: str, seed: TargetSeed
) -> tuple[dict, ...]:
    seeded_domains = {
        f"{record.accession}:{record.start}-{record.end}" for record in seed.records
    }
    rows = [
        row
        for row in ledger.query(
            {"compound_id": compound_id, "evidence_type": "structural_pose"}
        )
        if row["target_domain_id"] in seeded_domains
    ]
    return refs_from_rows(rows)


def motif_ledger_refs(
    displays: Sequence[DisplayMotif],
    library: Library,
    ledger: Ledger,
    *,
    structure_store_path: str | Path | None = None,
) -> dict[str, tuple[dict, ...]]:
    """Resolve displayed motif IDs to their committed KAc-contact pose rows.

    The library's ``ligand_instance`` chain is the ligand chain, whereas the
    canonical ledger provenance suffix is ``domain_chain``. The corresponding
    retained/contacting store record supplies that domain chain explicitly.
    """

    store_path = Path(
        structure_store_path
        or (REPO_ROOT / "data" / "structures" / "structure_evidence.jsonl")
    )
    store_records = list(structure_store.read_records(store_path)) if displays else []
    output: dict[str, tuple[dict, ...]] = {}
    for display in displays:
        motif = library.by_id[display.motif_id]
        refs: list[dict] = []
        for justification in motif.justification:
            candidates = [
                record
                for record in store_records
                if record.get("retained") is True
                and record.get("contacts_kac_asn") is True
                and record.get("pdb_id") == justification.pdb_id
                and record.get("ccd") == justification.ccd
                and record.get("ligand_instance") == justification.ligand_instance
                and record.get("target_domain_id") == justification.target_domain_id
                and record.get("kac_asn_position") == justification.kac_asn_position
            ]
            if len(candidates) != 1 or not candidates[0].get("domain_chain"):
                raise CitationError(
                    f"motif {motif.id} justification resolved to "
                    f"{len(candidates)} retained store records"
                )
            domain_chain = candidates[0]["domain_chain"]
            provenance_ref = (
                f"{justification.pdb_id}/{justification.ccd}/{domain_chain}"
            )
            rows = ledger.query(
                {
                    "evidence_type": "structural_pose",
                    "provenance_kind": "pdb_id",
                    "provenance_ref": provenance_ref,
                    "target_domain_id": justification.target_domain_id,
                }
            )
            if len(rows) != 1:
                raise CitationError(
                    f"motif {motif.id} justification {provenance_ref} "
                    f"resolved to {len(rows)} ledger rows"
                )
            refs.extend(refs_from_rows(rows))
        output[motif.id] = tuple(refs)
    return output


def nearest_ledger_refs(
    match_row: Mapping[str, object],
    ledger: Ledger,
    binder_sets: Sequence[str],
    *,
    include_all_neighbours: bool = False,
    seed: TargetSeed | None = None,
) -> dict[str, dict[str, tuple[dict, ...]]]:
    """Resolve NN binders to public rows for tiering and cited analogue selection."""

    pdb_seed = (seed or load_seed()) if "pdb" in binder_sets else None
    output: dict[str, dict[str, tuple[dict, ...]]] = {}
    for binder_set in binder_sets:
        neighbours = nearest_neighbours(match_row, binder_set)
        selected = neighbours if include_all_neighbours else neighbours[:1]
        output[binder_set] = {}
        for neighbour in selected:
            binder_id = str(neighbour["binder_compound_id"])
            if binder_set == "pdb":
                # Recurrence adds non-bromodomain poses for these same public
                # compounds; analogue/tier evidence remains seed-domain scoped.
                assert pdb_seed is not None
                output[binder_set][binder_id] = direct_pose_refs(
                    ledger, binder_id, pdb_seed
                )
                continue
            rows = ledger.query(
                {"compound_id": binder_id, "evidence_type": "direct_measurement"}
            )
            # ChEMBL and the disclosed screen share direct_measurement; a binder ID
            # cannot be the confidential query unless it also has public ChEMBL refs.
            rows = [row for row in rows if row["provenance_kind"] == "chembl_activity_id"]
            output[binder_set][binder_id] = refs_from_rows(rows)
    return output


def resolve_claim_citations(
    ledger: Ledger, claims: Mapping[str, Sequence[Mapping[str, object]]]
) -> dict[str, tuple[str, ...]]:
    """Fail hard unless every claim ref resolves to exactly one fresh-ledger row.

    Returns the environment-local row IDs for rendering only after successful
    resolution. Committed CSV content keeps stable content keys and never hinges
    on these per-environment UUIDs.
    """

    flat_refs: list[Mapping[str, object]] = []
    spans: list[tuple[str, int, int]] = []
    for claim, refs in claims.items():
        if not refs:
            raise CitationError(f"claim {claim!r} has an empty citation set")
        start = len(flat_refs)
        flat_refs.extend(refs)
        spans.append((claim, start, len(flat_refs)))
    resolved = resolve_evidence_refs(ledger, flat_refs)
    for (ref, row_ids) in resolved:
        if len(row_ids) != 1:
            raise CitationError(
                "claim reference resolved to "
                f"{len(row_ids)} rows (expected exactly one): {json.dumps(ref, sort_keys=True)}"
            )
    return {
        claim: tuple(resolved[index][1][0] for index in range(start, end))
        for claim, start, end in spans
    }


__all__ = [
    "EXACT_LOOKUP_PATH",
    "ExactStructureEvidence",
    "MATCHES_PATH",
    "direct_pose_refs",
    "load_exact_structure_evidence",
    "load_match_rows",
    "motif_ledger_refs",
    "nearest_ledger_refs",
    "refs_from_rows",
    "resolve_claim_citations",
]
