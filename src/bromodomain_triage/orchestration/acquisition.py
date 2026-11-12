"""Candidate-only acquisition and coordinator-only legacy writer adapters.

Workers in this module never receive a ledger or chemistry registry.  Their
outputs are ordinary versioned candidate envelopes.  The two ``publish_*``
functions are deliberately separate and are the only functions here that
accept write-capable stores.
"""
from __future__ import annotations

import json
import os
import tempfile
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

from bromodomain_triage.bioactivity.ledger_writer import write_bioactivity_rows
from bromodomain_triage.bioactivity.miner import (
    MINER_RULE_FINGERPRINT as BIOACTIVITY_RULE_FINGERPRINT,
    retrieve_bioactivity_candidates,
)
from bromodomain_triage.bioactivity.store import LICENCES as BIOACTIVITY_LICENCES
from bromodomain_triage.bioactivity.store import read_records as read_bioactivity_records
from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.promiscuity.availability import read_availability_store
from bromodomain_triage.promiscuity.observations import read_observations
from bromodomain_triage.structures.errors import RcsbError, StructureMiningError
from bromodomain_triage.structures.ledger_writer import write_structural_pose_rows
from bromodomain_triage.structures.miner import (
    MINER_RULE_FINGERPRINT as STRUCTURE_RULE_FINGERPRINT,
    mine_entry,
)
from bromodomain_triage.structures.store import load_cache, read_records as read_structure_records
from bromodomain_triage.targets.seed import TargetSeed

from .models import CandidateBatch, CoverageRecord, TargetIdentity, TargetScope, fingerprint


def target_scope_from_seed(
    seed: TargetSeed,
    *,
    scope_id: str = "curated-targets-v1",
    accessions: set[str] | None = None,
) -> TargetScope:
    """Convert curated domains to the exact orchestration target identity."""
    records = [
        record for record in seed.records
        if accessions is None or record.accession in accessions
    ]
    if not records:
        raise ValueError("selected target scope is empty")
    return TargetScope(
        scope_id=scope_id,
        targets=tuple(
            TargetIdentity(
                target_domain_id=record.target_domain_id,
                target_sequence=record.domain_sequence,
            )
            for record in sorted(records, key=lambda item: item.target_domain_id)
        ),
    )


def _coverage(
    coverage_id: str,
    source: str,
    scope: TargetScope,
    status: str,
    records: Sequence[Mapping[str, object]],
    *,
    reason: str = "",
    domain_group: str | None = None,
    proof_document: object | None = None,
) -> CoverageRecord:
    proof = fingerprint(proof_document) if proof_document is not None else None
    return CoverageRecord(
        coverage_id=coverage_id,
        source=source,
        target_scope=scope,
        domain_group=domain_group,
        status=status,
        coverage_proof=proof,
        record_count=len(records),
        reason=reason,
    )


def _batch(
    batch_id: str,
    tool: str,
    source: str,
    scope: TargetScope,
    records: Sequence[Mapping[str, object]],
    *,
    retrieval_provenance: Mapping[str, object],
    licences: Mapping[str, str],
    status: str = "completed",
    coverage_status: str = "completed",
    refusal_reason: str | None = None,
    domain_group: str | None = None,
    coverage_proof: object | None = None,
) -> CandidateBatch:
    candidates = tuple(dict(record) for record in records)
    if not candidates and status == "completed":
        status = "completed_empty"
    coverage = _coverage(
        batch_id + ":coverage", source, scope, coverage_status, candidates,
        reason=refusal_reason or "", domain_group=domain_group,
        proof_document=coverage_proof,
    )
    return CandidateBatch(
        batch_id=batch_id,
        tool=tool,
        source=source,
        target_scope=scope,
        candidates=candidates,
        coverage=(coverage,),
        status=status,
        retrieval_provenance=dict(retrieval_provenance),
        licences=dict(licences),
        refusal_reason=refusal_reason,
    )


def _atomic_jsonl(path: Path, records: Sequence[Mapping[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            for record in records:
                handle.write(json.dumps(record, sort_keys=True) + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def structure_entry_candidates(
    pdb_id: str,
    *,
    seed: TargetSeed,
    target_scope: TargetScope,
    staging_dir: str | Path,
    fetch_mmcif: Callable[[str], str],
    fetch_ccd_smiles: Callable[[str], str | None],
    retrieval_date: str | None = None,
    retrieved_at: str | None = None,
    force: bool = False,
    domain_group: str | None = None,
) -> CandidateBatch:
    """Mine/resume exactly one entry in private staging; never compile or write evidence."""
    pdb_id = pdb_id.upper()
    staging = Path(staging_dir)
    shard = staging / "shards" / f"{pdb_id}.jsonl"
    records: list[dict] | None = None
    resumed = False
    if shard.is_file() and not force:
        try:
            with shard.open(encoding="utf-8") as handle:
                cached = [json.loads(line) for line in handle if line.strip()]
            if not cached or all(
                STRUCTURE_RULE_FINGERPRINT in str(record.get("miner") or "")
                for record in cached
            ):
                records = cached
                resumed = True
        except (OSError, json.JSONDecodeError):
            records = None
    try:
        if records is None:
            records = mine_entry(
                pdb_id,
                seed=seed,
                fetch_mmcif=fetch_mmcif,
                fetch_ccd_smiles=fetch_ccd_smiles,
                retrieval_date=retrieval_date,
                retrieved_at=retrieved_at,
            )
            _atomic_jsonl(shard, records)
    except (RcsbError, StructureMiningError) as exc:
        return _batch(
            f"structure:{pdb_id}", "structure-entry-acquisition", "pdb", target_scope, (),
            retrieval_provenance={"pdb_id": pdb_id, "miner_fingerprint": STRUCTURE_RULE_FINGERPRINT},
            licences={"pdb": "RCSB PDB Core Archive: CC0 1.0; CCD descriptors: source terms"},
            status="failed", coverage_status="failed", refusal_reason=str(exc),
        )
    provenance = {
        "pdb_id": pdb_id,
        "miner_fingerprint": STRUCTURE_RULE_FINGERPRINT,
        "resumed": resumed,
        "retrieval_date": retrieval_date or (records[0].get("retrieval_date") if records else None),
        "retrieved_at": retrieved_at or (records[0].get("retrieved_at") if records else None),
    }
    proof = {"pdb_id": pdb_id, "miner_fingerprint": STRUCTURE_RULE_FINGERPRINT, "records": records}
    return _batch(
        f"structure:{pdb_id}", "structure-entry-acquisition", "pdb", target_scope, records,
        retrieval_provenance=provenance,
        licences={"pdb": "RCSB PDB Core Archive: CC0 1.0; CCD descriptors: source terms"},
        coverage_status="completed_empty" if not records and domain_group else ("no_matching_rows" if not records else "completed"),
        domain_group=domain_group, coverage_proof=proof if not records and domain_group else None,
    )


def bioactivity_target_candidates(
    source: str,
    accession: str,
    *,
    seed: TargetSeed,
    target_scope: TargetScope,
    staging_dir: str | Path,
    sleep: Callable[[], None],
    request: Callable[[str], bytes] | None = None,
    retrieval_date: str | None = None,
    retrieved_at: str | None = None,
    domain_group: str | None = None,
) -> CandidateBatch:
    """Retrieve/build one source/target shard without any ledger session."""
    domains = [record for record in seed.records if record.accession == accession]
    if not domains:
        raise ValueError(f"accession {accession!r} is outside the curated seed")
    mined = retrieve_bioactivity_candidates(
        source, accession, domains, seed, staging_dir,
        retrieval_date=retrieval_date, retrieved_at=retrieved_at,
        sleep=sleep, request=request,
    )
    empty_status = mined.metadata.get("mapped")
    if mined.records:
        coverage_status = "completed"
    elif str(empty_status).startswith("unmapped:"):
        coverage_status = "unmapped"
    elif domain_group:
        coverage_status = "completed_empty"
    else:
        coverage_status = "no_matching_rows"
    return _batch(
        f"bioactivity:{source}:{accession}", "bioactivity-target-acquisition", source,
        target_scope, mined.records, retrieval_provenance=mined.metadata,
        licences={source: BIOACTIVITY_LICENCES[source]}, coverage_status=coverage_status,
        domain_group=domain_group,
        coverage_proof={"metadata": mined.metadata, "records": mined.records}
        if coverage_status == "completed_empty" else None,
    )


def cached_structure_candidates(
    path: str | Path,
    *,
    target_scope: TargetScope,
    coverage_proof: bool = False,
    ledgered_only: bool = False,
    domain_group: str | None = None,
) -> CandidateBatch:
    """Read the validated committed structure cache; absence never proves an empty query.

    A completed-empty proof is possible only for an explicitly curated group
    whose exact target rows are present in the validated store but survive no
    ledger-eligibility filtering.  A store with no rows for that scope is an
    unknown cache gap, not evidence that acquisition completed empty.
    """
    path = Path(path)
    if not path.is_file():
        return _batch(
            "cached-structure", "cached-structure-acquisition", "pdb", target_scope, (),
            retrieval_provenance={"cache_path": str(path), "cache_present": False},
            licences={"pdb": "RCSB PDB Core Archive: CC0 1.0"}, status="unavailable",
            coverage_status="cached_without_coverage_proof", refusal_reason="committed structure cache is absent",
        )
    records = read_structure_records(path)
    source_records = list(records)
    source_count = len(records)
    skipped_uncuratable = 0
    skipped_duplicate_citations = 0
    if ledgered_only:
        from bromodomain_triage.chemistry import ChemistryError
        from bromodomain_triage.chemistry.standardise import standardise_structure, stereo_counts
        selected = []
        seen_ledgered_provenance: set[str] = set()
        for record in records:
            if not (
                record.get("retained") and record.get("smiles")
                and record.get("contact_count")
                and record.get("target_domain_id") in {
                    target.target_domain_id for target in target_scope.targets
                }
            ):
                continue
            try:
                standardised = standardise_structure(str(record["smiles"]))
                before = stereo_counts(standardised.pre_tautomer_mol)
                after = stereo_counts(standardised.parent_mol)
                if after.assigned < before.assigned:
                    # Mirror CompoundRegistry.curate's fail-closed guard as a
                    # per-record cached-replay filter so one uncuratable CCD
                    # cannot reject every otherwise valid cached structure.
                    skipped_uncuratable += 1
                    continue
            except ChemistryError:
                skipped_uncuratable += 1
                continue
            provenance = f"{record['pdb_id']}/{record['ccd']}/{record['domain_chain']}"
            if provenance in seen_ledgered_provenance:
                # Canonical legacy replay offers records one at a time. Multiple
                # deposited instances can share this stable citation key; after
                # the first curatable row the writer records already_ledgered.
                skipped_duplicate_citations += 1
                continue
            seen_ledgered_provenance.add(provenance)
            selected.append(record)
        records = selected
    target_ids = {target.target_domain_id for target in target_scope.targets}
    scoped_source_records = [
        record for record in source_records
        if record.get("target_domain_id") in target_ids
    ]
    curated_scope = bool(
        coverage_proof and domain_group
        and target_scope.scope_id.startswith("curated-group:")
    )
    proof_document = None
    if curated_scope and scoped_source_records:
        proof_document = {
            "proof": "validated-cached-scope-v1",
            "target_scope": target_scope.to_dict(),
            "domain_group": domain_group,
            "source_records": scoped_source_records,
            "eligible_records": records,
            "ledgered_only": ledgered_only,
        }
    # A nonempty result needs no empty-scope proof.  For an empty result the
    # presence of scoped source rows is what distinguishes a covered query
    # from an unavailable/incomplete cache whose coverage is unknown.
    proof = proof_document if not records else None
    return _batch(
        "cached-structure", "cached-structure-acquisition", "pdb", target_scope, records,
        retrieval_provenance={
            "cache_path": str(path), "cache_present": True,
            "content_sha256": fingerprint(records), "source_record_count": source_count,
            "skipped_uncuratable": skipped_uncuratable,
            "skipped_duplicate_citations": skipped_duplicate_citations,
            "ledgered_only": ledgered_only,
            "scoped_source_record_count": len(scoped_source_records),
        },
        licences={"pdb": "RCSB PDB Core Archive: CC0 1.0"},
        coverage_status=(
            "completed_empty" if proof is not None
            else "completed" if records and curated_scope
            else "cached_without_coverage_proof"
        ),
        domain_group=domain_group,
        coverage_proof=proof,
    )


def cached_bioactivity_candidates(
    source: str,
    path: str | Path,
    *,
    target_scope: TargetScope,
    coverage_proof: bool = False,
    ledgered_active_only: bool = False,
    domain_group: str | None = None,
) -> CandidateBatch:
    """Read one validated committed source store without transport.

    Covered-scope empty proofs require the committed manifest to account for
    every requested accession.  Single files, manifest omissions, truncated
    assays and failed assays leave coverage unproven rather than becoming a
    false ``completed_empty`` acquisition result.
    """
    if source not in BIOACTIVITY_LICENCES:
        raise ValueError(f"unknown bioactivity source {source!r}")
    path = Path(path)
    if not path.exists():
        return _batch(
            f"cached-bioactivity:{source}", "cached-bioactivity-acquisition", source, target_scope, (),
            retrieval_provenance={"cache_path": str(path), "cache_present": False},
            licences={source: BIOACTIVITY_LICENCES[source]},
            status="unavailable", coverage_status="cached_without_coverage_proof",
            refusal_reason="committed bioactivity cache is absent",
        )
    records = read_bioactivity_records(path)
    source_records = list(records)
    source_count = len(records)
    seeded = {target.uniprot_accession for target in target_scope.targets}
    scoped_source_records = [
        record for record in source_records
        if record.get("target_accession") in seeded
    ]
    if ledgered_active_only:
        records = [
            record for record in scoped_source_records
            if record.get("classification") == "active"
            and record.get("ledger_status") in {"written", "skipped:already_ledgered"}
            and record.get("smiles")
        ]
    else:
        records = scoped_source_records
    curated_scope = bool(
        coverage_proof and domain_group
        and target_scope.scope_id.startswith("curated-group:")
    )
    manifest: Mapping[str, object] = {}
    manifest_complete = False
    if curated_scope and path.is_dir():
        try:
            loaded = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
            if isinstance(loaded, Mapping):
                manifest = loaded
        except (OSError, json.JSONDecodeError):
            manifest = {}
        targets = manifest.get("targets", {})
        target_entries = targets if isinstance(targets, Mapping) else {}
        incomplete_accessions = {
            str(item.get("accession"))
            for key in ("truncated_aids", "failed_aids")
            for item in manifest.get(key, [])
            if isinstance(item, Mapping)
        }
        manifest_complete = (
            manifest.get("schema_version") == 1
            and manifest.get("layout") == "per-target-jsonl-v1"
            and manifest.get("sources") == [source]
            and seeded.isdisjoint(incomplete_accessions)
            and all(
                isinstance(target_entries.get(accession), Mapping)
                for accession in seeded
            )
        )
    proof_document = None
    if manifest_complete:
        proof_document = {
            "proof": "validated-cached-scope-v1",
            "source": source,
            "target_scope": target_scope.to_dict(),
            "domain_group": domain_group,
            "manifest_targets": {
                accession: target_entries[accession] for accession in sorted(seeded)
            },
            "source_records": scoped_source_records,
            "eligible_records": records,
            "ledgered_active_only": ledgered_active_only,
        }
    proof = proof_document if not records else None
    return _batch(
        f"cached-bioactivity:{source}", "cached-bioactivity-acquisition", source, target_scope, records,
        retrieval_provenance={
            "cache_path": str(path), "cache_present": True,
            "content_sha256": fingerprint(records), "source_record_count": source_count,
            "ledgered_active_only": ledgered_active_only,
            "scoped_source_record_count": len(scoped_source_records),
        },
        licences={source: BIOACTIVITY_LICENCES[source]},
        coverage_status=(
            "completed_empty" if proof is not None
            else "completed" if records and curated_scope and manifest_complete
            else "cached_without_coverage_proof"
        ),
        domain_group=domain_group,
        coverage_proof=proof,
    )


def cached_observation_candidates(
    observation_path: str | Path,
    *,
    exact_lookup_path: str | Path,
    target_scope: TargetScope,
) -> CandidateBatch:
    """Load validated observed-binding records and their exact-lookup input."""
    observations = read_observations(observation_path, exact_lookup_path=exact_lookup_path)
    lookup = load_cache(exact_lookup_path)
    return _batch(
        "cached-observations", "cached-observation-acquisition", "pdb-exact-lookup",
        target_scope, observations,
        retrieval_provenance={
            "observation_cache": str(observation_path),
            "exact_lookup_cache": str(exact_lookup_path),
            "exact_lookup_fingerprint": fingerprint(lookup),
        },
        licences={"pdb": "RCSB PDB Core Archive: CC0 1.0"},
        coverage_status="cached_without_coverage_proof",
    )


def cached_auxiliary_candidates(
    availability_path: str | Path,
    *,
    target_scope: TargetScope,
) -> CandidateBatch:
    """Load availability records verbatim, including unavailable/null-count ZINC vectors."""
    records = read_availability_store(availability_path)
    candidates = [records[key] for key in sorted(records)]
    unavailable = sum(record.get("state") == "unavailable" for record in candidates)
    null_counts = sum(record.get("counts") is None for record in candidates)
    return _batch(
        "cached-auxiliary", "cached-auxiliary-acquisition", "zinc-availability",
        target_scope, candidates,
        retrieval_provenance={
            "availability_cache": str(availability_path),
            "transport": "none",
            "unavailable_records": unavailable,
            "null_count_records": null_counts,
        },
        licences={"zinc": "ZINC source/provider licence terms retained by source records"},
        coverage_status="unavailable" if unavailable == len(candidates) and candidates else "cached_without_coverage_proof",
    )


def publish_structure_candidates(
    batch: CandidateBatch,
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    seed: TargetSeed,
    run_id: str,
):
    """Coordinator-only structural curation and canonical ledger write."""
    if batch.source != "pdb" or batch.status not in {"completed", "completed_empty"}:
        raise ValueError("only a successfully acquired PDB batch can be published")
    return write_structural_pose_rows(
        batch.candidates, ledger, registry, seed=seed, run_id=run_id
    )


def publish_bioactivity_candidates(
    batch: CandidateBatch,
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    seed: TargetSeed,
    run_id: str,
):
    """Coordinator-only bioactivity curation and canonical ledger write."""
    if batch.source not in BIOACTIVITY_LICENCES or batch.status not in {"completed", "completed_empty"}:
        raise ValueError("only a successfully acquired bioactivity batch can be published")
    return write_bioactivity_rows(
        batch.candidates, ledger, registry, seed=seed, run_id=run_id
    )


__all__ = [
    "bioactivity_target_candidates", "cached_auxiliary_candidates",
    "cached_bioactivity_candidates", "cached_observation_candidates",
    "cached_structure_candidates", "publish_bioactivity_candidates",
    "publish_structure_candidates", "structure_entry_candidates", "target_scope_from_seed",
]
