"""Explicit literature workflow CLI with safe, typed JSON status output."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Sequence

from bromodomain_triage.chemistry.errors import ChemistryError
from bromodomain_triage.ledger.errors import LedgerError
from bromodomain_triage.orchestration.errors import ContractError, PublicationError, RegistryError, ResumeError
from bromodomain_triage.orchestration.persistence import atomic_write_json
from bromodomain_triage.orchestration.registry import ToolRegistry
from bromodomain_triage.targets.seed import TargetSeed, load_seed

from .acquisition import LiteratureAcquisitionAdapter, OCSRReading
from .admission import PaperAdmissionBudget
from .citations import EuropePMCRetractionAdapter
from .engines import BioMinerEngine, EngineManifest
from .evidence import RetrievedEvidenceStore
from .models import (
    AcquisitionBatch,
    CitationRecord,
    ExtractionCandidate,
    RetractionCheck,
    ReviewBudget,
    SourceDocument,
    normalize_doi,
)
from .network import EUROPE_PMC_HOST, EgressPolicy, EgressRefused, ServiceUnavailable
from .publication import DirectPublicationItem, LiteratureWriteCoordinator
from .queue import QueueEvent, ReviewQueue
from .review import CuratorChecklist, ReviewDecision, ReviewEvidence
from .sources import SourceSnapshotStore, EuropePMCSourceAdapter
from .structures import (
    ChemicalDatabaseVerifier,
    StandardizedStructure,
    StructureVerification,
    standardize_candidate,
    verify_independent_ocsr,
)
from .targets import TargetAssayBinding, TargetResolutionContext, validate_target_bindings


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="bromodomain-triage-literature")
    subparsers = parser.add_subparsers(dest="operation", required=True)

    def common(subparser: argparse.ArgumentParser) -> None:
        subparser.add_argument("--run-id", required=True)
        subparser.add_argument("--root", type=Path, default=Path(".work/literature"))

    fetch = subparsers.add_parser("fetch")
    common(fetch)
    fetch.add_argument("--doi", required=True)
    fetch.add_argument("--source-kind", choices=("publication", "patent", "arxiv", "biorxiv"), default="publication")
    fetch.add_argument("--content-sha256")
    fetch.add_argument("--live", action="store_true")
    fetch.add_argument("--retrieved-at")
    fetch.add_argument("--licence")
    fetch.add_argument("--terms")
    fetch.add_argument("--media-type", default="application/xml")
    fetch.add_argument("--content-form", choices=("full_text_xml", "pdf"), default="full_text_xml")

    extract = subparsers.add_parser("extract")
    common(extract)
    extract.add_argument("--doi", required=True)
    extract.add_argument("--content-sha256", required=True)
    extract.add_argument("--engine-manifest", type=Path, required=True)
    extract.add_argument("--at", required=True)
    extract.add_argument("--budget", type=Path)

    queue = subparsers.add_parser("queue")
    common(queue)
    queue.add_argument("--doi", action="append", default=[])
    queue.add_argument("--present-batch", type=Path)
    queue.add_argument("--at", required=True)
    queue.add_argument("--budget", type=Path)

    review = subparsers.add_parser("review")
    common(review)
    review.add_argument("--item", type=Path, required=True)
    review.add_argument("--output", type=Path, required=True)
    review.add_argument("--decision", choices=("approved", "rejected", "needs_correction"), required=True)
    review.add_argument("--curator", required=True)
    review.add_argument("--rationale", required=True)
    review.add_argument("--at", required=True)
    review.add_argument("--confirm-all", action="store_true")
    review.add_argument("--target-seed", type=Path)

    publish = subparsers.add_parser("publish")
    common(publish)
    publish.add_argument("--item", type=Path, required=True)
    publish.add_argument("--ledger", type=Path)
    publish.add_argument("--registry", type=Path)
    publish.add_argument("--journal", type=Path)
    publish.add_argument("--started-at")
    publish.add_argument("--target-seed", type=Path)

    status = subparsers.add_parser("status")
    common(status)
    status.add_argument("--journal", type=Path)
    return parser


def _run_root(args: argparse.Namespace) -> Path:
    if not args.run_id or args.run_id in {".", ".."} or Path(args.run_id).name != args.run_id:
        raise ContractError("run_id must be one safe path component")
    return args.root / args.run_id


def _read(path: Path) -> dict[str, object]:
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ContractError(f"JSON input {path.name} must be an object")
    return document


def _budget(path: Path | None) -> ReviewBudget:
    return ReviewBudget() if path is None else ReviewBudget.from_dict(_read(path))


def _print(document: dict[str, object]) -> None:
    print(json.dumps(document, sort_keys=True, separators=(",", ":"), ensure_ascii=False))


def _unsupported(doi: str, kind: str) -> bool:
    lowered = doi.casefold()
    return (
        kind != "publication"
        or lowered.startswith("10.48550/arxiv")
        or lowered.startswith("10.1101/")
        or "patent" in lowered
    )


def _fetch(args: argparse.Namespace) -> int:
    if _unsupported(args.doi, args.source_kind):
        _print({"operation": "fetch", "status": "unsupported", "reason": "patent_arxiv_biorxiv_or_preprint_scope_unsupported"})
        return 2
    doi = normalize_doi(args.doi)
    store = SourceSnapshotStore(_run_root(args) / "sources")
    if not args.live:
        if not args.content_sha256:
            _print({"operation": "fetch", "status": "unavailable", "reason": "offline_cache_digest_required"})
            return 2
        source = store.load(doi, args.content_sha256)
        _print({"operation": "fetch", "status": "cached", "doi": source.doi, "source_snapshot_fingerprint": source.snapshot_fingerprint, "content_sha256": source.content_sha256})
        return 0
    if not all((args.retrieved_at, args.licence, args.terms)):
        _print({"operation": "fetch", "status": "refused", "reason": "live_retrieval_time_licence_and_terms_required"})
        return 2
    adapter = EuropePMCSourceAdapter(EgressPolicy(
        allow_external_egress=True,
        allowed_public_hosts=(EUROPE_PMC_HOST,),
    ))
    source, content = adapter.fetch_with_content(
        doi, retrieved_at=str(args.retrieved_at), licence=str(args.licence), terms=str(args.terms),
        media_type=args.media_type, content_form=args.content_form,
    )
    store.save(source, content)
    _print({"operation": "fetch", "status": "admitted", "doi": source.doi, "source_snapshot_fingerprint": source.snapshot_fingerprint, "content_sha256": source.content_sha256})
    return 0


def _present_batch(
    queue: ReviewQueue,
    batch: AcquisitionBatch,
    *,
    at: str,
    run_id: str,
    admitted_publications: set[str] | None = None,
) -> int:
    if batch.status not in {"completed", "completed_empty"}:
        return 0
    count = 0
    for candidate in sorted(batch.candidates, key=lambda item: item.content_key):
        if admitted_publications is not None and candidate.doi not in admitted_publications:
            continue
        event = QueueEvent.create(
            "CandidatePresented", run_id=run_id, recorded_at=at,
            publication_id=candidate.doi, candidate_key=candidate.content_key,
            logical_payload={
                "candidate_fingerprint": candidate.fingerprint,
                "acquisition_batch_fingerprint": batch.content_fingerprint,
            },
        )
        count += int(queue.append(event))
    return count


def _extract(args: argparse.Namespace) -> int:
    root = _run_root(args)
    queue = ReviewQueue(root / "queue.jsonl")
    admission = PaperAdmissionBudget(queue, _budget(args.budget)).admit(
        [args.doi], at=args.at, run_id=args.run_id,
    )[0]
    if admission.status != "admitted":
        _print({"operation": "extract", "status": "deferred", "reason": admission.status, "doi": admission.publication_id, "engine_invoked": False})
        return 2
    store = SourceSnapshotStore(root / "sources")
    source = store.load(args.doi, args.content_sha256)
    content = store.content(source)
    manifest = EngineManifest.from_dict(_read(args.engine_manifest))
    engine = BioMinerEngine(manifest, root / "engine-runs")
    batch, trace, record = LiteratureAcquisitionAdapter(engine).acquire_registered(
        ToolRegistry.load(), source, content, parent_run_id=args.run_id,
    )
    output = root / "acquisitions" / batch.batch_id
    atomic_write_json(output / "batch.json", batch.to_dict())
    atomic_write_json(output / "trace.json", trace.to_dict(), safe=True)
    atomic_write_json(output / "manifest.json", record, safe=True)
    _present_batch(queue, batch, at=args.at, run_id=args.run_id)
    _print({
        "operation": "extract", "status": batch.status, "batch_id": batch.batch_id,
        "candidate_count": len(batch.candidates), "reason": batch.reason,
        "acquisition_fingerprint": batch.content_fingerprint,
    })
    return 0 if batch.status in {"completed", "completed_empty"} else 2


def _queue(args: argparse.Namespace) -> int:
    queue = ReviewQueue(_run_root(args) / "queue.jsonl")
    batch = AcquisitionBatch.from_dict(_read(args.present_batch)) if args.present_batch else None
    identifiers = list(args.doi) + ([] if batch is None else sorted({candidate.doi for candidate in batch.candidates}))
    if not identifiers:
        raise ContractError("queue needs --doi or --present-batch")
    admissions = PaperAdmissionBudget(queue, _budget(args.budget)).admit(
        identifiers, at=args.at, run_id=args.run_id,
    )
    admitted = {item.publication_id for item in admissions if item.status == "admitted"}
    presented = 0 if batch is None else _present_batch(
        queue, batch, at=args.at, run_id=args.run_id, admitted_publications=admitted,
    )
    _print({
        "operation": "queue", "status": "recorded", "presented": presented,
        "admissions": [{"doi": item.publication_id, "week": item.iso_week, "status": item.status} for item in admissions],
        "queue_events": len(queue.events()),
    })
    return 0 if all(item.status == "admitted" for item in admissions) else 2


def _revalidate_verification(
    candidate: ExtractionCandidate,
    standardized: StandardizedStructure,
    supplied: StructureVerification,
    evidence: RetrievedEvidenceStore,
) -> StructureVerification:
    if not supplied.binds(candidate, standardized):
        raise ContractError("imported structure verification does not bind the reconstructed structure")
    if supplied.method == "independent_ocsr":
        if not isinstance(supplied.primary_reading, dict) or not isinstance(supplied.secondary_reading, dict):
            raise ContractError("OCSR verification lacks its durable typed reading records")
        reconstructed = verify_independent_ocsr(
            candidate, standardized,
            OCSRReading.from_dict(supplied.primary_reading),
            OCSRReading.from_dict(supplied.secondary_reading),
        )
        if reconstructed != supplied:
            raise ContractError("OCSR verification cannot be reconstructed from its independent readings")
        return reconstructed
    # Negative/unavailable states remain reviewable without being promoted to
    # evidence. Only a claimed positive DB match needs a retrieval receipt.
    if not supplied.publication_eligible:
        return supplied
    stored, raw = evidence.load_structure_verification(supplied)
    database = stored.method.removesuffix("_exact_inchikey")
    if database not in {"pubchem", "chembl"}:
        raise ContractError("database verification method is unsupported")
    reconstructed = ChemicalDatabaseVerifier().verify_cached(
        candidate, standardized, raw,
        database=database, match_type="exact_inchikey",
        endpoint=str(stored.endpoint), retrieved_at=str(stored.retrieved_at),
        request_sha256=str(stored.request_sha256), response_sha256=stored.response_sha256,
    )
    if reconstructed != stored:
        raise ContractError("retrieved database response does not reproduce exact structure verification")
    return reconstructed


def _revalidate_retraction(
    source: SourceDocument,
    supplied: RetractionCheck,
    evidence: RetrievedEvidenceStore,
) -> RetractionCheck:
    if not supplied.binds(source):
        raise ContractError("retraction check does not bind the admitted source")
    if not supplied.publication_eligible:
        return supplied
    stored, raw = evidence.load_retraction_check(supplied)
    reconstructed = EuropePMCRetractionAdapter().check_cached(
        source, raw, checked_at=stored.checked_at, endpoint=stored.endpoint,
    )
    if reconstructed != stored:
        raise ContractError("retrieved response does not reproduce the admitted publication's retraction check")
    return reconstructed


def _load_item(
    path: Path,
    *,
    root: Path,
    seed: TargetSeed,
    include_decision: bool,
) -> DirectPublicationItem:
    document = _read(path)
    required = {
        "candidate", "source", "standardized", "target_resolution", "bindings",
        "verification", "citation", "retraction",
    }
    if include_decision:
        required.add("decision")
    if set(document) != required:
        raise ContractError("literature publication item fields are missing or unknown")
    candidate = ExtractionCandidate.from_dict(document["candidate"])
    supplied_source = SourceDocument.from_dict(document["source"])
    source = SourceSnapshotStore(root / "sources").load(
        candidate.doi, candidate.source_content_sha256,
    )
    if supplied_source != source or not candidate.binds_source(source):
        raise ContractError("imported publication item differs from the admitted source snapshot")
    standardized = standardize_candidate(candidate)
    if standardized != StandardizedStructure(**document["standardized"]):
        raise ContractError("imported standardized structure differs from deterministic raw-SMILES curation")
    target_resolution = TargetResolutionContext.from_dict(document["target_resolution"])
    bindings = tuple(TargetAssayBinding.from_dict(value) for value in document["bindings"])
    validate_target_bindings(candidate, bindings, seed, target_resolution)
    evidence_store = RetrievedEvidenceStore(root / "evidence")
    verification = _revalidate_verification(
        candidate, standardized,
        StructureVerification.from_dict(document["verification"]), evidence_store,
    )
    supplied_citation = CitationRecord.from_dict(document["citation"])
    citation = CitationRecord.from_source(source)
    if supplied_citation != citation:
        raise ContractError("imported citation differs from the admitted retrieved publication")
    retraction = _revalidate_retraction(
        source, RetractionCheck.from_dict(document["retraction"]), evidence_store,
    )
    if include_decision:
        decision = ReviewDecision.from_dict(document["decision"])
    else:
        evidence = ReviewEvidence.from_records(
            candidate, source, standardized, target_resolution,
            bindings, verification, citation, retraction,
        )
        decision = ReviewDecision(
            candidate_key=candidate.content_key, status="needs_correction",
            curator_id="pending", decided_at="2000-01-01T00:00:00+00:00",
            rationale="placeholder replaced by the explicit CLI review operation",
            evidence=evidence, checklist=CuratorChecklist(False, False, False, False, False, False),
        )
    return DirectPublicationItem(
        candidate, source, standardized, target_resolution,
        bindings, verification, citation, retraction, decision,
    )


def _review(args: argparse.Namespace) -> int:
    item = _load_item(
        args.item, root=_run_root(args),
        seed=load_seed(args.target_seed) if args.target_seed else load_seed(),
        include_decision=False,
    )
    if args.decision == "approved" and not args.confirm_all:
        _print({"operation": "review", "status": "refused", "reason": "approval_requires_confirm_all_individual_checks"})
        return 2
    evidence = ReviewEvidence.from_records(
        item.candidate, item.source, item.standardized, item.target_resolution,
        item.bindings, item.verification, item.citation, item.retraction,
    )
    checked = args.decision == "approved"
    decision = ReviewDecision(
        candidate_key=item.candidate.content_key, status=args.decision,
        curator_id=args.curator, decided_at=args.at, rationale=args.rationale,
        evidence=evidence, checklist=CuratorChecklist(checked, checked, checked, checked, checked, checked),
    )
    item = DirectPublicationItem(
        item.candidate, item.source, item.standardized, item.target_resolution,
        item.bindings, item.verification, item.citation, item.retraction, decision,
    )
    queue = ReviewQueue(_run_root(args) / "queue.jsonl")
    presented = queue.state().candidates.get(item.candidate.content_key)
    if presented is None:
        queue.append(QueueEvent.create(
            "CandidatePresented", run_id=args.run_id, recorded_at=args.at,
            publication_id=item.source.doi, candidate_key=item.candidate.content_key,
            logical_payload={"candidate_fingerprint": item.candidate.fingerprint},
        ))
    elif presented.logical_payload.get("candidate_fingerprint") != item.candidate.fingerprint:
        raise ContractError("durable candidate presentation differs from the review item")
    added = decision.record(queue, run_id=args.run_id, publication_id=item.source.doi)
    document = {
        "candidate": item.candidate.to_dict(), "source": item.source.to_dict(),
        "standardized": {
            name: getattr(item.standardized, name)
            for name in (
                "candidate_key", "raw_smiles_sha256", "parent_smiles", "inchikey",
                "before_standardization_sha256", "after_standardization_sha256", "status", "reason",
            )
        },
        "target_resolution": item.target_resolution.to_dict(),
        "bindings": [binding.to_dict() for binding in item.bindings],
        "verification": item.verification.to_dict(), "citation": item.citation.to_dict(),
        "retraction": item.retraction.to_dict(), "decision": decision.to_dict(),
    }
    atomic_write_json(args.output, document)
    _print({"operation": "review", "status": decision.status, "decision_id": decision.decision_id, "recorded": added, "candidate_key": decision.candidate_key})
    return 0


def _publish(args: argparse.Namespace) -> int:
    root = _run_root(args)
    seed = load_seed(args.target_seed) if args.target_seed else load_seed()
    item = _load_item(args.item, root=root, seed=seed, include_decision=True)
    coordinator = LiteratureWriteCoordinator(
        args.ledger or root / "ledger.sqlite", args.registry or root / "compounds.sqlite",
        seed=seed,
    )
    result = coordinator.publish(
        (item,), ReviewQueue(root / "queue.jsonl"), run_id=args.run_id,
        started_at=args.started_at or item.decision.decided_at,
        journal_path=args.journal or root / "publication-journal.json",
    )
    _print({
        "operation": "publish", "status": result.journal_state,
        "batch_key": result.batch_key, "row_count": len(result.row_ids),
        "row_ids": list(result.row_ids), "replayed": result.replayed,
    })
    return 0


def _status(args: argparse.Namespace) -> int:
    root = _run_root(args)
    if not root.is_dir():
        raise ServiceUnavailable("literature run is unavailable")
    source_records = []
    for path in sorted((root / "sources").glob("*/source.json")):
        source = SourceDocument.from_dict(_read(path))
        source_records.append({"doi": source.doi, "content_sha256": source.content_sha256, "snapshot": source.snapshot_fingerprint})
    acquisitions = []
    for path in sorted((root / "acquisitions").glob("*/batch.json")):
        batch = AcquisitionBatch.from_dict(_read(path))
        acquisitions.append({"batch_id": batch.batch_id, "status": batch.status, "candidate_count": len(batch.candidates), "reason": batch.reason})
    queue_path = root / "queue.jsonl"
    state = ReviewQueue(queue_path).state()
    summary: dict[str, object] = {
        "operation": "status", "status": "initialized", "run_id": args.run_id,
        "sources": source_records, "acquisitions": acquisitions,
        "queue": {
            "events": len(ReviewQueue(queue_path).events()),
            "admissions": len(state.admissions), "candidates": len(state.candidates),
            "decisions": len(state.decisions), "publications": len(state.publications),
        },
    }
    if args.journal:
        document = _read(args.journal)
        summary["publication_journal"] = {"state": document.get("state"), "writer_completed": document.get("writer_completed"), "journal_fingerprint": document.get("journal_fingerprint")}
        if document.get("state") != "phase_committed":
            summary["status"] = "incomplete"
            _print(summary)
            return 2
    _print(summary)
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return {
            "fetch": _fetch, "extract": _extract, "queue": _queue,
            "review": _review, "publish": _publish, "status": _status,
        }[args.operation](args)
    except EgressRefused:
        _print({"operation": args.operation, "status": "refused", "reason": "egress_refused"})
    except ServiceUnavailable:
        _print({"operation": args.operation, "status": "unavailable", "reason": "service_or_offline_cache_unavailable"})
    except (ContractError, RegistryError, PublicationError, ResumeError, LedgerError, ChemistryError, ValueError, TypeError, KeyError, OSError, json.JSONDecodeError):
        # Do not echo exception text: adaptation/parsing errors can contain raw
        # source fragments, structures or request fields.
        _print({"operation": args.operation, "status": "failed", "reason": "input_contract_or_publication_operation_failed"})
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
