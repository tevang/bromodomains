"""Coordinator-only gated, atomic and journaled literature publication."""
from __future__ import annotations

import json
import threading
from dataclasses import dataclass
from pathlib import Path

from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.ledger import init_db as init_ledger
from bromodomain_triage.ledger.errors import LedgerError
from bromodomain_triage.ledger.store import Ledger
from bromodomain_triage.ledger.validation import validate_row
from bromodomain_triage.orchestration.errors import ContractError, PublicationError, ResumeError
from bromodomain_triage.targets.seed import TargetResolutionError, TargetSeed, load_seed

from .journal import LiteraturePublicationJournal
from .library import (
    ImpliedInactiveCandidate,
    ImpliedInactiveReview,
    implied_inactive_row,
)
from .models import (
    CitationRecord,
    ExtractionCandidate,
    RetractionCheck,
    SourceDocument,
    canonical_json,
    fingerprint,
)
from .queue import QueueEvent, QueueState, ReviewQueue
from .review import ReviewDecision, ReviewEvidence
from .structures import StandardizedStructure, StructureVerification
from .targets import (
    TargetAssayBinding,
    TargetResolutionContext,
    resolve_domain_identity,
    validate_target_bindings,
)

ROW_CONTENT_FIELDS = (
    "compound_id", "target_domain_id", "target_sequence", "assay_method", "assay_observable",
    "outcome", "value", "units", "threshold_value", "threshold_comparator", "measured_on",
    "transfer_distance", "evidence_type", "confidence_reason", "confidence_value",
    "provenance_kind", "provenance_ref", "infra_note",
)


def scientific_row_content(row: dict[str, object]) -> dict[str, object]:
    return {name: row.get(name) for name in ROW_CONTENT_FIELDS}


def scientific_row_digest(row: dict[str, object]) -> str:
    return fingerprint(scientific_row_content(row))


@dataclass(frozen=True)
class DirectPublicationItem:
    candidate: ExtractionCandidate
    source: SourceDocument
    standardized: StandardizedStructure
    target_resolution: TargetResolutionContext
    bindings: tuple[TargetAssayBinding, ...]
    verification: StructureVerification
    citation: CitationRecord
    retraction: RetractionCheck
    decision: ReviewDecision


@dataclass(frozen=True)
class LibraryPublicationItem:
    candidate: ImpliedInactiveCandidate
    source: SourceDocument
    citation: CitationRecord
    retraction: RetractionCheck
    decision: ImpliedInactiveReview


PublicationItem = DirectPublicationItem | LibraryPublicationItem


@dataclass(frozen=True)
class PreparedRow:
    item: PublicationItem
    binding: TargetAssayBinding | None
    stable_row_key: str
    row: dict[str, object]
    row_digest: str


@dataclass(frozen=True)
class LiteraturePublicationResult:
    batch_key: str
    row_ids: tuple[str, ...]
    writes: tuple[dict[str, object], ...]
    journal_state: str
    replayed: bool

    def logical_manifest(self) -> dict[str, object]:
        """Stable lineage without environment-local journal/ledger timestamps."""
        return {
            "batch_key": self.batch_key,
            "journal_state": self.journal_state,
            "writes": sorted(self.writes, key=canonical_json),
        }


class LiteratureWriteCoordinator:
    """The only literature interface receiving write-capable stores."""

    def __init__(
        self,
        ledger_path: str | Path,
        registry_path: str | Path,
        *,
        seed: TargetSeed | None = None,
    ) -> None:
        self.ledger_path = Path(ledger_path)
        self.registry_path = Path(registry_path)
        self.seed = load_seed() if seed is None else seed
        init_ledger(self.ledger_path)
        init_registry(self.registry_path)
        self._lock = threading.Lock()

    @staticmethod
    def _validate_admission(state: QueueState, presented: QueueEvent) -> None:
        try:
            state.admitted_paper(presented)
        except ContractError as exc:
            raise PublicationError("literature publication lacks valid pre-extraction paper admission") from exc

    @staticmethod
    def _validate_queue(queue: ReviewQueue, item: DirectPublicationItem) -> None:
        state = queue.state()
        candidate = item.candidate
        if candidate.content_key in state.corrected_candidates:
            raise PublicationError("a superseded literature candidate cannot be published")
        presented = state.candidates.get(candidate.content_key)
        if presented is None or presented.logical_payload.get("candidate_fingerprint") != candidate.fingerprint:
            raise PublicationError("candidate is absent from the durable queue or its content changed")
        LiteratureWriteCoordinator._validate_admission(state, presented)
        decision_event = state.decisions.get(candidate.content_key)
        if decision_event is None or decision_event.decision_id != item.decision.decision_id:
            raise PublicationError("publication requires the exact current durable human decision")
        durable = ReviewDecision.from_logical_payload(
            decision_event.logical_payload, decided_at=decision_event.recorded_at,
        )
        if durable.logical_record() != item.decision.logical_record():
            raise PublicationError("durable decision content differs from the publication request")

    @staticmethod
    def _validate_library_queue(queue: ReviewQueue, item: LibraryPublicationItem) -> None:
        state = queue.state()
        candidate = item.candidate
        if candidate.content_key in state.corrected_candidates:
            raise PublicationError("a superseded implied-inactive candidate cannot be published")
        presented = state.candidates.get(candidate.content_key)
        if presented is None or presented.logical_payload.get("candidate_fingerprint") != candidate.fingerprint:
            raise PublicationError("implied-inactive candidate is absent from the durable queue or changed")
        LiteratureWriteCoordinator._validate_admission(state, presented)
        decision_event = state.decisions.get(candidate.content_key)
        if decision_event is None or decision_event.decision_id != item.decision.decision_id:
            raise PublicationError("implied-inactive publication requires its current durable human decision")
        durable = ImpliedInactiveReview.from_logical_payload(
            decision_event.logical_payload, decided_at=decision_event.recorded_at,
        )
        if durable.logical_record() != item.decision.logical_record():
            raise PublicationError("durable implied-inactive decision differs from the publication request")

    def _prepare_rows(
        self,
        items: tuple[PublicationItem, ...],
        queue: ReviewQueue,
        *,
        run_id: str,
        started_at: str,
    ) -> tuple[PreparedRow, ...]:
        if not items:
            raise PublicationError("an empty literature batch is not successful publication")
        candidate_keys = [item.candidate.content_key for item in items]
        if len(set(candidate_keys)) != len(candidate_keys):
            raise PublicationError("one candidate may occur only once in a publication batch")
        prepared: list[PreparedRow] = []
        for item in sorted(items, key=lambda value: value.candidate.content_key):
            if isinstance(item, LibraryPublicationItem):
                LiteratureWriteCoordinator._validate_library_queue(queue, item)
                try:
                    resolve_domain_identity(
                        item.candidate.target_domain_id,
                        item.candidate.target_sequence,
                        self.seed,
                    )
                    row = implied_inactive_row(
                        item.candidate, item.decision, item.source,
                        item.citation, item.retraction, run_id=run_id,
                    )
                except ContractError as exc:
                    raise PublicationError("implied-inactive publication gate failed") from exc
                row["started_at"] = started_at
                note = json.loads(str(row["infra_note"]))
                stable_row_key = str(note["literature_row_key"])
                violations = validate_row(row)
                if violations:
                    raise PublicationError("canonical implied-inactive row validation failed: " + "; ".join(violations))
                prepared.append(PreparedRow(
                    item, None, stable_row_key, row, scientific_row_digest(row),
                ))
                continue
            LiteratureWriteCoordinator._validate_queue(queue, item)
            candidate = item.candidate
            if not candidate.binds_source(item.source):
                raise PublicationError("source/content fingerprint revalidation failed")
            if not item.bindings or any(not binding.binds(candidate) for binding in item.bindings):
                raise PublicationError("target/assay fingerprint revalidation failed")
            try:
                validate_target_bindings(
                    candidate, item.bindings, self.seed, item.target_resolution,
                )
            except (ContractError, TargetResolutionError) as exc:
                raise PublicationError("curated literature target revalidation failed") from exc
            target_ids = [binding.target_domain_id for binding in item.bindings]
            if len(set(target_ids)) != len(target_ids):
                raise PublicationError("duplicate target bindings for one candidate")
            if (
                item.standardized.candidate_key != candidate.content_key
                or not item.verification.publication_eligible
                or not item.verification.binds(candidate, item.standardized)
            ):
                raise PublicationError("structure verification is missing, stale or negative")
            item.citation.render(item.source)
            if not item.retraction.binds(item.source) or not item.retraction.publication_eligible:
                raise PublicationError("citation/retraction gate is not publication-eligible")
            evidence = ReviewEvidence.from_records(
                candidate, item.source, item.standardized, item.target_resolution,
                item.bindings, item.verification, item.citation, item.retraction,
            )
            if not item.decision.authorizes(evidence):
                raise PublicationError("human approval is stale, negative or incomplete")
            parent_smiles, inchikey = item.standardized.verified_identity
            if item.verification.standardized_parent_inchikey != inchikey:
                raise PublicationError("chemistry identity and verification disagree")
            for binding in sorted(item.bindings, key=lambda value: value.target_domain_id):
                stable_row_key = fingerprint({
                    "kind": "literature-row-key.v1",
                    "candidate_key": candidate.content_key,
                    "target_domain_id": binding.target_domain_id,
                })
                note = canonical_json({
                    "kind": "literature_direct_measurement",
                    "literature_row_key": stable_row_key,
                    "candidate_key": candidate.content_key,
                    "decision_id": item.decision.decision_id,
                    "curator_confirmation": "literature_human_confirmed",
                    "source_snapshot_fingerprint": item.source.snapshot_fingerprint,
                    "source_content_sha256": item.source.content_sha256,
                    "source_version": item.source.version,
                    "source_location_fingerprint": candidate.location.fingerprint,
                    "citation_fingerprint": item.citation.fingerprint,
                    "retraction_check_fingerprint": item.retraction.check_fingerprint,
                    "retraction_checked_at": item.retraction.checked_at,
                    "retraction_status": item.retraction.status,
                    "engine_name": candidate.engine_name,
                    "engine_version": candidate.engine_version,
                    "engine_revision": candidate.engine_revision,
                    "engine_run_id": candidate.engine_run_id,
                    "engine_manifest_sha256": candidate.engine_manifest_sha256,
                    "raw_output_sha256": candidate.raw_output_sha256,
                    "structure_verification_fingerprint": item.verification.verification_fingerprint,
                    "target_resolution_fingerprint": item.target_resolution.fingerprint,
                    "target_assay_binding_fingerprint": binding.binding_fingerprint,
                    "domain_attribution_flag": binding.attribution_flag,
                    "construct_flag": binding.construct_flag,
                    "confidence_cap": binding.confidence_cap,
                    "source_relation": candidate.relation,
                    "source_outcome": candidate.source_outcome,
                })
                row: dict[str, object] = {
                    "run_id": run_id,
                    "agent": "literature-publication-coordinator",
                    "started_at": started_at,
                    "compound_id": inchikey,
                    "target_domain_id": binding.target_domain_id,
                    "target_sequence": binding.target_sequence,
                    "assay_method": binding.assay_method,
                    "assay_observable": binding.assay_observable,
                    "outcome": binding.outcome,
                    "value": binding.value,
                    "units": binding.units,
                    "threshold_value": binding.threshold_value,
                    "threshold_comparator": binding.threshold_comparator,
                    "measured_on": binding.target_domain_id,
                    "transfer_distance": None,
                    "evidence_type": "direct_measurement",
                    # This is an attribution cap only, never a calibrated extraction score.
                    "confidence_value": binding.confidence_cap,
                    "confidence_reason": "Literature extraction and all source/gate records human-confirmed; no calibrated extraction probability",
                    "provenance_kind": "doi",
                    "provenance_ref": candidate.doi,
                    "infra_note": note,
                }
                violations = validate_row(row)
                if violations:
                    raise PublicationError("canonical literature row validation failed: " + "; ".join(violations))
                prepared.append(PreparedRow(item, binding, stable_row_key, row, scientific_row_digest(row)))
        return tuple(prepared)

    @staticmethod
    def _stable_history(
        ledger: Ledger,
        prepared: tuple[PreparedRow, ...],
    ) -> tuple[dict[str, str], dict[str, dict[str, object]], set[str]]:
        by_stable_key: dict[str, list[dict[str, object]]] = {}
        for row in ledger.query(include_superseded=True):
            note = row.get("infra_note")
            if not note:
                continue
            try:
                parsed = json.loads(str(note))
            except json.JSONDecodeError:
                continue
            key = parsed.get("literature_row_key") if isinstance(parsed, dict) else None
            if isinstance(key, str):
                by_stable_key.setdefault(key, []).append(row)
        found: dict[str, str] = {}
        exact_history_ids: set[str] = set()
        current = {str(row["id"]): row for row in ledger.query(include_superseded=True)}
        for expected in prepared:
            matches = by_stable_key.get(expected.stable_row_key, [])
            if not matches:
                continue
            if any(scientific_row_digest(stored) != expected.row_digest for stored in matches):
                raise PublicationError("current or historical literature row conflicts with approved content")
            current_matches = [stored for stored in matches if stored.get("superseded_by") is None]
            if len(current_matches) > 1:
                raise PublicationError("stable literature row identity has duplicate current history")
            # Return the original ID even when an exact assertion was later
            # superseded. No new row is appended and superseded history is not
            # resurrected; any conflicting current/historical content above halts.
            stored = matches[0]
            found[expected.stable_row_key] = str(stored["id"])
            exact_history_ids.update(str(row["id"]) for row in matches)
        return found, current, exact_history_ids

    @staticmethod
    def _lineage(expected: PreparedRow, row_id: str) -> dict[str, object]:
        item = expected.item
        candidate = item.candidate
        lineage = {
            "row_id": row_id,
            "stable_row_key": expected.stable_row_key,
            "row_digest": expected.row_digest,
            "candidate_key": candidate.content_key,
            "decision_id": item.decision.decision_id,
            "source_snapshot_fingerprint": item.source.snapshot_fingerprint,
            "citation_fingerprint": item.citation.fingerprint,
            "retraction_check_fingerprint": item.retraction.check_fingerprint,
        }
        if isinstance(item, LibraryPublicationItem):
            return {
                **lineage,
                "target_domain_id": candidate.target_domain_id,
                "verification_fingerprint": candidate.structure_verification_fingerprint,
                # This is a reviewed set-difference inference, never engine extraction.
                "engine_name": None,
                "engine_version": None,
                "engine_revision": None,
            }
        return {
            **lineage,
            "target_domain_id": expected.binding.target_domain_id,
            "verification_fingerprint": item.verification.verification_fingerprint,
            "engine_name": candidate.engine_name,
            "engine_version": candidate.engine_version,
            "engine_revision": candidate.engine_revision,
        }

    def publish(
        self,
        items: tuple[PublicationItem, ...],
        queue: ReviewQueue,
        *,
        run_id: str,
        started_at: str,
        journal_path: str | Path,
    ) -> LiteraturePublicationResult:
        """Revalidate all gates, then atomically append only genuinely new rows."""
        prepared = self._prepare_rows(items, queue, run_id=run_id, started_at=started_at)
        batch_key = fingerprint({
            "kind": "literature-publication-batch.v1",
            "run_id": run_id,
            "rows": [{
                "stable_row_key": row.stable_row_key,
                "row_digest": row.row_digest,
                "decision_id": row.item.decision.decision_id,
            } for row in prepared],
        })
        identities = {
            row.item.candidate.content_key: (
                row.item.candidate.standardized_parent_inchikey
                if isinstance(row.item, LibraryPublicationItem)
                else str(row.item.standardized.inchikey)
            )
            for row in prepared
        }
        expected_details = {
            "candidate_keys": sorted({row.item.candidate.content_key for row in prepared}),
            "decision_ids": sorted({row.item.decision.decision_id for row in prepared}),
            "expected_row_digests": [row.row_digest for row in prepared],
            "expected_row_count": len(prepared),
            "expected_stable_row_keys": [row.stable_row_key for row in prepared],
            "expected_compound_identities": identities,
        }
        with self._lock, queue.locked():
            journal = LiteraturePublicationJournal(journal_path, batch_key=batch_key)
            try:
                with Ledger(self.ledger_path) as ledger, CompoundRegistry(self.registry_path) as registry:
                    existing, current, exact_history_ids = self._stable_history(ledger, prepared)
                    reused_rows = bool(existing)
                    fresh = "expected_row_digests" not in journal.document
                    if fresh and existing and len(existing) != len(prepared):
                        raise ResumeError("partial stable literature history requires its original prepared journal")
                    previous = journal.document.get("previous_row_digests")
                    recorded_previous_row_digests = previous
                    if previous is None:
                        previous = {row_id: scientific_row_digest(row) for row_id, row in current.items()}
                    journal.prepare(**expected_details, previous_row_digests=previous)
                    if len(existing) not in {0, len(prepared)}:
                        raise ResumeError("partial literature ledger commit cannot be authenticated")
                    # Every pre-existing row must be unchanged. The only permitted
                    # suffix is the complete exact prepared batch being reconciled.
                    for row_id, digest in previous.items():
                        if row_id not in current or scientific_row_digest(current[row_id]) != digest:
                            raise ResumeError("literature ledger history has unexplained drift")
                    unexplained = set(current) - set(previous) - exact_history_ids
                    if unexplained:
                        raise ResumeError("literature ledger has an unexplained partial/concurrent suffix")

                    for item in sorted(items, key=lambda value: value.candidate.content_key):
                        if isinstance(item, LibraryPublicationItem):
                            parent = item.candidate.standardized_parent_smiles
                            expected_compound_id = item.candidate.standardized_parent_inchikey
                        else:
                            parent = item.standardized.parent_smiles
                            expected_compound_id = item.standardized.inchikey
                        compound_id = registry.curate(
                            str(parent), source_kind="literature",
                            library_or_catalogue=f"literature DOI {item.source.doi}",
                            note=f"candidate_key={item.candidate.content_key}",
                        )
                        compound = registry.get_compound(compound_id)
                        if compound_id != expected_compound_id or compound is None or compound["parent_smiles"] != parent:
                            raise PublicationError("curated chemistry identity differs from verified parent")
                    journal.mark_curation_writer_complete(identities)

                    row_by_key = {row.stable_row_key: row for row in prepared}
                    if not existing and not fresh:
                        try:
                            ledger.get_run(run_id)
                        except LedgerError:
                            pass
                        else:
                            raise ResumeError("prepared publication run survives but its exact rows are absent")
                    if not existing and journal.state == "prepared":
                        with ledger.atomic():
                            allocated = ledger.append([row.row for row in prepared])
                        existing = {row.stable_row_key: row_id for row, row_id in zip(prepared, allocated, strict=True)}
                    elif not existing:
                        raise ResumeError("a later journal state lacks its exact committed rows")
                    if set(existing) != set(row_by_key):
                        raise ResumeError("literature commit is partial or has unexpected stable identities")
                    writes = [self._lineage(row_by_key[key], existing[key]) for key in row_by_key]
                    if journal.state == "prepared":
                        journal.advance(
                            "ledger_committed", writes=writes,
                            allocated_row_ids=[existing[row.stable_row_key] for row in prepared],
                        )
                    if journal.state == "ledger_committed":
                        journal.advance("writer_completed")
                    if journal.state == "writer_completed":
                        history = {str(row["id"]): row for row in ledger.query(include_superseded=True)}
                        for expected in prepared:
                            row_id = existing[expected.stable_row_key]
                            stored = history.get(row_id)
                            if stored is None or scientific_row_digest(stored) != expected.row_digest:
                                raise ResumeError("verified literature row is absent, partial or contradictory")
                        for compound_id in set(identities.values()):
                            if registry.get_compound(compound_id) is None:
                                raise ResumeError("verified curated compound is absent")
                        journal.advance("verified")
                    if journal.state == "verified":
                        journal.advance("phase_committed")
                    if journal.document.get("writes") != writes:
                        raise ResumeError("committed journal write lineage differs from current approval")
                    for item in items:
                        rows = [row for row in prepared if row.item is item]
                        event = QueueEvent.create(
                            "PublicationRecorded", run_id=run_id, recorded_at=started_at,
                            publication_id=item.source.doi, candidate_key=item.candidate.content_key,
                            decision_id=item.decision.decision_id,
                            logical_payload={
                                "batch_key": batch_key,
                                "row_digests": sorted(row.row_digest for row in rows),
                                "row_count": len(rows),
                            },
                        )
                        queue._append_locked(event)
                    return LiteraturePublicationResult(
                        batch_key=batch_key,
                        row_ids=tuple(existing[row.stable_row_key] for row in prepared),
                        writes=tuple(writes),
                        journal_state=journal.state,
                        replayed=(
                            reused_rows or not fresh
                            or bool(
                                recorded_previous_row_digests is not None
                                and journal.document.get("previous_row_digests") != recorded_previous_row_digests
                            )
                        ),
                    )
            except BaseException as exc:
                journal.fail(exc)
                raise

    def resume(self, items: tuple[PublicationItem, ...], queue: ReviewQueue, **kwargs: object) -> LiteraturePublicationResult:
        """Resume through the same revalidation path; exact committed rows are reused."""
        return self.publish(items, queue, **kwargs)  # type: ignore[arg-type]


__all__ = [
    "DirectPublicationItem", "LibraryPublicationItem", "LiteraturePublicationResult",
    "LiteratureWriteCoordinator", "PublicationItem", "scientific_row_content",
    "scientific_row_digest",
]
