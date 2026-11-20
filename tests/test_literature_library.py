"""Fail-closed complete-library inference and separate inactive aggregation."""
from __future__ import annotations

import json

import pytest

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.ledger.schema import init_db
from bromodomain_triage.ledger.store import Ledger
from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.library import (
    ImpliedInactiveCandidate,
    ImpliedInactiveRequest,
    ImpliedInactiveReview,
    ScreenedLibraryManifest,
    ScreenedLibraryMember,
    generate_implied_inactives,
    implied_inactive_row,
)
from bromodomain_triage.literature.models import CitationRecord, RetractionCheck
from bromodomain_triage.literature.publication import LibraryPublicationItem, LiteratureWriteCoordinator
from bromodomain_triage.literature.queue import QueueEvent, ReviewQueue
from bromodomain_triage.orchestration.errors import ContractError, PublicationError
from tests.test_literature_models import sha, source
from tests.test_literature_targets import domain, seed

AT = "2026-01-05T12:00:00+00:00"
CURATED_SEED = seed(domain())


def infer(request, doc):
    return generate_implied_inactives(request, doc, seed=CURATED_SEED)


def member(member_id, smiles="CCO", *, screened=True, resolved=True):
    structure = standardise_structure(smiles)
    return ScreenedLibraryMember(
        member_id=member_id,
        standardized_parent_smiles=structure.parent_smiles if resolved else None,
        standardized_parent_inchikey=structure.inchikey if resolved else None,
        structure_verification_fingerprint=sha("verify-" + member_id) if resolved else None,
        screened=screened,
    )


def manifest(**changes):
    fields = dict(
        library_name="Synthetic screened collection",
        library_version="2026.01",
        supplier="Synthetic public fixture supplier",
        source_doi="10.1234/public.synthetic",
        source_snapshot_fingerprint=source().snapshot_fingerprint,
        library_evidence="Synthetic fixture Table S1 complete membership",
        members=(member("m1", "CCO"), member("m2", "CCC")),
        complete_member_list=True,
        licence="CC BY 4.0",
        terms="Synthetic fixture; processing permitted",
        retrieved_at=AT,
    )
    fields.update(changes)
    return ScreenedLibraryManifest.create(**fields)


def request(**changes):
    fields = dict(
        manifest=manifest(),
        assay_method="TR-FRET",
        assay_observable="IC50",
        target_domain_id="Q00001:1-3",
        target_sequence="AAA",
        reviewed_hit_member_ids=("m1",),
        reviewed_hit_decision_ids={"m1": "reviewed-hit-decision-1"},
        hit_accounting_complete=True,
        detection_limit_value=10.0,
        detection_limit_comparator="<",
        detection_limit_units="uM",
        detection_limit_relation="source reported detection boundary",
    )
    fields.update(changes)
    return ImpliedInactiveRequest(**fields)


def test_complete_screened_minus_human_reviewed_hits_is_deterministic():
    first = infer(request(), source())
    second = infer(request(), source())
    assert first.status == "completed"
    assert len(first.candidates) == 1
    inferred = first.candidates[0]
    assert inferred.member_id == "m2" and inferred.outcome == "inactive"
    assert inferred.evidence_type == "library_implied_inactive"
    assert inferred.content_key == second.candidates[0].content_key
    assert inferred.detection_limit_value == 10.0
    assert inferred.detection_limit_units == "uM"
    assert inferred.doi == source().doi


@pytest.mark.parametrize("changes,reason", [
    ({"manifest": manifest(library_name=None)}, "library_unidentified"),
    ({"manifest": manifest(complete_member_list=False)}, "incomplete_library_membership"),
    ({"manifest": manifest(members=(member("m1"), member("m2", "CCC", screened=False),))}, "unscreened_library_members"),
    ({"manifest": manifest(members=(member("m1"), member("m2", "CCC", resolved=False),))}, "unresolved_library_structures"),
    ({"detection_limit_value": None}, "detection_limit_missing_or_malformed"),
    ({"detection_limit_units": None}, "detection_limit_missing_or_malformed"),
    ({"hit_accounting_complete": False}, "incomplete_hit_accounting"),
    ({"reviewed_hit_decision_ids": {}}, "reported_hit_human_review_incomplete"),
])
def test_incomplete_premises_return_zero_candidates_with_distinct_reasons(changes, reason):
    result = infer(request(**changes), source())
    assert result.status == "refused"
    assert result.candidates == ()
    assert result.refusal_reason == reason


@pytest.mark.parametrize("changes", [
    {"target_sequence": "CCC"},
    {"target_domain_id": "Q00001:4-6", "target_sequence": "CCC"},
])
def test_invalid_target_identity_or_sequence_generates_no_implied_inactives(changes):
    with pytest.raises(ContractError, match="curated seed"):
        infer(request(**changes), source())


def review_for(inferred, citation, retraction, **changes):
    fields = dict(
        candidate_key=inferred.content_key,
        citation_fingerprint=citation.fingerprint,
        retraction_check_fingerprint=retraction.check_fingerprint,
        status="approved",
        curator_id="local-curator-1",
        decided_at=AT,
        rationale="Membership, screening, reported-hit exclusion and detection limit checked",
        member_identity_confirmed=True,
        screen_inclusion_confirmed=True,
        reported_hit_exclusion_confirmed=True,
        assay_detection_limit_confirmed=True,
    )
    fields.update(changes)
    return ImpliedInactiveReview(**fields)


def test_human_confirmed_rows_preserve_limit_provenance_and_aggregate_separately(tmp_path):
    inferred = infer(request(), source()).candidates[0]
    citation = CitationRecord.from_source(source())
    retraction = RetractionCheck(
        doi=source().doi, source_content_sha256=source().content_sha256,
        source_version=source().version, endpoint="offline-cache", checked_at=AT,
        status="no_retraction_flag_found", response_sha256=sha("retraction"),
    )
    row = implied_inactive_row(
        inferred, review_for(inferred, citation, retraction), source(), citation, retraction,
        run_id="library-run",
    )
    assert row["value"] is None and row["units"] is None
    assert row["threshold_value"] == 10.0 and row["threshold_comparator"] == "<"
    assert row["provenance_ref"] == source().doi
    note = json.loads(row["infra_note"])
    assert note["detection_limit_units"] == "uM"
    assert note["detection_limit_relation"] == "source reported detection boundary"
    assert note["library_version"] == "2026.01" and note["member_id"] == "m2"

    direct = dict(row)
    direct.update(evidence_type="direct_measurement", value=20.0, units="uM", infra_note="direct fixture")
    path = tmp_path / "ledger.sqlite"
    init_db(path)
    with Ledger(path) as ledger:
        with ledger.atomic():
            ledger.append([row, direct])
        assert ledger.outcome_counts() == {
            "direct_measurement": {"inactive": 1},
            "library_implied_inactive": {"inactive": 1},
        }

    with pytest.raises(ContractError, match="human confirmation"):
        implied_inactive_row(
            inferred,
            review_for(inferred, citation, retraction, status="rejected"),
            source(), citation, retraction, run_id="must-not-write",
        )


def test_implied_inactive_publication_requires_durable_review_and_uses_coordinator_replay(tmp_path):
    doc = source()
    inferred = infer(request(), doc).candidates[0]
    citation = CitationRecord.from_source(doc)
    retraction = RetractionCheck(
        doi=doc.doi, source_content_sha256=doc.content_sha256,
        source_version=doc.version, endpoint="offline-cache", checked_at=AT,
        status="no_retraction_flag_found", response_sha256=sha("retraction"),
    )
    decision = review_for(inferred, citation, retraction)
    item = LibraryPublicationItem(inferred, doc, citation, retraction, decision)
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    PaperAdmissionBudget(queue).admit([doc.doi], at=AT, run_id="library-admission")
    queue.append(QueueEvent.create(
        "CandidatePresented", run_id="library-acquisition", recorded_at=AT,
        publication_id=doc.doi, candidate_key=inferred.content_key,
        logical_payload={"candidate_fingerprint": inferred.fingerprint},
    ))
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=CURATED_SEED,
    )
    path = tmp_path / "journal.json"
    kwargs = dict(run_id="library-run", started_at=AT, journal_path=path)
    with pytest.raises(PublicationError, match="durable human decision"):
        coordinator.publish((item,), queue, **kwargs)
    assert decision.record(queue, run_id="library-review", publication_id=doc.doi)
    assert not decision.record(queue, run_id="library-review", publication_id=doc.doi)

    result = coordinator.publish((item,), queue, **kwargs)
    replay = coordinator.resume((item,), queue, **kwargs)
    assert result.row_ids == replay.row_ids and replay.replayed
    assert result.logical_manifest() == replay.logical_manifest()
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        rows = ledger.query(include_superseded=True)
        assert len(rows) == 1
        assert rows[0]["evidence_type"] == "library_implied_inactive"
        assert ledger.outcome_counts() == {"library_implied_inactive": {"inactive": 1}}
    note = json.loads(rows[0]["infra_note"])
    assert note["literature_row_key"] and note["candidate_key"] == inferred.content_key
    lineage = result.writes[0]
    assert lineage["engine_name"] is None and lineage["engine_version"] is None
    assert lineage["verification_fingerprint"] == inferred.structure_verification_fingerprint
    assert queue.state().publications[inferred.content_key].logical_payload["row_count"] == 1


@pytest.mark.parametrize("changes", [
    {"target_sequence": "CCC"},
    {"target_domain_id": "Q00001:4-6", "target_sequence": "CCC"},
])
def test_forged_library_target_cannot_write_through_direct_coordinator_item(tmp_path, monkeypatch, changes):
    doc = source()
    valid = infer(request(), doc).candidates[0]
    inferred = ImpliedInactiveCandidate.from_dict({
        **valid.to_dict(), **changes, "content_key": "",
    })
    citation = CitationRecord.from_source(doc)
    retraction = RetractionCheck(
        doi=doc.doi, source_content_sha256=doc.content_sha256,
        source_version=doc.version, endpoint="offline-cache", checked_at=AT,
        status="no_retraction_flag_found", response_sha256=sha("retraction"),
    )
    decision = review_for(inferred, citation, retraction)
    item = LibraryPublicationItem(inferred, doc, citation, retraction, decision)
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    PaperAdmissionBudget(queue).admit([doc.doi], at=AT, run_id="library-admission")
    queue.append(QueueEvent.create(
        "CandidatePresented", run_id="library-acquisition", recorded_at=AT,
        publication_id=doc.doi, candidate_key=inferred.content_key,
        logical_payload={"candidate_fingerprint": inferred.fingerprint},
    ))
    decision.record(queue, run_id="library-review", publication_id=doc.doi)
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=CURATED_SEED,
    )
    monkeypatch.setattr(Ledger, "append", lambda *args: pytest.fail("forged library target ledger append"))
    with pytest.raises(PublicationError, match="implied-inactive publication gate"):
        coordinator.publish(
            (item,), queue, run_id="library-run", started_at=AT,
            journal_path=tmp_path / "journal.json",
        )
    assert queue.state().publications == {}
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []


def test_final_library_publication_revalidates_admission(tmp_path, monkeypatch):
    doc = source()
    inferred = infer(request(), doc).candidates[0]
    citation = CitationRecord.from_source(doc)
    retraction = RetractionCheck(
        doi=doc.doi, source_content_sha256=doc.content_sha256,
        source_version=doc.version, endpoint="offline-cache", checked_at=AT,
        status="no_retraction_flag_found", response_sha256=sha("retraction"),
    )
    decision = review_for(inferred, citation, retraction)
    item = LibraryPublicationItem(inferred, doc, citation, retraction, decision)
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    PaperAdmissionBudget(queue).admit([doc.doi], at=AT, run_id="library-admission")
    queue.append(QueueEvent.create(
        "CandidatePresented", run_id="library-acquisition", recorded_at=AT,
        publication_id=doc.doi, candidate_key=inferred.content_key,
        logical_payload={"candidate_fingerprint": inferred.fingerprint},
    ))
    assert decision.record(queue, run_id="library-review", publication_id=doc.doi)
    invalid_state = queue.state()
    invalid_state.admissions = {}
    monkeypatch.setattr(queue, "state", lambda: invalid_state)
    coordinator = LiteratureWriteCoordinator(
        tmp_path / "ledger.sqlite", tmp_path / "registry.sqlite", seed=CURATED_SEED,
    )
    with pytest.raises(PublicationError, match="pre-extraction paper admission"):
        coordinator.publish(
            (item,), queue, run_id="library-run", started_at=AT,
            journal_path=tmp_path / "journal.json",
        )
    with Ledger(tmp_path / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []
