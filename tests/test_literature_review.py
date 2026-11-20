"""Curator approval is bound to every exact extraction/gate fingerprint."""
from __future__ import annotations

from dataclasses import replace

import pytest

from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.models import CitationRecord, RetractionCheck
from bromodomain_triage.literature.queue import QueueEvent, ReviewQueue
from bromodomain_triage.literature.review import (
    CuratorChecklist,
    ReviewDecision,
    ReviewEvidence,
    primary_evidence_eligible,
)
from bromodomain_triage.literature.structures import ChemicalDatabaseVerifier, standardize_candidate
from bromodomain_triage.literature.targets import TargetAssayBinding, TargetResolutionContext
from bromodomain_triage.orchestration.errors import ContractError
from tests.test_literature_models import candidate, sha, source

AT = "2026-01-05T12:00:00+00:00"


def gate_records(
    *, content=b"<article>v1</article>", candidate_changes=None, target_suffix=False,
    resolution_changes=None, verification_changes=None, citation_changes=None,
    retraction_changes=None,
):
    doc = source(content)
    extracted = candidate(doc, **(candidate_changes or {}))
    standardized = standardize_candidate(extracted)
    response = {"PropertyTable": {"Properties": [{
        "CID": 2244, "InChIKey": standardized.inchikey, "SMILES": standardized.parent_smiles,
    }]}}
    verification_kwargs = dict(
        database="pubchem", match_type="exact_inchikey", endpoint="offline-cache",
        retrieved_at="2026-01-05T12:30:00+00:00", request_sha256="1" * 64,
    )
    verification_kwargs.update(verification_changes or {})
    verification = ChemicalDatabaseVerifier().verify_cached(
        extracted, standardized, response, **verification_kwargs,
    )
    binding = TargetAssayBinding(
        candidate_key=extracted.content_key,
        target_domain_id="Q00002:4-6" if target_suffix else "Q00001:1-3",
        target_sequence="CCC" if target_suffix else "AAA",
        assay_method=extracted.assay_method,
        assay_observable=extracted.assay_observable,
        outcome=extracted.outcome,
        source_relation=extracted.relation,
        source_outcome=extracted.source_outcome,
        value=extracted.value,
        units=extracted.units,
        threshold_value=extracted.threshold_value,
        threshold_comparator=extracted.threshold_comparator,
    )
    citation_kwargs = dict(
        doi=doc.doi, title=doc.title, container=doc.container,
        source_snapshot_fingerprint=doc.snapshot_fingerprint, retrieved_at=doc.retrieval.retrieved_at,
    )
    citation_kwargs.update(citation_changes or {})
    citation = CitationRecord(**citation_kwargs)
    retraction_kwargs = dict(
        doi=doc.doi, source_content_sha256=doc.content_sha256, source_version=doc.version,
        endpoint="offline-cache", checked_at=AT, status="no_retraction_flag_found", response_sha256=sha("response"),
    )
    retraction_kwargs.update(retraction_changes or {})
    retraction = RetractionCheck(**retraction_kwargs)
    target_resolution = TargetResolutionContext.for_candidate(
        extracted, **(resolution_changes or {}),
    )
    evidence = ReviewEvidence.from_records(
        extracted, doc, standardized, target_resolution,
        (binding,), verification, citation, retraction,
    )
    return evidence


def approved(evidence=None, **changes):
    evidence = evidence or gate_records()
    fields = dict(
        candidate_key=evidence.candidate_key,
        status="approved",
        curator_id="local-curator-1",
        decided_at=AT,
        rationale="All source and gate records checked against the snapshot",
        evidence=evidence,
        checklist=CuratorChecklist(True, True, True, True, True, True),
    )
    fields.update(changes)
    return ReviewDecision(**fields)


def test_approval_binds_all_inputs_and_changed_inputs_require_new_review():
    evidence = gate_records()
    decision = approved(evidence)
    assert decision.authorizes(evidence)
    changed = [
        gate_records(candidate_changes={"value": 2.0}),
        gate_records(content=b"<article>v2</article>"),
        gate_records(candidate_changes={"engine_version": "2.0.0"}),
        gate_records(target_suffix=True),
        gate_records(resolution_changes={"organism": "Mus musculus"}),
        gate_records(verification_changes={"retrieved_at": "2026-01-05T13:30:00+00:00"}),
        gate_records(citation_changes={"retrieved_at": "2026-01-05T13:00:00+00:00"}),
        gate_records(retraction_changes={"checked_at": "2026-01-05T13:00:00+00:00"}),
    ]
    assert len({item.evidence_fingerprint for item in changed}) == len(changed)
    assert all(not decision.authorizes(item) for item in changed)
    assert all(item.candidate_key != decision.candidate_key or item.evidence_fingerprint != evidence.evidence_fingerprint for item in changed)


def test_approval_requires_each_checklist_item_and_rejection_never_authorizes():
    evidence = gate_records()
    with pytest.raises(ContractError, match="every individual curator confirmation"):
        approved(evidence, checklist=CuratorChecklist(True, True, True, False, True, True))
    rejected = approved(evidence, status="rejected", checklist=CuratorChecklist(False, False, False, False, False, False))
    correction = approved(evidence, status="needs_correction")
    assert not rejected.authorizes(evidence)
    assert not correction.authorizes(evidence)


def test_identical_decision_replay_is_idempotent_and_history_tamper_fails(tmp_path):
    evidence = gate_records()
    decision = approved(evidence)
    queue = ReviewQueue(tmp_path / "queue.jsonl")
    PaperAdmissionBudget(queue).admit(["10.1234/public.synthetic"], at=AT, run_id="admission-run")
    queue.append(QueueEvent.create(
        "CandidatePresented", run_id="run-1", recorded_at=AT,
        logical_payload={"candidate_key": evidence.candidate_key},
        publication_id="10.1234/public.synthetic", candidate_key=evidence.candidate_key,
    ))
    assert decision.record(queue, run_id="run-1", publication_id="10.1234/public.synthetic")
    replay = replace(decision, decided_at="2026-01-06T00:00:00+00:00")
    assert replay.decision_id == decision.decision_id
    assert not replay.record(queue, run_id="run-1", publication_id="10.1234/public.synthetic")
    assert len(queue.events()) == 3
    path = tmp_path / "queue.jsonl"
    path.write_text(path.read_text().replace("All source and gate", "Changed source and gate"), encoding="utf-8")
    with pytest.raises(ContractError, match="identity drift|digest tampering|malformed"):
        queue.state()


def test_unreviewed_or_null_confidence_candidates_are_not_primary_eligible():
    evidence = gate_records()
    decision = approved(evidence)
    assert not primary_evidence_eligible(None, evidence, confidence_value=1.0)
    assert not primary_evidence_eligible(decision, evidence, confidence_value=None)
    assert primary_evidence_eligible(decision, evidence, confidence_value=1.0)
