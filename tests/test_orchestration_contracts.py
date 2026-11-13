"""Focused contracts, registry and authority tests for orchestration."""
from __future__ import annotations

import json
from dataclasses import replace

import pytest

from bromodomain_triage.orchestration.authority import AcquisitionWriteDenied
from bromodomain_triage.orchestration.errors import AuthorizationError, ContractError, RegistryError
from bromodomain_triage.orchestration.models import (
    BATCH_STATES,
    COVERAGE_STATES,
    CandidateBatch,
    CoverageRecord,
    DomainGroupMap,
    QueryScope,
    RunManifest,
    RunSpec,
    TargetIdentity,
    TargetScope,
    canonical_json,
    fingerprint,
)
from bromodomain_triage.orchestration.registry import DEFAULT_REGISTRY_PATH, ToolRegistry


def target(accession="P12345", start=1, sequence="ACDE"):
    return TargetIdentity(
        target_domain_id=f"{accession}:{start}-{start + len(sequence) - 1}",
        target_sequence=sequence,
    )


def scope():
    return TargetScope(scope_id="exact-v1", targets=(target(),))


def spec(**changes):
    values = dict(
        name="test-run",
        version="1.0.0",
        target_scope=scope(),
        query_scope=QueryScope(scope_id="query-v1", universe_id="public-test", public=True),
        registry_version="orchestration-tools.v1",
        motif_library_version="motifs-v1",
        domain_group_map=DomainGroupMap(version="groups-v1", groups={}, curation_ref="curated:none"),
        requery_cap=2,
        inference_rerun_cap=2,
        inputs={"seed": "0" * 64},
    )
    values.update(changes)
    return RunSpec(**values)


def coverage(**changes):
    values = dict(
        coverage_id="coverage-a",
        source="chembl",
        target_scope=scope(),
        domain_group="A",
        status="completed_empty",
        coverage_proof="1" * 64,
        record_count=0,
    )
    values.update(changes)
    return CoverageRecord(**values)


def batch():
    return CandidateBatch(
        batch_id="batch-a", tool="cached-bioactivity-acquisition", source="chembl",
        target_scope=scope(), candidates=({"provenance_ref": "candidate-1"},),
        coverage=(coverage(),), status="completed",
        retrieval_provenance={"cache": "validated-public-v1"}, licences={"chembl": "CC-BY-SA-3.0"},
    )


def test_canonical_documents_are_deterministic_strict_and_exact():
    first = target()
    assert canonical_json(first) == canonical_json(target())
    assert first.fingerprint == target().fingerprint
    assert first.uniprot_accession == "P12345"
    assert first.start == 1 and first.end == 4
    assert "target_sequence" not in first.public_dict()
    with pytest.raises(ContractError, match="contradict"):
        TargetIdentity(target_domain_id="P12345:1-4", target_sequence="ACDE", start=2)
    with pytest.raises(ContractError, match="unknown field"):
        TargetIdentity.from_dict({**first.to_dict(), "unexpected": True})
    with pytest.raises(ContractError, match="schema_version"):
        TargetIdentity.from_dict({**first.to_dict(), "schema_version": 99})


def test_run_spec_caps_worker_bounds_explicit_unmapped_and_fingerprint():
    original = spec()
    assert spec().run_id == original.run_id
    assert original.domain_group_map.group_for(target().target_domain_id) is None
    for field in ("requery_cap", "inference_rerun_cap"):
        with pytest.raises(ContractError, match=">= 0"):
            spec(**{field: -1})
    with pytest.raises(ContractError, match="between 1 and 4"):
        spec(worker_cap=5)
    assert {record for record in COVERAGE_STATES} >= {
        "completed_empty", "tested_inactive", "inconclusive", "unmapped",
        "unsupported", "unavailable", "failed", "incomplete",
    }
    with pytest.raises(ContractError, match="unknown acquisition coverage"):
        coverage(status="empty-ish")


def test_candidate_batch_fingerprint_and_terminal_empty_distinction():
    original = batch()
    assert CandidateBatch.from_dict(original.to_dict()) == original
    with pytest.raises(ContractError, match="fingerprint drift"):
        CandidateBatch.from_dict({**original.to_dict(), "candidates": ()})
    empty = replace(batch(), batch_id="empty", candidates=(), status="completed_empty", content_fingerprint="")
    assert empty.status == "completed_empty" and not empty.candidates
    for state in BATCH_STATES - {"completed", "completed_empty"}:
        unavailable = replace(batch(), batch_id=state, candidates=(), status=state, refusal_reason=state, content_fingerprint="")
        assert unavailable.status == state


def test_registry_resolution_and_preexecution_refusal(tmp_path):
    registry = ToolRegistry.load(worker_cap=4)
    assert registry.resolve("chemotype-inference", phase="inference").adapter_version == "1.0.0"
    with pytest.raises(RegistryError, match="undeclared"):
        registry.resolve("not-registered", phase="inference")
    with pytest.raises(RegistryError, match="declared for"):
        registry.resolve("chemotype-inference", phase="acquisition")
    with pytest.raises(RegistryError, match="version drift"):
        registry.resolve("chemotype-inference", phase="inference", adapter_version="9")
    for value in (0, 5, True, 1.5):
        with pytest.raises(RegistryError, match="1 through 4"):
            ToolRegistry.load(worker_cap=value)
    document = json.loads(DEFAULT_REGISTRY_PATH.read_text())
    document["tools"][0]["adapter"] = "os.system"
    path = tmp_path / "tools.yml"
    path.write_text(json.dumps(document))
    with pytest.raises(RegistryError, match="arbitrary/undeclared"):
        ToolRegistry.load(path)
    document = json.loads(DEFAULT_REGISTRY_PATH.read_text())
    document["tools"][0]["adapter_version"] = "9"
    path.write_text(json.dumps(document))
    with pytest.raises(RegistryError, match="drift"):
        ToolRegistry.load(path)


def test_acquisition_guard_refuses_before_mutation_and_retains_candidates(ledger):
    original = batch()
    guard = AcquisitionWriteDenied(original)
    before = ledger.query(include_superseded=True)
    with pytest.raises(AuthorizationError):
        guard.append([{"not": "written"}])
    with pytest.raises(AuthorizationError):
        guard.supersede("missing", {})
    assert ledger.query(include_superseded=True) == before
    assert guard.candidates == original.candidates
    assert len(guard.refused_attempts) == 2


def test_manifest_sequence_safety_and_worker_independent_logical_identity(tmp_path):
    first = RunManifest(
        run_id="run-one", parent_run_id=None, spec=spec(worker_cap=1),
        registry_version="orchestration-tools.v1", registry_fingerprint="2" * 64,
        status="completed", conflict_policy="manual_review_with_corrections.v1",
        worker_cap=1, requery_cap=2, inference_rerun_cap=2,
        assessment_publication_committed=True,
        started_at="2026-01-01T00:00:00+00:00", ended_at="2026-01-01T00:00:01+00:00",
        tool_versions={"triage-assessor": "1.0.0"}, licences={"chembl": "CC-BY-SA-3.0"},
    )
    second = replace(first, run_id="run-two", spec=spec(worker_cap=4), worker_cap=4)
    assert first.logical_fingerprint == second.logical_fingerprint
    public = first.public_dict()
    assert "target_sequence" not in public["spec"]["target_scope"]["targets"][0]
    serialized = json.dumps(public)
    assert "ACDE" not in serialized
