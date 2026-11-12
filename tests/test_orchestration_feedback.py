"""Versioned support-gap routing and independent bounded loop tests."""
from __future__ import annotations

from dataclasses import replace

from bromodomain_triage.chemistry import CompoundRegistry
from bromodomain_triage.chemistry import init_db as init_registry
from bromodomain_triage.ledger import init_db

import pytest

from bromodomain_triage.orchestration.errors import AuthorizationError, CapReachedError, ContractError
from bromodomain_triage.orchestration.feedback import (
    FeedbackController,
    authorize_requery_egress,
    plan_targeted_requeries,
)
from bromodomain_triage.orchestration.models import (
    Checkpoint,
    ChemotypeSupport,
    CoverageRecord,
    DomainGroupMap,
    TargetScope,
    content_key,
)
from bromodomain_triage.orchestration.persistence import RunStore, atomic_write_json
from bromodomain_triage.orchestration.registry import ToolRegistry

from tests.test_orchestration_contracts import QueryScope, scope, spec, target
from tests.test_orchestration_persistence import checkpoint_for


@pytest.fixture
def registry(tmp_path):
    path = tmp_path / "compounds.sqlite"
    init_registry(path)
    with CompoundRegistry(path) as registry_:
        yield registry_


def groups():
    return DomainGroupMap(
        version="curated-groups-v1", groups={"A": (target().target_domain_id,), "B": (target("P12346").target_domain_id,)}, curation_ref="curated:test-v1",
    )


def scopes():
    target_scope = TargetScope(scope_id="group-A", targets=(target(),))
    return {"A": target_scope, "B": TargetScope(scope_id="group-B", targets=(target("P12346"),))}


def support():
    return ChemotypeSupport(
        chemotype_id="chemotype-public-1", chemotype_version="chemotypes-v1",
        motif_library_version="motifs-v1", target_domain_id=target().target_domain_id,
        support_rows=(content_key({
            "evidence_type": "structural_pose", "provenance_kind": "pdb_id",
            "provenance_ref": "PUB1/LIG/A", "compound_id": "PUBLIC-COMPOUND",
            "target_domain_id": target().target_domain_id,
        }),),
    )


def covered(status="completed_empty", **changes):
    group_scope = scopes()["B"]
    values = dict(
        coverage_id=f"coverage-{status}", source="chembl", target_scope=group_scope,
        domain_group="B", status=status, coverage_proof="a" * 64,
        record_count=0, reason="",
    )
    values.update(changes)
    return CoverageRecord(**values)


def controller(tmp_path, **changes):
    run_spec = spec(
        domain_group_map=groups(), target_scope=TargetScope(
            scope_id="all-exact", targets=(target(), target("P12346")),
        ), **changes,
    )
    registry = ToolRegistry.load(worker_cap=run_spec.worker_cap)
    return FeedbackController(RunStore.create(
        run_spec, root=tmp_path / ".work" / "orchestration", registry_fingerprint=registry.fingerprint,
    ))


def test_only_supported_group_and_proven_empty_gap_routes_once():
    plan = plan_targeted_requeries(
        [support()], [covered(), covered(coverage_id="duplicate")], group_map=groups(),
        group_scopes=scopes(), query_scope=QueryScope(scope_id="public", universe_id="public", public=True),
    )
    assert len(plan.requests) == 1
    request = plan.requests[0]
    assert request.domain_group == "B" and request.source == "chembl"
    assert request.iteration == 1
    assert any(note["reason"] == "duplicate_coverage_scope" for note in plan.notes)
    repeated = plan_targeted_requeries(
        [support(), support()], [covered()], group_map=groups(), group_scopes=scopes(),
        query_scope=QueryScope(scope_id="public", universe_id="public", public=True),
    )
    assert len(repeated.requests) == 1
    assert any(note["reason"] == "duplicate_request" for note in repeated.notes)


def test_absence_inactive_inconclusive_unavailable_failed_incomplete_never_route():
    statuses = [
        covered("cached_without_coverage_proof", coverage_proof=None),
        covered("unavailable", coverage_proof=None),
        covered("failed", coverage_proof=None),
        covered("incomplete", coverage_proof=None),
        covered("unsupported", coverage_proof=None),
        covered("unmapped", coverage_proof=None),
        covered(
            "completed_empty", coverage_id="arbitrary-source", source="invented-distance-service"
        ),
        covered("completed", coverage_id="no-proof", coverage_proof=None),
        # Tested inactive and inconclusive evidence are actual records, not
        # completed-empty absence and never enter the gaps map.
        covered("completed", coverage_id="tested-inactive", record_count=1, coverage_proof="b" * 64),
        covered("completed", coverage_id="inconclusive-observation", record_count=1, coverage_proof="c" * 64),
    ]
    plan = plan_targeted_requeries(
        [support()], statuses, group_map=replace(groups(), groups={"A": (target().target_domain_id,), "B": (target("P12346").target_domain_id,)}),
        group_scopes=scopes(), query_scope=QueryScope(scope_id="private", universe_id="unpublished", public=False),
    )
    assert plan.requests == ()
    assert {note["reason"] for note in plan.notes} >= {
        "unavailable", "failed", "incomplete", "unsupported", "unmapped",
        "unsupported_source",
    }
    missing_scope = plan_targeted_requeries(
        [support()], [covered()], group_map=groups(),
        group_scopes={"A": scopes()["A"]},
        query_scope=QueryScope(scope_id="public", universe_id="public", public=True),
    )
    assert missing_scope.requests == ()
    assert {note["reason"] for note in missing_scope.notes} == {"missing_curated_target_scope"}
    with pytest.raises(ContractError, match="ambiguous target mapping"):
        DomainGroupMap(
            version="ambiguous-groups-v1",
            groups={
                "A": (target().target_domain_id,),
                "distance-derived-B": (target().target_domain_id,),
            },
            curation_ref="curated:ambiguous-test",
        )
    with pytest.raises(Exception, match="coverage-proof"):
        covered("completed_empty", coverage_proof=None, coverage_id="invalid-no-proof")
    assert all("smiles" not in note for note in plan.notes)


def test_cap_two_refuses_distinct_third_before_transport_and_deduplicates(tmp_path):
    control = controller(tmp_path, requery_cap=2, inference_rerun_cap=0)
    request = plan_targeted_requeries(
        [support()], [covered()], group_map=groups(), group_scopes=scopes(),
        query_scope=QueryScope(scope_id="public", universe_id="public", public=True),
    ).requests[0]
    transported = []
    first = control.issue_requery(request, lambda req: transported.append(req) or {"status": "completed_empty"})
    assert first.consumed and first.status == "completed_empty"
    duplicate = control.issue_requery(replace(request, iteration=99), lambda req: pytest.fail("duplicate transported"))
    assert duplicate.status == "deduplicated" and not duplicate.consumed
    failed = control.issue_requery(replace(request, reason="second distinct issued attempt", deduplication_key=""), lambda req: (_ for _ in ()).throw(OSError("source down")))
    assert failed.status == "failed" and failed.consumed
    assert control.store.manifest.requery_used == 2
    with pytest.raises(CapReachedError):
        control.issue_requery(replace(request, reason="third distinct issued attempt", deduplication_key=""), lambda req: pytest.fail("cap refusal transported"))
    assert len(transported) == 1
    assert control.store.manifest.status == "cap_reached"
    assert control.store.manifest.exhausted_counter == "requery"
    assert control.store.manifest.inference_reruns_used == 0
    assert control.store.manifest.attempted_next_operation["used"] == 2


def test_initial_inference_is_free_and_rerun_capacity_is_independent(tmp_path):
    control = controller(tmp_path, requery_cap=0, inference_rerun_cap=1)
    assert control.begin_inference_rerun(initial=True) == 0
    assert control.store.manifest.inference_reruns_used == 0
    assert control.begin_inference_rerun(evidence_changed=False) is None
    assert control.begin_inference_rerun(evidence_changed=True) == 1
    assert control.store.manifest.requery_used == 0
    assert control.store.manifest.inference_reruns_used == 1
    with pytest.raises(CapReachedError):
        control.begin_inference_rerun(evidence_changed=True)
    assert control.store.manifest.exhausted_counter == "inference_rerun"


def test_checkpoint_resume_retains_counters_and_issued_request_deduplication(tmp_path):
    control = controller(tmp_path, requery_cap=2, inference_rerun_cap=1)
    request = plan_targeted_requeries(
        [support()], [covered()], group_map=groups(), group_scopes=scopes(),
        query_scope=QueryScope(scope_id="public", universe_id="public", public=True),
    ).requests[0]
    transport = []

    def persist_request(issued):
        atomic_write_json(
            control.store.root / "requests" / issued.deduplication_key / "request.json",
            {"state": "issued", "request": issued.to_dict()}, safe=False,
        )

    control.issue_requery(
        request, lambda req: transport.append(req) or {"status": "completed_empty"},
        request_checkpoint=persist_request,
    )
    assert control.begin_inference_rerun(initial=True) == 0
    assert control.begin_inference_rerun(evidence_changed=True) == 1
    ledger_path = tmp_path / "checkpoint-ledger.sqlite"
    init_db(ledger_path)
    control.store.write_checkpoint(checkpoint_for(control.store, ledger_path))

    reopened = RunStore.reopen(
        root=tmp_path / ".work" / "orchestration", run_id=control.store.spec.run_id,
        registry_fingerprint=control.store.registry_fingerprint,
    )
    resumed = FeedbackController(reopened)
    resumed.store.validate_resume(
        resumed.store.read_checkpoint(), ledger_path=ledger_path, artifact_paths={},
    )
    outcome = resumed.issue_requery(
        replace(request, iteration=50),
        lambda req: pytest.fail("resumed duplicate reached transport"),
    )
    assert outcome.status == "deduplicated"
    assert outcome.consumed is False
    assert len(transport) == 1
    assert resumed.store.manifest.requery_used == 1
    assert resumed.store.manifest.inference_reruns_used == 1
    assert resumed.store.manifest.requests == control.store.manifest.requests


def test_requery_whole_batch_confidentiality_guard_precedes_transport(registry):
    from bromodomain_triage.chemistry import standardise_structure
    from tests.test_ingest_confidential import B5_SMILES

    compound_id = registry.curate(
        B5_SMILES, source_kind="in_house", library_or_catalogue="test in-house library",
        plate="Plate 4", well="B5",
    )
    assert compound_id == standardise_structure(B5_SMILES).inchikey
    request = plan_targeted_requeries(
        [support()], [covered()], group_map=groups(), group_scopes=scopes(),
        query_scope=QueryScope(scope_id="public", universe_id="public", public=True),
    ).requests[0]
    transported = []
    authorizations = []

    def guarded_transport(candidate, query_scope, *, allow_external_egress=False):
        authorization = authorize_requery_egress(
            candidate, query_scope, registry,
            allow_external_egress=allow_external_egress,
        )
        authorizations.append(authorization)
        transported.append(candidate)

    for identifier in (compound_id, compound_id[:14], B5_SMILES):
        scoped = replace(
            request,
            support_rows=(content_key({
                "evidence_type": "structural_pose", "provenance_kind": "pdb_id",
                "provenance_ref": "private-observation", "compound_id": identifier,
                "target_domain_id": target().target_domain_id,
            }),),
            deduplication_key="",
        )
        public_scope = QueryScope(
            scope_id="public-envelope", universe_id="public", public=True,
            compound_ids=(identifier,),
        )
        with pytest.raises(AuthorizationError):
            guarded_transport(scoped, public_scope)
        private_scope = QueryScope(
            scope_id="confidential-sequence", universe_id="unpublished", public=False,
            compound_ids=(identifier,),
        )
        with pytest.raises(AuthorizationError, match="nonpublic"):
            guarded_transport(scoped, private_scope)
        guarded_transport(scoped, private_scope, allow_external_egress=True)
    assert len(transported) == 3
    assert transported
    assert len(authorizations) == 3
    assert all(record["authorization"] == "explicit" for record in authorizations)
    assert all(record["public_query_scope"] is False for record in authorizations)
    assert all("target_scope_fingerprint" in record for record in authorizations)
