"""Independent OCSR readers and candidate-only authority/traces."""
from __future__ import annotations

import hashlib
import json

import pytest

from bromodomain_triage.literature.acquisition import (
    AcquisitionTrace,
    CandidateOnlyWorker,
    OCSRResultAdapter,
)
from bromodomain_triage.literature.engines import OCSR_INVOCATION, OCSR_OUTPUT
from bromodomain_triage.literature.models import AcquisitionBatch, SourceLocation
from bromodomain_triage.orchestration.errors import AuthorizationError
from tests.literature_helpers import manifest_for, write_handshake_double
from tests.test_literature_models import candidate, sha


def ocsr_manifest(root, name="MARCUS-compatible DECIMER"):
    return manifest_for(
        root,
        distribution=name,
        engine_kind="ocsr",
        engine_version="2.0.0",
        invocation_schema=OCSR_INVOCATION,
        output_schema=OCSR_OUTPUT,
    )


def depiction_candidate():
    location = SourceLocation(page=3, figure="Figure 2", region="panel-A")
    return candidate(depiction_sha256=sha("same depiction"), location=location)


def raw_reading(manifest, extracted, **changes):
    document = {
        "schema": "literature.ocsr-result.v1",
        "distribution": manifest.distribution,
        "engine_version": manifest.engine_version,
        "source_revision": manifest.source_revision,
        "source_content_sha256": extracted.source_content_sha256,
        "depiction_sha256": extracted.depiction_sha256,
        "depiction_region": extracted.location.depiction_region,
        "raw_smiles": "CCO",
    }
    document.update(changes)
    return json.dumps(document, sort_keys=True).encode()


def test_valid_ocsr_result_preserves_engine_and_exact_depiction_identity(tmp_path):
    manifest = ocsr_manifest(tmp_path / "engine")
    write_handshake_double(manifest)
    extracted = depiction_candidate()
    result = OCSRResultAdapter().read_cached(manifest, raw_reading(manifest, extracted), engine_run_id="ocsr-run", expected=extracted)
    assert result.status == "completed"
    assert result.reading.raw_output_sha256 == hashlib.sha256(raw_reading(manifest, extracted)).hexdigest()
    assert result.reading.manifest_sha256 == manifest.fingerprint
    assert result.reading.depiction_region == "3:Figure 2:panel-A"


def test_missing_engine_wrong_revision_and_mismatched_region_fail_distinctly(tmp_path):
    missing = ocsr_manifest(tmp_path / "missing")
    extracted = depiction_candidate()
    assert OCSRResultAdapter().read_cached(missing, raw_reading(missing, extracted), engine_run_id="r", expected=extracted).status == "unavailable"
    manifest = ocsr_manifest(tmp_path / "engine")
    write_handshake_double(manifest)
    wrong_engine = raw_reading(manifest, extracted, source_revision="b" * 40)
    assert OCSRResultAdapter().read_cached(manifest, wrong_engine, engine_run_id="r", expected=extracted).reason == "ocsr_engine_identity_or_depiction_mismatch"
    wrong_region = raw_reading(manifest, extracted, depiction_region="3:Figure 2:other")
    assert OCSRResultAdapter().read_cached(manifest, wrong_region, engine_run_id="r", expected=extracted).status == "failed"
    assert OCSRResultAdapter().read_cached(manifest, b"bad", engine_run_id="r", expected=extracted).status == "failed"


def test_failed_unavailable_refused_zero_and_valid_batches_remain_auditable():
    extracted = candidate()
    batches = [
        AcquisitionBatch(batch_id="b1", run_id="r1", tool="literature-acquisition", status="failed", reason="engine_failed"),
        AcquisitionBatch(batch_id="b2", run_id="r2", tool="literature-acquisition", status="unavailable", reason="engine_absent"),
        AcquisitionBatch(batch_id="b3", run_id="r3", tool="literature-acquisition", status="refused", reason="egress_refused"),
        AcquisitionBatch(batch_id="b4", run_id="r4", tool="literature-acquisition", status="completed_empty"),
        AcquisitionBatch(batch_id="b5", run_id="r5", tool="literature-acquisition", status="completed", candidates=(extracted,)),
    ]
    traces = [AcquisitionTrace.from_batch(batch, parent_run_id="parent") for batch in batches]
    assert [batch.status for batch in batches] == ["failed", "unavailable", "refused", "completed_empty", "completed"]
    assert [trace.status for trace in traces] == ["failed", "unavailable", "refused", "zero_rows", "completed"]
    encoded = repr([trace.to_dict() for trace in traces])
    assert "CCO" not in encoded and "raw_smiles" not in encoded


def test_worker_has_no_writer_and_direct_append_curation_are_refused_before_spies():
    batch = AcquisitionBatch(batch_id="b", run_id="r", tool="literature-acquisition", status="completed_empty")
    worker = CandidateOnlyWorker(batch)
    assert not hasattr(worker, "ledger") and not hasattr(worker, "compound_registry")
    for method, arg in ((worker.append, []), (worker.publish, []), (worker.curate, "Csecret")):
        with pytest.raises(AuthorizationError):
            method(arg)
    with pytest.raises(AuthorizationError):
        worker.atomic()
    assert len(worker.refused_attempt_fingerprints) == 4
    assert all(len(value) == 64 for value in worker.refused_attempt_fingerprints)
