"""Declarative static literature binding without canonical DAG interference."""
from __future__ import annotations

import json

import pytest

from bromodomain_triage.literature.acquisition import LiteratureAcquisitionAdapter
from bromodomain_triage.literature.models import AcquisitionBatch
from bromodomain_triage.orchestration.errors import RegistryError
from bromodomain_triage.orchestration.registry import DEFAULT_REGISTRY_PATH, ToolRegistry
from tests.test_literature_models import source


class StubEngine:
    def __init__(self, status):
        self.status = status
        self.calls = 0

    def extract(self, admitted, content):
        self.calls += 1
        return AcquisitionBatch(
            batch_id="stub-" + self.status, run_id="child-run", tool="literature-acquisition",
            status=self.status, reason="engine_unavailable" if self.status == "unavailable" else None,
        )


def test_static_registration_matches_adapter_and_failed_zero_children_are_safe(tmp_path):
    registry = ToolRegistry.load()
    resolved = registry.resolve("literature-acquisition", phase="acquisition")
    assert resolved.adapter == "literature_acquisition"
    assert resolved.definition.input_schema == "literature.acquisition-input.v1"
    assert resolved.definition.output_schema == "literature.candidate-batch.v1"
    assert resolved.definition.egress is True
    for status in ("unavailable", "completed_empty"):
        engine = StubEngine(status)
        batch, trace, record = LiteratureAcquisitionAdapter(engine).acquire_registered(
            registry, source(), source().retrieval.response_sha256.encode(), parent_run_id="parent",
        )
        assert engine.calls == 1
        encoded = repr(record)
        assert batch.status == status
        assert trace.status == ("unavailable" if status == "unavailable" else "zero_rows")
        assert record["registry_fingerprint"] == registry.fingerprint_for("literature-acquisition")
        assert "raw_smiles" not in encoded and "content.bin" not in encoded


def test_invalid_declaration_fails_before_engine_invocation(tmp_path):
    document = json.loads(DEFAULT_REGISTRY_PATH.read_text())
    for tool in document["tools"]:
        if tool["name"] == "literature-acquisition":
            tool["output_schema"] = "wrong.schema"
    path = tmp_path / "tools.yml"
    path.write_text(json.dumps(document))
    with pytest.raises(RegistryError, match="drift"):
        ToolRegistry.load(path)


def test_optional_registration_preserves_canonical_fingerprint(tmp_path):
    document = json.loads(DEFAULT_REGISTRY_PATH.read_text())
    without = {
        **document,
        "tools": [tool for tool in document["tools"] if tool["name"] != "literature-acquisition"],
    }
    path = tmp_path / "canonical-tools.yml"
    path.write_text(json.dumps(without))
    baseline = ToolRegistry.load(path)
    registered = ToolRegistry.load()
    assert registered.fingerprint == baseline.fingerprint
    assert registered.fingerprint_for("literature-acquisition") != baseline.fingerprint
    with pytest.raises(RegistryError, match="unknown explicit"):
        baseline.fingerprint_for("unknown-scope")
