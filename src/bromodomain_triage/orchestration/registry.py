"""Strict JSON-subset-YAML tool declarations and static adapter resolution."""
from __future__ import annotations

import json
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .errors import RegistryError
from .models import canonical_json, fingerprint

DEFAULT_REGISTRY_PATH = Path(__file__).resolve().parents[3] / "config" / "tools.yml"
PHASES = frozenset({"acquisition", "curation", "inference", "feedback", "assessment"})


@dataclass(frozen=True)
class AdapterDefinition:
    adapter: str
    adapter_version: str
    phase: str
    input_schema: str
    output_schema: str
    egress: bool
    parallel_safe: bool


@dataclass(frozen=True)
class Tool:
    name: str
    definition: AdapterDefinition

    @property
    def adapter(self) -> str:
        return self.definition.adapter

    @property
    def adapter_version(self) -> str:
        return self.definition.adapter_version


# This is a closed code-side allowlist.  Declarative configuration selects one of
# these implementations; it can never name a module, object or import path.
_STATIC_ADAPTERS = {
    item.adapter: item
    for item in (
        AdapterDefinition("cached_structure", "1.0.0", "acquisition", "orchestration.cached-store-input.v1", "orchestration.candidate-batch.v1", False, True),
        AdapterDefinition("structure_entry", "2.0.0", "acquisition", "orchestration.structure-entry-input.v2", "orchestration.candidate-batch.v1", True, True),
        AdapterDefinition("cached_bioactivity", "1.0.0", "acquisition", "orchestration.cached-store-input.v1", "orchestration.candidate-batch.v1", False, True),
        AdapterDefinition("bioactivity_target", "1.0.0", "acquisition", "orchestration.bioactivity-target-input.v1", "orchestration.candidate-batch.v1", True, True),
        AdapterDefinition("targeted_requery", "1.0.0", "acquisition", "orchestration.requery-request.v1", "orchestration.candidate-batch.v1", True, True),
        AdapterDefinition("cached_observations", "1.0.0", "acquisition", "orchestration.cached-observation-input.v1", "orchestration.candidate-batch.v1", False, True),
        AdapterDefinition("cached_auxiliary", "1.0.0", "acquisition", "orchestration.cached-auxiliary-input.v1", "orchestration.candidate-batch.v1", False, True),
        AdapterDefinition("inhouse_prepare", "1.0.0", "acquisition", "orchestration.inhouse-preparation-input.v1", "orchestration.candidate-batch.v1", False, False),
        AdapterDefinition("literature_acquisition", "1.0.0", "acquisition", "literature.acquisition-input.v1", "literature.candidate-batch.v1", True, False),
        AdapterDefinition("curation_write", "1.0.0", "curation", "orchestration.candidate-batch.v1", "orchestration.write-record.v1", False, False),
        AdapterDefinition("feedback_planner", "1.0.0", "feedback", "orchestration.feedback-plan-input.v1", "orchestration.feedback-plan.v1", False, True),
        AdapterDefinition("chemotype_inference", "1.0.0", "inference", "orchestration.evidence-snapshot.v1", "orchestration.inference-result.v1", False, True),
        AdapterDefinition("homology_inference", "1.0.0", "inference", "orchestration.evidence-snapshot.v1", "orchestration.inference-result.v1", False, True),
        AdapterDefinition("promiscuity_inference", "1.0.0", "inference", "orchestration.evidence-snapshot.v1", "orchestration.inference-result.v1", False, True),
        AdapterDefinition("triage_assessor", "1.0.0", "assessment", "orchestration.final-assessment-input.v1", "orchestration.assessment-artifacts.v1", False, False),
    )
}


def _object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise RegistryError(f"duplicate JSON/YAML key: {key!r}")
        result[key] = value
    return result


def _constant(value: str) -> None:
    raise RegistryError(f"non-finite registry number is forbidden: {value}")


def _exact_keys(document: Mapping[str, object], expected: set[str], context: str) -> None:
    if set(document) != expected:
        missing = sorted(expected - set(document))
        unknown = sorted(set(document) - expected)
        raise RegistryError(f"{context}: missing={missing}, unknown={unknown}")


def validate_worker_cap(worker_cap: int) -> int:
    if isinstance(worker_cap, bool) or not isinstance(worker_cap, int) or not 1 <= worker_cap <= 4:
        raise RegistryError("worker cap must be an integer from 1 through 4")
    return worker_cap


class ToolRegistry:
    """Validated declarations bound to statically registered native adapters."""

    def __init__(self, document: Mapping[str, object], *, worker_cap: int = 1) -> None:
        self.worker_cap = validate_worker_cap(worker_cap)
        _exact_keys(document, {"schema_version", "registry_version", "tools"}, "tool registry")
        if document["schema_version"] != 1:
            raise RegistryError("unsupported tool registry schema_version")
        if not isinstance(document["registry_version"], str) or not document["registry_version"].strip():
            raise RegistryError("registry_version must be non-empty")
        if not isinstance(document["tools"], list) or not document["tools"]:
            raise RegistryError("tool registry requires a non-empty tools array")
        self.registry_version = document["registry_version"]
        self._document = json.loads(canonical_json(document))
        # Optional literature registration must not change the established
        # canonical DAG's run/resume identity when that scope is absent.
        canonical_document = {
            **self._document,
            "tools": [tool for tool in self._document["tools"] if tool["name"] != "literature-acquisition"],
        }
        self._fingerprint = fingerprint(canonical_document)
        self._literature_fingerprint = fingerprint(self._document)
        self._tools: dict[str, Tool] = {}
        expected = {"name", "adapter", "adapter_version", "phase", "input_schema", "output_schema", "egress", "parallel_safe"}
        for index, raw in enumerate(document["tools"]):
            if not isinstance(raw, Mapping):
                raise RegistryError(f"tool {index} must be an object")
            _exact_keys(raw, expected, f"tool {index}")
            name = raw["name"]
            adapter = raw["adapter"]
            if not isinstance(name, str) or not name or name in self._tools:
                raise RegistryError(f"tool {index}: name must be non-empty and unique")
            if not isinstance(adapter, str) or adapter not in _STATIC_ADAPTERS:
                raise RegistryError(f"tool {name!r}: arbitrary/undeclared adapter import refused")
            static = _STATIC_ADAPTERS[adapter]
            declared = AdapterDefinition(adapter=adapter, **{key: raw[key] for key in expected - {"name", "adapter"}})  # type: ignore[arg-type]
            if declared != static:
                raise RegistryError(
                    f"tool {name!r}: adapter version/phase/schema/egress/isolation drift"
                )
            if declared.phase not in PHASES:
                raise RegistryError(f"tool {name!r}: unknown phase")
            self._tools[name] = Tool(name=name, definition=declared)

    @classmethod
    def load(cls, path: str | Path = DEFAULT_REGISTRY_PATH, *, worker_cap: int = 1) -> "ToolRegistry":
        validate_worker_cap(worker_cap)
        try:
            text = Path(path).read_text(encoding="utf-8")
            document = json.loads(text, object_pairs_hook=_object, parse_constant=_constant)
        except (OSError, json.JSONDecodeError) as exc:
            raise RegistryError(f"cannot load strict JSON-subset YAML registry: {exc}") from exc
        if not isinstance(document, Mapping):
            raise RegistryError("tool registry root must be an object")
        return cls(document, worker_cap=worker_cap)

    @property
    def fingerprint(self) -> str:
        return self._fingerprint

    def fingerprint_for(self, scope: str | None = None) -> str:
        if scope is None:
            return self._fingerprint
        if scope == "literature-acquisition":
            self.resolve(scope, phase="acquisition")
            return self._literature_fingerprint
        raise RegistryError(f"unknown explicit tool-scope fingerprint {scope!r}")

    @property
    def tools(self) -> tuple[Tool, ...]:
        return tuple(self._tools[name] for name in sorted(self._tools))

    def resolve(self, name: str, *, phase: str, adapter_version: str | None = None) -> Tool:
        tool = self._tools.get(name)
        if tool is None:
            raise RegistryError(f"undeclared tool refused before execution: {name!r}")
        if tool.definition.phase != phase:
            raise RegistryError(
                f"tool {name!r} declared for {tool.definition.phase!r}, not {phase!r}"
            )
        expected_version = adapter_version or tool.adapter_version
        if expected_version != tool.adapter_version:
            raise RegistryError(
                f"tool {name!r} adapter version drift: {expected_version!r} != {tool.adapter_version!r}"
            )
        return tool

    def require_parallel(self, name: str, *, phase: str) -> Tool:
        tool = self.resolve(name, phase=phase)
        if self.worker_cap > 1 and not tool.definition.parallel_safe:
            raise RegistryError(f"tool {name!r} has no proven isolated parallel adapter")
        return tool


__all__ = [
    "AdapterDefinition", "DEFAULT_REGISTRY_PATH", "PHASES", "Tool", "ToolRegistry",
    "validate_worker_cap",
]
