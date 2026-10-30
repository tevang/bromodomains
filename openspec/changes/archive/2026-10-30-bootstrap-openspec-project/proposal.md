# Change: bootstrap-openspec-project

## Why

The bromodomain fragment-evidence workflow has no repository tooling yet. Every later change
needs an OpenSpec root with recorded project conventions, a named capability list to land deltas
in, and a minimal Python 3.12 project skeleton so that offline checks and CI have meaning from
the first capability change onward.

## What Changes

- Initialize OpenSpec (`openspec init`, schema `spec-driven`, OpenCode skills installed).
- Record project conventions (Python 3.12 + RDKit substrate, append-only evidence ledger,
  UniProt+domain-boundary target identity, measurement/inference separation,
  `allow_external_egress` default-deny, per-source data licences) in `openspec/project.md`.
- Record the 13-capability list in `openspec/project.md`. NOTE (adaptation of the original
  prompt): OpenSpec 1.11.0 rejects spec files with zero requirements (`Spec must have at least
  one requirement`), so "empty specs" are realized as *absent* spec files; each capability's main
  spec is materialized by its own change's `## ADDED Requirements` delta, as the spec-driven
  template intends. `openspec validate --specs --strict --no-interactive` passes (no items).
- Add project scaffolding: `pyproject.toml` (uv, Python 3.12, rdkit, pytest), smoke test,
  GitHub Actions CI running the offline check, `AGENTS.md`.
- No capability is implemented in this change (infra/tooling only).

## Capabilities

### New Capabilities

None — infrastructure/tooling change. See `.openspec.yaml` (`skip_specs: true`).

### Modified Capabilities

None.

## Impact

- New files: `pyproject.toml`, `.python-version`, `src/bromodomain_triage/__init__.py`,
  `tests/test_smoke.py`, `.github/workflows/ci.yml`, `AGENTS.md`, `uv.lock`.
- Offline check command (referenced by AGENTS.md and the multi-model run-state):
  `uv run pytest -q -m "not online"`.
