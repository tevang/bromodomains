# Tasks

## 1. OpenSpec bootstrap

- [x] 1.1 Run `openspec init` (schema spec-driven, OpenCode tool integration)
- [x] 1.2 Write `openspec/project.md` with project conventions
- [x] 1.3 Record the 13-capability list in `openspec/project.md` (see proposal adaptation note:
      empty specs are absent spec files, validated strict)

## 2. Project scaffolding

- [x] 2.1 Create `pyproject.toml` (uv, Python >=3.12, rdkit + pytest) and `.python-version`
- [x] 2.2 Create `src/bromodomain_triage/__init__.py` and `tests/test_smoke.py`
- [x] 2.3 Create `.github/workflows/ci.yml` running the offline check
- [x] 2.4 Create `AGENTS.md` documenting layout and check command

## 3. Validation

- [x] 3.1 `openspec validate --specs --strict --no-interactive` passes
- [x] 3.2 `openspec validate bootstrap-openspec-project --strict --no-interactive` passes
- [x] 3.3 `uv run pytest -q -m "not online"` passes
