# AGENTS.md

Multi-agent workflow assembling published and in-house evidence about bromodomain ligands to
triage in-house NMR fragment-screening hits. Spec-driven with OpenSpec (schema `spec-driven`).

## Layout

- `README.md` — project overview, scientific invariants and controlled multi-agent delivery workflow.
- `openspec/` — source of truth: `project.md` (conventions), `specs/<capability>/spec.md`
  (main specs), `changes/<change-id>/` (active proposals), `changes/archive/` (completed).
- `bromodomain_openspec_prompts/` — the 14 build prompts (one OpenSpec change each) plus
  fixtures; see its README for build order and milestones.
- `src/bromodomain_triage/` — implementation (Python 3.12, uv).
- `tests/` — pytest suite. Mark external-service tests `@pytest.mark.online`.
- `.opencode/worktrees/` — local worktrees (git-ignored) used by the multi-model apply workflow.

## Checks

- Offline check (run before every commit, in the worktree): `uv run pytest -q -m "not online"`
- Spec/change validation: `openspec validate --strict --no-interactive` (add a change id or
  `--specs` for scoped runs); CI runs the same.

## Conventions

See `openspec/project.md` (RDKit substrate, append-only evidence ledger as the only inter-agent
channel, UniProt+domain target identity, `allow_external_egress` default-deny for confidential
structures, per-source data licences). Build prompts are applied strictly in the build order in
`bromodomain_openspec_prompts/README.md`; one change at a time, archived before the next starts.
