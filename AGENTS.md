# AGENTS.md

Multi-agent workflow assembling published and in-house evidence about bromodomain ligands to
triage in-house NMR fragment-screening hits. Spec-driven with OpenSpec (schema `spec-driven`).

## Layout

- `README.md` — project overview, scientific invariants and controlled multi-agent delivery workflow.
- `openspec/` — local source of truth: `project.md` (conventions), `specs/<capability>/spec.md`
  (main specs), `changes/<change-id>/` (active proposals), `changes/archive/` (completed).
- `bromodomain_openspec_prompts/` — local build prompts (one OpenSpec change each) plus
  original fixtures; see its README for build order and milestones. `15_execute-synthesis-reaction-mining.md`
  is an *execution* prompt, not a proposal prompt: its change already exists and validates.
- `public_chemical_reaction_data/` — reaction data and the AFM/FlowER format guide. The 10
  hand-exported reaction records under `published_routes/` are legacy output, superseded by
  the `synthesis-reaction-mining` change; do not extend them in place.
- `src/bromodomain_triage/` — implementation (Python 3.12, uv).
- `tests/` — pytest suite. Mark external-service tests `@pytest.mark.online`.
- `.opencode/worktrees/` — local worktrees (git-ignored) used by the multi-model apply workflow.
- `data/triage/fragment_hit_evidence_dossier.csv` — public eight-hit regression fixture.

## Checks

- Offline check (run before every commit, in the worktree): `uv run pytest -q -m "not online"`
- Spec/change validation: `openspec validate --strict --no-interactive` (add a change id or
  `--specs` for scoped runs) in a checkout with the local OpenSpec files.

## Conventions

See `openspec/project.md` (RDKit substrate, append-only evidence ledger as the only inter-agent
channel, UniProt+domain target identity, `allow_external_egress` default-deny for confidential
structures, per-source data licences). Build prompts are applied strictly in the build order in
`bromodomain_openspec_prompts/README.md`; one change at a time, archived before the next starts.

The same conventions are duplicated in the `context:` block of `openspec/config.yaml`, which
OpenSpec shows to an agent working on artifacts. Keep the two in step.

## Executing an existing change

Changes under `openspec/changes/<change-id>/` that already carry a validating `proposal.md`,
`design.md`, `specs/<capability>/spec.md` and `tasks.md` are ready to implement. To execute one:

1. `openspec validate <change-id> --strict --no-interactive` must pass before you start, and
   must still pass at every commit.
2. Work in a branch or worktree off a green `main`; never implement directly on `main`.
3. Implement `tasks.md` in order, in `src/bromodomain_triage/<capability>/`. Tick a box only
   when the verification named in that task actually passes — not when the code merely exists.
4. Every task line states its own verification. Where it says "verify X with a spy", a test
   asserting the call was not made is required; a comment is not.
5. `uv run pytest -q -m "not online"` must pass before every commit. New external-service tests
   carry `@pytest.mark.online`.
6. The delta spec is the contract. If implementation shows a requirement is wrong, amend the
   spec in the same change and re-validate — do not implement around it silently.
7. Do not merge, push or archive. Human approval gates all three, per `README.md`.

### Hard refusals, regardless of convenience

- Never fabricate a reagent, solvent, condition, yield, citation, organism, taxon or model score
  that the source does not report. Absent fields stay explicitly absent.
- Never downgrade an exact-identity match to a similarity, scaffold, substructure or name match
  to raise a record count.
- Never report a refused, unavailable or failed source as an empty result.
- Never pool record types the spec keeps distinct (measurement/inference, reported/generated).
