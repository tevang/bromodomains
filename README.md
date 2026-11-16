# Bromodomain fragment-evidence triage

A spec-driven, multi-agent workflow for assembling published and in-house evidence about
bromodomain ligands and using it to triage in-house NMR fragment-screening hits.

The project combines a reproducible scientific pipeline with a controlled agentic development
workflow. Scientific agents communicate through an append-only evidence ledger; development agents
implement and independently review exact, validated commits before anything can be merged.

## What the scientific workflow does

The workflow is designed to:

1. **Curate identities and inputs.** Standardise chemical structures once with RDKit, ingest NMR
   fragment-screening results, and identify each protein target by its UniProt accession, domain
   boundaries, and domain sequence.
2. **Assemble evidence.** Record in-house measurements and public bioactivity or structural evidence
   from sources such as ChEMBL, BindingDB, PubChem, and the PDB in one evidence ledger.
3. **Derive separate inference records.** Match acetyl-lysine motifs and recurrent chemotypes,
   transfer pocket evidence between related structures, and assess cross-target/cross-assay
   promiscuity without pooling inference with measurement.
4. **Triage transparently.** Rank fragment hits into evidence tiers and produce a tabular report and
   a citation-backed dossier that preserve the provenance of compound, analogue, and experiment
   claims.
5. **Coordinate capability agents.** The `agent-orchestration` change defines supervised,
   ledger-mediated acquisition and inference workers, publication barriers, bounded feedback,
   deterministic checkpoints, and auditable traces.

The eight-hit acceptance fixture is a scientific regression contract: its cells, tiers, ranks,
citations, analogue claims, experiment claims, and scope ablations must remain stable as capabilities
are added.

## Agent architecture

The central integration rule is simple:

> Agents exchange structured evidence through the append-only ledger, not prose passed between
> agents.

The capability boundaries include target and chemistry curation, in-house screen ingestion,
structure and bioactivity mining, chemotype matching, pocket-homology transfer, promiscuity
assessment, and hit-triage reporting. The orchestration design adds staged parallel workers while
keeping publication under coordinator control.

Important scientific and safety invariants are:

- **Domain-level target identity:** a UniProt accession alone is insufficient; domain boundaries and
  sequence are required.
- **Append-only evidence:** corrections and conflict decisions supersede rows without deleting the
  losing assertions or their provenance.
- **Measurement/inference separation:** observed and inferred records remain distinct throughout
  storage, assessment, and reporting.
- **Exact-key conflict handling:** automatic arbitration never crosses assays, evidence classes,
  targets, or observables. Independent-source disagreements require an authorised curator decision;
  the default policy is `manual_review_with_corrections.v1`.
- **Bounded feedback:** re-query and inference-rerun budgets are independent, and cap termination
  cannot be represented as a completed assessment.
- **Default-deny egress:** confidential structures must not be sent to third-party services. External
  access requires explicit authorisation and is not silently enabled by an agent.
- **Auditable state:** runtime manifests, checkpoints, and traces use stable identities and exclude
  confidential payloads. Missing or ambiguous curated mappings fail closed.
- **Honest unavailable results:** the workflow must not fabricate MCP, host SDK, LangFuse, ZINC, or
  other external-service results.

Source-data licences and attribution requirements are tracked separately from code licensing.

## How the agentic development workflow works

The repository is built through fourteen ordered OpenSpec changes. Each capability is planned,
implemented, reviewed, merged, and archived before the next capability starts.

### Roles

| Role | Responsibility | Write access |
| --- | --- | --- |
| Orchestrator | Controls the workflow, checks gates, records state, and requests human decisions | Does not edit implementation code |
| `einfra-implementer` | Implements the approved OpenSpec tasks and reviewer fixes in an isolated worktree | Sole implementation writer |
| `glm-reviewer` | Independently reviews the exact frozen commit | Read-only |
| `deepseek-reviewer` | Independently reviews the exact frozen commit | Read-only |

The implementing model never approves its own work. GLM and DeepSeek review independently, and the
configured e-INFRA concurrency cap applies to the **total** number of implementation, review, and API
calls—not separately to each role.

### Delivery gates

For each capability change:

1. Create and strictly validate the proposal, design, delta specification, and task list.
2. Verify a green base commit and create an isolated feature worktree and branch.
3. Delegate all implementation to `einfra-implementer`, including focused and full offline tests.
4. Freeze an exact implementation commit and obtain independent GLM and DeepSeek reviews of that
   commit.
5. Remediate every finding and repeat the complete checks and reviews on the new exact head. An
   incomplete review is not an approval.
6. Require zero findings from both reviewers, strict OpenSpec validation, and successful CI for the
   exact pull-request head.
7. Obtain explicit human approval before merging. No agent autonomously merges, pushes, or archives a
   change merely because tests passed.
8. Archive the change, synchronise its specifications, and prove `main` green before starting the
   next prompt.

A pull request that has moved beyond the reviewed commit must be reviewed again. Reviewer comments,
test results, CI runs, merge identity, archive identity, and post-archive checks are recorded in the
local run state for auditability.

## Repository layout

- `openspec/project.md` — scientific conventions and capability inventory.
- `openspec/specs/` — archived, authoritative capability specifications.
- `openspec/changes/` — active proposals, designs, delta specifications, and tasks.
- `openspec/changes/archive/` — completed changes.
- `bromodomain_openspec_prompts/` — the fourteen build prompts, fixtures, and authoritative build
  order.
- `src/bromodomain_triage/` — Python implementation.
- `tests/` — offline and external-service tests; external-service tests carry the `online` marker.
- `.github/workflows/ci.yml` — locked dependency installation, offline pytest, and strict OpenSpec
  validation.

## Development and verification

The project uses **Python 3.12**, **uv**, and RDKit.

```bash
uv sync --locked
uv run pytest -q -m "not online"
openspec validate --all --strict --no-interactive
```

The offline suite is the required pre-merge check. Tests marked `online` call external services and
are deliberately excluded from the default gate:

```bash
uv run pytest -q -m online
```

Online tests are not a substitute for review, and unavailable services must produce explicit skips
or refusals rather than invented evidence.

To validate one active change while working on it:

```bash
openspec validate <change-id> --strict --no-interactive
```

## Scope and reproducibility

The specifications and the eight-hit fixture define expected behavior; a successful run is not just
one that produces a plausible report. It must preserve evidence identity, provenance, citations,
confidentiality, deterministic replay, and legacy scientific outputs. Public database contents and
external-service availability can change, so reproducible offline acceptance uses versioned local
inputs and fixtures rather than unconstrained live lookups.

The optional explicit literature workflow, its pinned external engines, local review queue, and
coordinator-only publication gates are documented in [`docs/literature.md`](docs/literature.md).
It does not change the canonical assessor source universe or run without an explicit literature
scope.

See [`openspec/project.md`](openspec/project.md) for binding project conventions and
[`bromodomain_openspec_prompts/README.md`](bromodomain_openspec_prompts/README.md) for the complete
build order and milestone definitions.
