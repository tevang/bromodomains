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

## Public bromodomain synthesis reactions

The [synthesis reaction collection](public_chemical_reaction_data/synthesis-reaction-mining/README.md)
contains 5,823 distinct source reactions across 16,762 routes. The [dataset release](https://github.com/tevang/bromodomains/releases/tag/synthesis-reactions-2026-12-20)
provides the complete records and an offline catalog for reviewing reactants, intermediate structures,
final products and evidence quality. The collection contains overall synthesis steps. Preparing AFM
training or evaluation data requires validated elementary steps and a training-overlap check.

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

## Offline 5R4Z holdout validation

The validation harness replays the **canonical** acquisition, curation, chemotype/homology/
promiscuity inference, assessment, rendering, and citation-resolution workflow twice. The first run
reproduces the eight-hit baseline. The second starts from consistent private SQLite backups and
withholds exactly the current `5R4Z/GWA/A` structural-pose row for Plate 4 B5, together with only
its retained/contacting source record, motif justification, and exact-lookup entry. Independent
motif evidence and the four non-bromodomain context observations remain available. No committed
ledger, lookup, motif/census input, calibration record, CSV, or dossier is edited, and the production
ledger remains append-only.

Run it with two new, unique directories (neither path may already exist):

```bash
uv run bromodomain-triage-validate \
  --run-root .work/validation-run \
  --output-root .work/validation-result
```

`--regression-fixture` optionally selects another schema-valid eight-hit fixture. The installed
command fixes execution at two workers, zero external-feedback requeries, zero inference reruns,
and `allow_external_egress=False`. It performs no live acquisition. Exit status 0 means every
validation gate passed; 1 means a completed result contains a failing scientific-regression,
negative-control, holdout-execution, or integrity gate; 2 means infrastructure failed before a
truthful result could be composed.

The output directory contains:

- `result.json`, the strict schema-versioned result with execution lineage, per-conclusion outcomes,
  calibration availability, regression/control decisions, independent gates, and SHA-256 bindings;
- `summary.md` plus `summary.sha256`, the human-readable summary and its checksum (the summary also
  binds the exact result JSON SHA-256);
- `baseline/`, `holdout/`, and `ablation/` lineages and byte-preserved reports, plus the exact
  `ablation/matches.jsonl` chemotype evidence examined by the baseline-final-snapshot ablation;
- `holdout/conclusions.json`, with distinct exact-subject and analogue/context evidence routes and
  the observed Plate 4 B5 ATAD2 (`Q6PL18:980-1094`) outcome;
- `calibration/calibration.json`, `regression/regression.json`, the exact evaluated regression
  fixture, and `negative_controls/negative_controls.json`.

A successful holdout may yield **either** `survives_via_other_evidence` or
`not_reached_without_held_out_row`; neither scientific direction is predetermined or preferred.
Single-record retrieval, multiroute/threshold-dependent loss, and newly appearing holdout routes
remain distinguishable. An inference, rendering, citation, or leakage failure instead yields
`not_assessable_execution_failure` and fails the execution gate—it is never reported as scientific
non-survival. Artifact deletion, stage invalidation, or hash/section tampering fails closed.

The committed Candida calibration state is currently `awaiting_paired_screen`. With no real paired
Candida albicans/Candida auris definitive observations, measured agreement and numeric comparisons
remain unavailable/null; transfer similarity is not substituted for agreement and no synthetic
observations are created. This state alone does not fail an otherwise valid regression run.

All eight real baseline ranks and tiers are pinned in
[`data/validation/eight_hit_tiers.json`](data/validation/eight_hit_tiers.json). Any approved drift
must add a structured reason whose hit, fixture rule/input versions, and complete old/new rank/tier
exactly match the observed transition. Missing, empty, stale, duplicate, or inapplicable reasons
fail validation. Holdout drift is reported separately and cannot redefine the baseline pins. The
same real baseline also checks B8/F6 tier-D negative controls, F8's five recurrence citations and
promiscuity liability without recurrence-based promotion, independent ChEMBL qualification, and
its PDB-only tier-C ablation.

The run root contains private databases, snapshots, and censored derived inputs and is not a public
report bundle. Validation outputs use stable evidence/content identities rather than row UUIDs,
run-local paths, or timestamps, and do not contain query-side structures. Repeated runs on unchanged
inputs have identical normalized scientific comparisons and gate decisions. Only the two explicitly
selected output/run roots are written; the legacy `data/triage/hit_triage_report.*` paths are never
validation destinations.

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
