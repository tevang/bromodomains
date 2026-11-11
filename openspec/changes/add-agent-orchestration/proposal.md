## Why

The assembled capabilities still run through separate, sometimes internally composed pipelines, so the
project cannot prove phase isolation, safe parallel execution, bounded feedback, conflict handling, or a
complete audit trail for one run. Now that acquisition, inference and assessment exist, a supervisor must
coordinate them without creating another evidence channel or changing the established triage science.

## What Changes

- Add a deterministic, checkpointed supervisor that runs candidate-producing acquisition workers in
  parallel, routes every candidate through curation, and permits only the curation/write coordinator to
  publish to the ledger.
- Materialize one versioned evidence snapshot per inference pass. Run homology, chemotype and promiscuity
  workers in parallel from that same snapshot, prohibit reads of one another's in-pass outputs, and invoke
  the existing assessor last and alone.
- Add independently configured and accounted targeted-re-query and inference-rerun loops. Gate re-queries
  on explicit curated domain-group mappings and completed acquisition coverage; deduplicate requests and
  stop before an issued operation would exceed its cap.
- Add an explicit exact-experimental-key conflict policy. Same-observation corrections require an
  identified predecessor, while independent-source disagreements remain visible until a recorded curator
  decision supersedes the loser; no history is deleted.
- Add a declarative tool registry, durable run state and checkpoints, optional tracing export, and a run
  manifest naming target scope, agent/tool versions, motif-library and input versions, iteration caps and
  outcomes, conflict decisions, artifacts, and every ledger row written.
- Reuse the supervisor/MCP and tracing boundaries of `langdmta-lab` and the persistence/tool-registry
  patterns of `SABLE` without requiring unavailable host SDK calls or external services. Keep the default
  run offline and the existing eight-hit evidence, tiers, ranking and report cells unchanged.

## Capabilities

### New Capabilities

- `agent-orchestration`: ledger-mediated phase sequencing, isolated parallel workers, bounded feedback,
  explicit conflict arbitration, checkpoint/resume behavior, tracing and complete run manifests.

### Modified Capabilities

None. Existing scientific evidence and triage requirements remain unchanged; this change governs how the
existing capabilities are invoked and audited.

## Impact

- Add an orchestration package, `config/tools.yml`, run/manifest schemas and focused orchestration tests.
- Adapt acquisition and inference entry points in ingest, structure/bioactivity mining, chemotype,
  homology and promiscuity code to expose staged candidate/snapshot interfaces while retaining their
  existing public behavior.
- Reuse the existing triage assessor and render-time citation validation as the final phase. Add explicit
  run-scoped artifact inputs where global committed-store defaults would permit phase leakage.
- Use only the current Python runtime dependencies for the default implementation; LangFuse/MCP transport
  remains an optional boundary and no live service is required for development, tests or offline replay.
- Add orchestration usage documentation and run artifacts without committing confidential structures,
  query/response payloads, mutable worker databases, or fabricated external-service results.
