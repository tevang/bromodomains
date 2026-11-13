# Tasks: add-agent-orchestration

## 1. Typed contracts, registry and authority boundaries

- [x] 1.1 Add the orchestration package and versioned dataclasses/canonical JSON validation for run specs,
  target/query scope, domain-group maps, candidate batches, coverage, snapshots, requests, write records,
  conflicts, decisions, checkpoints, traces and manifests. Test safe deterministic fingerprints, unknown
  schema/status rejection, exact-target identity, non-negative caps, and distinct `completed_empty`,
  inactive, inconclusive, unmapped, unsupported, unavailable, failed and incomplete states.
- [x] 1.2 Add `config/tools.yml` as strict JSON-subset YAML plus the static tool-registry loader. Bind each
  adapter name/version to phase, input/output schema and egress support; test successful resolution and
  pre-execution refusal of undeclared tools, wrong phases, version drift, arbitrary imports and worker
  limits outside 1–4 without adding a YAML dependency.
- [x] 1.3 Implement acquisition write-denied and read-only snapshot façades. Verify an acquisition
  append/supersede attempt raises before any database change while its candidates remain available to
  curation, and verify snapshot reads work through independent handles but all writes fail.
- [x] 1.4 Implement immutable post-acquisition SQLite snapshots and hashed `EvidenceSnapshot` input
  manifests covering ledger content, seed/group map, motif/census, stores, query structures, homology
  inputs and acquisition coverage. Test identical snapshots across workers, tamper detection, missing
  input hashes and exclusion of same-pass output paths.

## 2. Candidate acquisition and curated publication adapters

- [x] 2.1 Extract the existing pure in-house batch/row preparation from `ingest_screen` into a
  candidate-only seam while retaining the legacy entry point as preparation plus curation/write. Prove
  equivalent validated rows/run IDs and confidential handling, atomic invalid-batch rejection, and no
  ledger argument or write path in candidate generation.
- [x] 2.2 Register a parallel-safe structure candidate adapter around `mine_entry` and a coordinator-only
  existing structural writer. Test per-worker staging, existing mining fingerprints/resume, healthy and
  failed entry statuses, curation-before-append, non-ledgerable candidates, anchors and unchanged legacy
  miner/writer behavior.
- [x] 2.3 Factor bioactivity retrieval/record construction from ledger sessions without using
  `write_ledger=False` as an acquisition substitute. Preserve `mine_bioactivity_dbs` through its legacy
  wrapper and verify equivalent curated source records, cross-shard disambiguation, rule fingerprints,
  pacing/resume, source anchors and coordinator-only ledger mutation for ChEMBL/PubChem/BindingDB.
- [x] 2.4 Add typed cached acquisition adapters for committed structure/bioactivity stores, observations,
  exact lookup and availability records, with retrieval provenance/licences and explicit coverage proof.
  Verify the canonical offline phase invokes no transport, cache absence is not `completed_empty`, and the
  three current ZINC vectors retain unavailable/null-count semantics.
- [x] 2.5 Implement the curation/write coordinator and cross-store phase journal (`prepared` through
  `phase_committed`). Test serialized writes, accepted/zero/skipped/superseded counts, no inference before
  all worker/publication outcomes are terminal, and an injected artifact failure after append that leaves
  an unassessed incomplete run rather than deleting history or claiming phase commit.

## 3. Parallel inference and final assessment

- [x] 3.1 Implement the native supervisor/phase scheduler with at most four parallel workers and isolated
  per-worker clients, molecules and stores. Use blocking test doubles to prove acquisition and inference
  actually overlap, invalid/undeclared calls fail before start, and no adapter silently falls back to
  serial execution.
- [x] 3.2 Add chemotype, homology and promiscuity inference adapters using their pure lower-level seams and
  snapshot-bound staged outputs. Prove all receive one common snapshot, no same-pass result is readable
  by another worker, wrong/missing snapshot IDs are rejected, chemotype has no replay/write side effects,
  and measures versus homology inferences remain distinct.
- [x] 3.3 Publish accepted inference rows and derived artifacts only after the complete inference barrier,
  including coordinator-only homology rows and validated chemotype/recurrence documents. Test partial
  worker failure, failed artifact verification, unique fresh-ledger citations, unchanged seeded analogue
  evidence and no self-triggered inference rerun from inference's own output.
- [x] 3.4 Bind final snapshot artifact paths explicitly into the existing assessor and run it last and
  alone through an additive orchestrated entry point. Test that an active/failed/cap-terminated worker
  prevents assessment, assessor ledger writes are refused, existing render/citation/derived-record gates
  remain active, staged outputs publish atomically, and `run_triage_report` compatibility is unchanged.

## 4. Curated feedback loops and conflict arbitration

- [x] 4.1 Implement versioned curated domain-group validation and deterministic support-gap detection and
  routing. Test an A-supported/B-completed-empty gap, duplicate requests, missing/ambiguous maps, absent
  coverage, unavailable/failed/incomplete/unsupported results, tested inactive and inconclusive records;
  only the eligible public target/source gap may route, never a distance-derived cluster or arbitrary
  structure query.
- [x] 4.2 Implement independent global re-query and inference-rerun counters with explicit caps, stable
  request fingerprints excluding iteration, and pre-issue cap checks. Test the normative cap-2 refusal of
  a distinct third re-query, no transport/write after refusal, failed and empty issued attempts consuming
  one, unissued duplicates consuming zero, initial inference consuming zero, independent rerun capacity,
  terminal `cap_reached` assessment suppression and checkpoint counter retention.
- [x] 4.3 Implement isolated targeted acquisition/store merge and complete-store compilation. Run public
  synthetic scope A followed by scope B and verify A and B rows/shards, unaffected citations, structure
  5R4Z and applicable source anchors all survive, stale fingerprints still fail, and a failed scoped run
  cannot replace the prior canonical/staged store.
- [x] 4.4 Implement `ExactExperimentalKey`, `manual_review_with_corrections.v1` and
  `manual_review_only.v1`, correction records, unresolved conflicts and curator decisions. Test same-key
  independent active/inactive outcomes retain both pending review, authorised decisions identify winner/
  losers/rationale, missing context fails closed, numeric agreement/outcome distinctions remain valid,
  measurements never arbitrate against inferences, NMR versus ITC and all cross-key requests are refused,
  and no source/recency hierarchy is introduced.
- [x] 4.5 Add additive batch-atomic `Ledger.supersede_many` and route existing single-row supersession
  through shared checks. Test all-or-nothing validation, concurrent/stale-id refusal, one current winner,
  preserved `superseded_by` history and decision run metadata, idempotent decision replay, and no
  `allow_key_change=True` path from orchestration.
- [x] 4.6 Extend structural-pose and observed-binding replay reconciliation to validated full history
  while reusing bioactivity/homology safeguards. Test same-observation correction followed by replay,
  changed superseded provenance/key, contradictory existing content, and repeated correction decisions;
  stale rows must never resurrect or duplicate and every recurrence/pose claim must resolve to the
  intended current or historical row.

## 5. Manifests, traces and validated resume

- [x] 5.1 Implement pending-at-start and atomically updated run manifests with target/query scope,
  parent/child lineage, all tool/agent versions, motif/census and input/artifact hashes, licences,
  worker/cap configuration and consumption, coverage/refusals, conflict decisions and terminal status.
  Test successful, handled-failed and cap-reached runs, including empty, failed and zero-row children.
- [x] 5.2 Record every appended/inferred/correction-winner row with local ID, five-field stable content
  key, child agent/run, operation and supersession lineage. Resolve every listed content key against the
  final ledger/history as appropriate, reject missing or duplicate writes, and verify a ledger append
  without verified required artifacts cannot produce a committed-phase manifest.
- [x] 5.3 Add structured JSONL trace events and offline evaluation for parent/phase/attempt ordering,
  snapshot IDs, cap accounting, outcomes and safe input/output/refusal fingerprints. Include zero-result
  and refused calls, preserve deterministic logical IDs independent of completion order, and verify that
  external LangFuse export is absent/disabled by default with no SDK call or fabricated submission.
- [x] 5.4 Implement fsync/atomic checkpoints and validated resume with parent lineage and collision-safe
  child IDs. Test resume after ledger commit and after artifact publication without duplicate rows or
  requests, preserved caps/trace position, and stale/missing/tampered run, registry, input, ledger or
  artifact fingerprints failing before a client call or new write.
- [x] 5.5 Add recursive confidential-payload and secret rejection for manifests, traces and publishable
  run artifacts, and compose every live/re-query batch with existing egress guards before its first
  client call. Test unpublished structure/full-ID/connectivity-skeleton and confidential-sequence refusal,
  explicit-public authorization records, no transport on refusal, ignored `.work` run roots, and no raw
  private database or response payload in a manifest.

## 6. Canonical acceptance, documentation and full verification

- [x] 6.1 Add an additive documented orchestration command/API for new and resumed runs, explicit policy,
  group-map, cap, worker and egress configuration, local manifest/trace locations and incomplete-run
  semantics. Document that no MCP/host SDK/LangFuse service is configured and that maize is intentionally
  unnecessary; inspect the delivered docs and verify all online-only tests are marked `online`.
- [x] 6.2 Run canonical offline orchestration at worker counts 1 and 4 against fresh temporary ledgers.
  Verify identical scientific rows and `logical_fingerprint`, exact eight legacy fixture cells/tiers/
  ranks/ordering, unchanged analogue/experiment/scope/promiscuity/alert/availability behavior and CSV/
  dossier bytes, complete manifests for every phase/write, unique citations, and no new PubChem/BindingDB/
  homology tier contribution or fabricated external result.
- [x] 6.3 Run focused orchestration tests, then `uv run pytest -q -m "not online"`,
  `openspec validate add-agent-orchestration --strict --no-interactive`,
  `openspec validate --all --strict --no-interactive`, and `git diff --check`. Audit all changed legacy
  tests for spec-mandated expectation changes only, verify clean deterministic regeneration and leave a
  precise changed-file/test-total report; do not mark acceptance complete while failures or independent
  review findings remain open.
