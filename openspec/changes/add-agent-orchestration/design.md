## Context

See `proposal.md` — Why. The current default triage runner performs a fresh offline store replay and then
assessment, but structure, bioactivity, chemotype, homology and recurrence expose different levels of
composition. Some high-level entry points both acquire/curate and write; others require versioned inputs
in addition to the ledger. There is no global phase barrier, run manifest, checkpoint or tool registry.
The ledger already provides atomic batch append, current-versus-history queries and single-row
supersession.

The implementation must preserve those APIs and the eight-hit report while adding stronger invocation
boundaries. In particular:

- Existing acquisition scopes are not interchangeable. PDB targeting selects entry IDs; bioactivity
  targeting selects whole accessions. Their compilers can replace stores or delete stale shards, so a
  scoped refresh cannot write directly into a canonical store.
- Chemotype matching has useful pure matching stages but its high-level pipeline also replays stores.
  Homology has pure transfer and explicit ledger-writing stages; recurrence is a pure calculation over
  validated observations. Their required libraries, coordinates, observations and query structures are
  immutable run inputs, not messages from another inference worker.
- The assessor is read-only but currently loads several committed paths by default and supports the
  disclosed eight-hit fixture rather than an arbitrary query universe.
- MCP discovery returned no resources and the advertised `customize` skill and host SDK are unavailable.
  No host call will be invented. `langdmta-lab` contributes supervisor/child and tracing patterns; `SABLE`
  contributes declarative tools, durable runs and checkpoints. No runtime source is vendored. A linear
  phase DAG with explicit loop drivers is sufficient, so maize is not introduced.

## Goals / Non-Goals

**Goals:**

- Enforce authority through the tool interfaces workers receive, not through naming conventions.
- Make parallel scheduling and phase barriers observable and testable while keeping output independent of
  worker count.
- Separate evidence publication from candidate generation and from inference calculation.
- Make feedback, conflict decisions and resume behavior deterministic, typed and replay safe.
- Keep all runtime state local by default and make manifests useful even for refused, empty and failed
  children.

**Non-Goals:**

- Generalizing the current eight-hit assessor, changing its source universe, adding PubChem/BindingDB or
  homology to tiering, or revising any scientific score/threshold.
- Deriving domain groups from transfer distances, adding a graph framework, or implementing a live MCP or
  LangFuse deployment.
- Replacing established source clients, curation, citation gates or egress controls.
- Cross-database transactional guarantees that SQLite files and JSON/JSONL stores cannot provide. Instead,
  an interrupted multi-store phase remains explicitly incomplete.
- Automatic source/recency/assay winners, numerical recalibration, or cross-assay supersession.

## Decisions

### 1. Use a native supervisor with capability adapters and authority-scoped tools

Add `bromodomain_triage.orchestration` with small modules for typed models, tool registry, acquisition
adapters, snapshots, inference workers, conflicts, persistence/tracing and the supervisor. The supervisor
is the only component that advances phases. A registry entry resolves to a statically registered Python
adapter; configuration cannot import arbitrary code.

Acquisition tools receive only source clients/configuration and their own staging directory. Their result
is a `CandidateBatch` containing candidates, source/scope identity, retrieval provenance/licences,
coverage state and content fingerprint. They receive no `Ledger`, registry writer or canonical output
path. A guard façade exists for adapter tests and legacy adaptation: `append` and `supersede` raise an
authorization error before touching storage, and the coordinator still receives the candidate envelope.
The coordinator alone opens write-capable ledgers/registries and serializes writes.

Use `ThreadPoolExecutor` with an explicit limit from 1 through 4. Each worker gets independent temporary
stores, molecules and client sessions; no SQLite connection or mutable RDKit object crosses workers.
Only adapters reviewed for this isolation are registered for parallel use. A refusal is surfaced rather
than silently falling back to serial execution.

Expose candidate-only seams rather than wrapping high-level mixed-purpose pipelines:

- Structure uses `mine_entry`; its existing separate ledger writer remains coordinator-only.
- In-house ingest factors its existing pure batch/row preparation from `ingest_screen`; the legacy entry
  point delegates to the same preparation plus existing curation/write behavior.
- Bioactivity factors retrieval and record construction from its ledger session/writer. The existing
  `mine_bioactivity_dbs` behavior remains available through the legacy wrapper; `write_ledger=False` is
  not treated as candidate generation because its store semantics differ.
- Cached stores, validated observations, exact lookup and availability records become typed cached
  acquisition inputs, not fabricated live calls. Live ZINC/PDB/other services remain optional behind their
  existing guards and truthful unavailable states.

The coordinator invokes existing validation, chemistry/target curation and ledger writers. It also stages
store publication. Each write outcome includes appended, already-present, superseded and skipped counts
plus stable row identities; a zero-row result is not silently called complete empty.

**Alternatives:** Wrapping the current full pipelines would be smaller but would give acquisition workers
ledger authority and create ordering races. Full external MCP agents would match deployment topology more
literally but cannot be tested or run with the resources available here.

### 2. Materialize read-only snapshots and isolate every inference output

After the acquisition/curation barrier, create a private SQLite snapshot using SQLite backup, close the
write side, and record a digest over canonical current-row content. Each inference worker opens its own
read-only handle through a narrow query façade implementing only the reads its existing algorithm needs;
append/supersede operations fail. The parent never writes this snapshot.

`EvidenceSnapshot` binds that row digest to hashed immutable inputs: target seed and curated group map,
query scope, motif library and census, match/binder stores, observation/availability records, coordinate
and alignment/projection inputs, and acquisition coverage. These are declared pre-existing or
post-acquisition inputs. The design does not claim those files are inter-agent prose; all new
compound–target assertions produced by an inference worker return as typed rows/records for coordinated
ledger publication.

Each worker receives a distinct staging directory and an input manifest containing only the common
snapshot and its declared inputs. Same-pass output paths are absent from that manifest. Homology and
recurrence use their pure inference seams; chemotype uses lower-level binder-set/matching functions with
replay and publication removed from the worker call. Workers return snapshot-ID-bound result envelopes.
The supervisor rejects a missing or wrong snapshot ID and waits for all three terminal outcomes before
publishing accepted inferred rows/artifacts.

Only after publication does the supervisor create a new final snapshot and invoke the assessor with
explicit artifact paths. The assessor performs no writes to the ledger and starts with no live worker or
writer. Existing post-render citation and derived-record gates remain mandatory.

**Alternative:** Letting inference workers append directly to a shared ledger would allow a fast worker to
alter another worker's evidence view. A fresh snapshot per worker would hide the race but violate the
single-pass contract.

### 3. Represent loops as explicit drivers around the linear phase DAG

`RunSpec` requires a name/version, exact target/query scope, registry version, conflict policy, curated
`DomainGroupMap`, immutable input references, live-egress permissions and two non-negative integers:
`requery_cap` and `inference_rerun_cap`. Both default to 2 only when using the supplied canonical config;
programmatic construction requires explicit values. Initial acquisition/inference use iteration 0 for
neither counter.

A feedback detector combines chemotype support with acquisition coverage. A gap requires support in one
curated group and `completed_empty` coverage in another, with complete and unambiguous target mappings.
`tested_inactive`, `inconclusive`, `unmapped`, `unsupported`, `unavailable`, `failed`, `incomplete`,
`cached_without_coverage_proof`, and no matching rows are separate non-triggering states. Missing curated
groups produce `unmapped`, never a similarity-derived cluster. Canonical offline configuration contains
no implicit group assignment and therefore cannot invent a re-query; synthetic public fixtures exercise
eligible gaps.

A deterministic router maps an eligible gap to a supported source/target scope. Requests are sorted and
fingerprinted over chemotype and motif-library versions, support row content keys, source, group and
exact target scope; iteration number is deliberately excluded from the deduplication key. Requests never
encode arbitrary external similarity searches. Existing confidential-structure and public-sequence
checks still run before transport.

Each actually issued distinct re-query increments the re-query counter before transport, including failed
and empty attempts. A newly committed or corrected acquisition row/artifact increments the inference rerun
counter only when the resulting rerun starts; skips and inference's own output do not retrigger it. Check
`used >= cap` immediately before an operation. If another eligible operation remains, record its safe
request summary and `cap_reached`, stop the run and do not call the assessor.

Targeted workers write isolated stores. The coordinator merges unaffected prior shards, revalidates all
requested anchors, compiles the complete store and only then publishes. An A-then-B test must retain A's
rows, B's rows, all prior citations and source anchors.

**Alternative:** A cyclic workflow engine could represent these edges directly, but would add a runtime
without changing the explicit accounting, staging and fail-closed rules that are the difficult parts.

### 4. Implement the exact-key policy as a separate curator/conflict service

`ExactExperimentalKey` contains compound ID, target domain ID, exact target sequence, evidence type,
assay method, assay observable and canonical units. Any available curated experimental-context
fingerprint must also match. Missing or contradictory context blocks automatic resolution. Values with
compatible qualitative outcomes are not deemed conflicting merely because independent numerical
measurements differ; repeated versions of one provenance record with contradictory factual content fail
validation. A curator can always submit a reviewed exact-key decision explicitly.

The default policy identifier is `manual_review_with_corrections.v1`:

- A `Correction` must carry the predecessor ledger ID and expected five-field citation key, replacement
  row, same-observation/source identity, correction rationale and correction provenance. The coordinator
  checks the exact key and current content before applying it.
- Independent contradictory outcomes remain `manual_review_required`; source and timestamp do not rank
  them. `ConflictRecord` stores the exact key, participant stable keys and unresolved reason.
- `CuratorDecision` names the winning assertion, all participating rows, curator identity, timestamp,
  rationale and policy version. The service rechecks current state and exact-key compatibility when the
  decision is applied. `manual_review_only.v1` uses the same decision path for corrections.

For a correction of one current row, use existing `Ledger.supersede`. For conflicts in which two or more
participants are already current, add an additive `Ledger.supersede_many(row_ids, winner_row)` primitive.
It validates every participant in one `BEGIN IMMEDIATE` transaction, appends one decision-run winner and
points all replaced rows at it. Thus the selected assertion's prior representation is also folded into
the canonical winner rather than leaving duplicate current rows. Every original record remains in full
history, and the manifest distinguishes the semantic winner/losers from this mechanical consolidation.
Orchestration never passes `allow_key_change=True`.

Writers that reconcile replay only against current structural or observed-binding rows must additionally
check superseded history and deterministic content so a corrected key cannot resurrect a stale candidate.
Existing bioactivity/homology full-history behavior is reused. Replaying a decision is a no-op when its
fingerprint and supersession lineage already match; a partial or different lineage fails for inspection.

**Alternatives:** Automatic source, recency or assay precedence was rejected by the user. Linking losers
to an already-existing winner without inserting a decision row would require weaker provenance and a new
audit mutation; repeated single-row `supersede` calls cannot represent a multi-current-row decision
without duplicates.

### 5. Use versioned JSON documents and JSONL traces with atomic publication

Define versioned dataclasses for `RunSpec`, `CandidateBatch`, `EvidenceSnapshot`, `RequeryRequest`,
`CoverageRecord`, `ConflictRecord`, `CuratorDecision`, `WriteRecord`, `TraceEvent`, `Checkpoint` and
`RunManifest`. Canonical JSON uses sorted keys and SHA-256 fingerprints. Every input/output document
validates its schema version and required keys; unknown states fail instead of becoming empty data.

The default run root is `.work/orchestration/<run-id>/`, already excluded from version control. It holds
private databases, staged stores, `checkpoint.json`, `manifest.json`, `events.jsonl` and local evaluation
results. Documents are written to a same-directory temporary file, fsynced and atomically replaced. JSONL
trace writes are serialized by the supervisor. A run creates a pending manifest before tool execution and
updates it on success and all handled failures. An unhandled crash can therefore leave only a resumable,
explicitly unfinished manifest, never a false completed run.

A checkpoint records completed phase, run/registry/input fingerprints, worker results, both counters,
issued request keys, ledger write IDs and five-field content keys, artifact hashes, conflict decisions
and trace position. Resume verifies all persisted digests against the current run databases/files before
opening a new writer or client. Child IDs derive from parent run ID, registered tool, phase and attempt,
with a collision check; legacy second-resolution bioactivity run IDs are not used for child identity.

Trace event IDs derive from parent, phase, registered tool and logical attempt, not completion order.
Each event carries parent/child span IDs, phase, start/end timing, status and safe input/output/refusal
hashes. The local evaluation document checks ordering, snapshot identity, cap accounting and manifest
coverage. Its shape provides the future LangFuse export boundary, but there is no SDK/network dependency
or claim of a submitted trace.

`config/tools.yml` is a JSON-subset YAML 1.2 document parsed with the standard library, avoiding a YAML
runtime dependency. It declares schema/registry versions and each stable tool name, adapter version,
phase, input/output schema and egress capability. The supervisor compares these declarations with the
static adapters before starting a run.

### 6. Publication is journaled, not falsely transactional across stores

Within one ledger, append/supersede remains atomic. Across ledger, chemistry registry and JSON stores,
use a phase journal with `prepared`, `ledger_committed`, `artifacts_pending`, `verified`, and
`phase_committed` states. Publication order is curated ledger write, immutable artifact write, hash and
citation verification, then checkpoint commit. A failure after ledger append does not delete evidence;
it leaves the run incomplete and forbids inference/assessment until resume reconciles the exact recorded
write IDs and artifacts. Legacy uncoordinated entry points retain their existing guarantees.

Assessor outputs are staged and atomically replaced only after their existing render gate passes. The
canonical offline orchestrator entry point is additive; `run_triage_report` remains as a compatibility
path. A deterministic acceptance run compares the resulting CSV/dossier and scientific content against
the committed artifacts. Manifest `logical_fingerprint` excludes wall-clock timing, performance data and
environment-local database UUIDs but includes target/tool versions, stable content keys, requests,
conflicts and outcomes; concurrency tests compare this fingerprint, scientific artifacts and row content,
not physical scheduling traces.

## Risks / Trade-offs

- [Existing mixed-purpose miners require delicate extraction] → Keep legacy wrappers, share the extracted
  pure stages, and use behavior-equivalence tests before registering the new adapters.
- [SQLite and artifact stores can commit at different times] → Journaled incomplete states, exact write/hash
  reconciliation and an assessor barrier; never roll back append-only history.
- [Threads can conceal unsafe shared clients or RDKit objects] → Per-worker instances, deterministic test
  barriers and no shared handles; refuse any adapter whose isolation contract is unproven.
- [Current target-group mappings are absent] → Treat canonical groups as explicitly unmapped and exercise
  support gaps only with curated synthetic public mappings; do not manufacture clusters or live requests.
- [A generalized support-gap router could expose confidential chemotypes] → Route only to declared public
  target/source acquisition scopes and retain whole-batch egress guards before transport.
- [Full-history reconciliation may expose stale replay bugs] → Add correction/replay tests to structural
  and observed-binding writers before enabling iterative acquisition.
- [Run roots can contain local private databases] → Keep them under ignored `.work`, copy only validated
  public artifacts explicitly, and recursively reject confidential payload keys in manifests/traces.
- [A hard kill can interrupt manifest finalization] → Start with a pending manifest, checkpoint each
  boundary and require validated resume; do not claim every unhandled crash has a terminal manifest.
- [Explicit final artifact paths increase assessor setup code] → Centralize path binding in the final
  snapshot so callers cannot accidentally drift back to mutable global defaults.

## Migration Plan

1. Add typed contracts, registry and read-only/guard façades with unit tests; do not change existing calls.
2. Extract candidate-only acquisition and pure inference stages, retain wrappers, and prove adapter/legacy
  equivalence plus full-history correction behavior.
3. Add supervisor phases, durable run state and manifests, then feedback and conflict drivers in isolated
  temporary roots with synthetic service doubles.
4. Bind the final snapshot to the existing assessor, run the canonical eight-hit orchestration twice at
  worker counts 1 and 4, and compare legacy artifacts and logical runs before documenting the new command.
5. Roll back by selecting the unchanged legacy entry point and removing the new config entry. Any already
  appended evidence remains valid append-only history; an interrupted orchestrated run stays marked
  incomplete and cannot publish assessment. No ledger schema or committed scientific artifact migration
  is required.
