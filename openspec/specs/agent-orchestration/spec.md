# agent-orchestration Specification

## Purpose
Coordinate the existing evidence capabilities through auditable parallel phases and bounded feedback
without bypassing curation, creating circular inference, losing conflicting history, or changing the
established scientific triage results.

## Requirements

### Requirement: Acquisition is candidate-only and curation gated

The supervisor SHALL run the independently scoped acquisition workers for a phase in parallel, up to an
explicit worker cap no greater than four. Acquisition workers SHALL return candidate records and typed
acquisition status without receiving a ledger-write capability. Every accepted candidate SHALL pass
through the existing target and chemistry curation and validation paths before its first ledger write.
Only the curation/write coordinator SHALL publish accepted evidence, and it SHALL serialize ledger
writes. No inference worker SHALL start until every acquisition worker and its curation, ledger and
versioned-artifact publication outcomes have reached a recorded terminal state.

#### Scenario: No direct ledger write from acquisition

- **GIVEN** an acquisition agent producing candidate records
- **WHEN** it attempts to write to the ledger through its assigned tool interface
- **THEN** the write is refused with no ledger change, the attempt is recorded, and the candidates are
  routed to curation rather than published directly

#### Scenario: Invalid parallel candidate batch is not partially published

- **GIVEN** independently produced acquisition candidates containing at least one invalid record
- **WHEN** the affected candidate batch reaches curation
- **THEN** that batch is rejected or records its established partial-completion outcome explicitly, no
  invalid row is appended, and the inference barrier cannot treat the affected scope as complete

### Requirement: One immutable snapshot isolates a parallel inference pass

For each inference pass the supervisor SHALL materialize one immutable snapshot of current-best ledger
evidence after the acquisition/curation barrier. Homology, chemotype and promiscuity inference workers
SHALL run in parallel against that same snapshot, and their compound–target evidence SHALL come only
from it. Static query structures, motif/census libraries, coordinate/projection inputs and validated
acquisition artifacts required by an existing algorithm SHALL be immutable, hashed run inputs bound to
the snapshot. No inference worker SHALL consume another inference worker's output from the same pass,
and no same-pass inferred row or derived artifact SHALL become visible to another worker before the
inference barrier closes.

#### Scenario: Chemotype grouping cannot become circularly dependent on homology

- **GIVEN** a completed acquisition phase and one current-ledger snapshot
- **WHEN** homology, chemotype and promiscuity inference run in one pass
- **THEN** all three receive the identical snapshot and declared immutable run inputs
- **AND** an attempted read of another inference worker's staged or published same-pass output is refused
- **AND** chemotype output contains no evidence introduced by the same-pass homology result

### Requirement: The assessor runs last and alone

The assessor SHALL start only after the final required inference pass has closed, all accepted inferred
records and derived artifacts needed by that pass have been published, all feedback decisions are
terminal, and no other worker remains active. It SHALL receive an explicit final snapshot and artifact
set, retain existing citation and derived-record validation, and perform no acquisition or ledger write.
A failed, incomplete or cap-terminated run SHALL NOT be represented as having completed assessment.

#### Scenario: An inference worker is still active

- **GIVEN** two finished inference workers and one unfinished inference worker
- **WHEN** the supervisor evaluates the next phase
- **THEN** the assessor is not started and no partial assessment is published

### Requirement: Targeted re-query requires a curated support gap

The supervisor SHALL support a targeted re-query when a versioned chemotype has evidence support in one
explicit curated domain group and a different explicit curated domain group has a completed, empty
acquisition result. Domain-group assignments SHALL come only from a versioned, unambiguous, externally
curated mapping in the run specification; a homology distance or similarity threshold SHALL NOT create
a group implicitly. Each request SHALL retain its chemotype/motif-library version, support evidence
identifiers, source and target/group scope, reason, deduplication key and iteration, and SHALL route to
an existing supported acquisition scope rather than an arbitrary external query.

`Completed empty` SHALL remain distinct from tested inactive, inconclusive measurement, unmapped target,
unsupported source, unavailable service, failed query and incomplete response. Only completed empty
coverage qualifies as `no data` for this trigger; absent ledger rows alone SHALL NOT establish it.
Equivalent requests SHALL be deduplicated across iterations, and targeted acquisition SHALL merge with
unaffected prior shards and evidence instead of replacing them with a partial corpus.

#### Scenario: Supported group and proven coverage gap

- **GIVEN** a versioned chemotype supported in curated domain group A and a completed empty acquisition
  result for a supported source in curated domain group B
- **WHEN** targeted feedback is evaluated and the re-query cap remains available
- **THEN** at most one deduplicated request for the declared source and group-B scope is issued
- **AND** previously acquired rows and shards outside that scope remain intact and citable

#### Scenario: Ambiguous or unsuccessful absence cannot trigger re-query

- **GIVEN** a chemotype support claim but an unmapped target group, failed query, incomplete response,
  unavailable service, tested-inactive row, or absence of acquisition coverage
- **WHEN** targeted feedback is evaluated
- **THEN** no re-query is issued from that condition and the manifest records the distinguishing reason

### Requirement: Re-query and inference-rerun loops are independently bounded

The orchestrator SHALL maintain two independent global run counters: issued targeted-re-query iterations
and inference reruns caused by newly committed or corrected acquisition evidence. Each counter SHALL
have an explicit integer iteration cap of at least zero, recorded before execution. Initial acquisition
and initial inference SHALL NOT consume either cap. An issued re-query consumes one re-query iteration
whether it returns new evidence, completes empty, or fails; an inference rerun consumes one inference
iteration only when it is actually started after such an evidence change. Deduplicated, unauthorized or
otherwise unissued requests SHALL NOT consume an iteration.

The supervisor SHALL stop before issuing any operation that would exceed the applicable cap, retain all
prior evidence, mark the run `cap_reached`, and record the exhausted counter, cap and requested next
operation. Re-query and inference counters SHALL NOT borrow capacity from one another, and checkpoint
resume SHALL NOT reset either counter.

#### Scenario: Re-query cap reached

- **GIVEN** a targeted-re-query iteration cap of 2 and two already issued re-queries
- **WHEN** a distinct third re-query would be issued
- **THEN** the third request is not transported or written, the run stops with `cap_reached`, and the
  manifest records the attempted request and cap independently of the inference-rerun counter

#### Scenario: Inference cap is independent

- **GIVEN** a targeted-re-query cap of 0, an inference-rerun cap of 1, and no pending re-query request
- **WHEN** newly committed acquisition evidence requires an inference rerun
- **THEN** one inference rerun is allowed, consumes only the inference counter, and does not create or
  consume a targeted-re-query iteration

### Requirement: Conflict arbitration is exact-key, configurable and history preserving

The orchestrator SHALL declare and version its conflict policy in the run specification and manifest.
The default `manual_review_with_corrections` policy SHALL recognize a potential conflict only within an
exact experimental key: the same standardised compound, exact target-domain identity and sequence,
evidence class, assay method and observable, and compatible recorded units and experimental context.
Measurements and inferences, distinct targets, assays or observables SHALL NOT arbitrate against one
another automatically. Cross-assay or cross-key supersession is outside this policy, and an ambiguous
key or context SHALL remain unresolved rather than selecting a winner.

Under the default policy, a curated correction SHALL identify the exact existing observation and stable
predecessor content key it corrects and retain correction provenance and rationale before superseding
that predecessor. Disagreements between independent observations SHALL remain current, visible and
`manual_review_required`; neither source hierarchy nor recency SHALL choose a winner implicitly. A
recorded curator decision MAY resolve such a conflict only within the same exact key, and SHALL identify
the winning assertion, every loser, curator identity, decision time and scientific rationale. The
conservative `manual_review_only` configuration SHALL require that recorded decision for corrections as
well. Applying either policy SHALL retain every resolved loser with its `superseded_by` lineage, leave
exactly one current winner, make replay idempotent, and record the applied policy and decision identifiers.

#### Scenario: Independent sources disagree on an exact-key outcome

- **GIVEN** two conflicting current direct measurements with the same exact experimental key but
  independent provenance
- **WHEN** the default policy evaluates them before any curator decision exists
- **THEN** both remain queryable as current evidence and the run records `manual_review_required`
- **AND WHEN** an authorised curator records a winning assertion and rationale
- **THEN** the losers become superseded, remain retrievable in full history, and exactly one current
  winner remains with the decision and policy recorded

#### Scenario: Different assays are not artificial conflicts

- **GIVEN** an NMR-CSP outcome and an ITC outcome for one compound and exact target domain
- **WHEN** the exact-key policy evaluates them
- **THEN** neither record supersedes the other and no cross-assay winner is selected

#### Scenario: Same-observation correction is replay safe

- **GIVEN** a curated correction identifying one exact-key predecessor and its stable content key
- **WHEN** the correction is applied and the same acquisition is replayed
- **THEN** the predecessor remains superseded by the corrected row and the stale candidate is not
  resurrected or appended as current evidence

### Requirement: Declarative tools and tracing describe actual execution

Every executable capability used by the supervisor SHALL be resolved from a declarative registry that
binds its stable tool/agent name, version, permitted phase, input/output contract, and egress support.
The supervisor SHALL reject undeclared tools, phase-incompatible calls and version mismatches before
execution. Every child invocation SHALL produce structured trace events with parent run identity, phase,
attempt, input/output or refusal fingerprints, terminal status and timing; the trace SHALL include
refused and zero-result work and SHALL preserve deterministic logical ordering for audit. External trace
export SHALL be optional and disabled by default, and SHALL NOT be required for a successful offline run.

#### Scenario: An undeclared or wrong-phase tool is called

- **GIVEN** a worker invocation absent from the registry or declared for another phase
- **WHEN** the supervisor resolves the call
- **THEN** execution is refused before the tool starts and the refusal is captured in trace and manifest

### Requirement: Checkpoint resume is validated and idempotent

The supervisor SHALL persist versioned run state at phase and iteration boundaries, including the run
specification, registry and input fingerprints, worker outcomes, ledger writes, artifact hashes,
counters, conflict decisions and trace position. Resume SHALL verify that the persisted ledger and
artifact state still match those fingerprints and SHALL use unique child run identities while retaining
parent lineage. A completed append, publication or issued request SHALL NOT be duplicated after resume.
A missing, stale, contradictory or tampered checkpoint SHALL fail before new acquisition, inference,
assessment or ledger mutation; worker concurrency SHALL NOT change scientific outputs, request selection,
conflict outcomes or stable manifest content.

#### Scenario: Resume after an evidence commit

- **GIVEN** a checkpoint after accepted rows and their versioned artifacts were committed
- **WHEN** the same run resumes
- **THEN** no identical rows or requests are issued again, the caps retain their consumed values, and the
  next incomplete phase continues with parent/child lineage intact

#### Scenario: Tampered checkpoint cannot resume

- **GIVEN** a checkpoint whose ledger write or artifact hash no longer matches the actual state
- **WHEN** resume is requested
- **THEN** resume fails before any new write or external call and the mismatch is recorded

### Requirement: Every run has a complete manifest and traceable ledger writes

Every run SHALL create a manifest at start and update it through every handled terminal outcome. The
manifest SHALL identify the exact target and query scope, parent/child runs, agent and tool versions,
motif-library version and fingerprint, immutable input and artifact hashes, source/retrieval provenance
and applicable data licences, worker cap, both iteration caps and consumed counts, phase/attempt status,
refusals and coverage gaps, conflict policy and decisions, checkpoints and final or incomplete status.
It SHALL list every attempted child including those that failed or wrote zero rows.

For every ledger row written, including inferred rows and correction winners, the manifest SHALL record
its environment-local row identifier, existing stable content identifiers, writing agent and child run,
operation, and any supersession lineage. A phase SHALL NOT be recorded committed merely because a ledger
append succeeded if its required versioned artifact publication failed or remains unverified. The
manifest SHALL NOT contain confidential structures, raw confidential query/response payloads, or secrets.

#### Scenario: Zero-row and failed children remain auditable

- **GIVEN** one child completes empty, another fails, and a third writes accepted evidence
- **WHEN** the run reaches a handled terminal state
- **THEN** all three children appear with their distinct statuses and scopes
- **AND** every accepted row has both its local row ID and stable content identifiers
- **AND** no completed-phase or zero-data claim is inferred from the empty or failed child alone

### Requirement: Offline replay and confidentiality remain fail closed

The default orchestrated run SHALL reproduce from committed validated inputs without network access or
external trace export. Live acquisition and targeted re-query SHALL retain all existing source allowlists,
pacing, service validation and all-or-nothing confidentiality guards. An unpublished hit, its full
identifier, confidential sequence or connectivity skeleton SHALL NOT be sent to a third party unless the
applicable explicit `allow_external_egress=true` authorization exists, and an entire batch SHALL be
checked before its first call. Orchestration, checkpoint, manifest and committed artifact paths SHALL NOT
be used to bypass those guards or persist prohibited payloads.

#### Scenario: Confidential targeted query is refused before transport

- **GIVEN** a feedback request derived from an unpublished hit and default `allow_external_egress=false`
- **WHEN** the request reaches acquisition
- **THEN** the existing guard refuses it before the first client invocation, no replacement source or
  fabricated empty result is used, and the refusal without confidential payload enters the run records

### Requirement: Existing scientific outputs are preserved

Orchestration SHALL NOT itself raise or lower an evidence tier, alter a similarity or transfer score,
convert an inference into a measurement, pool evidence classes, or introduce previously excluded sources
into the default tiering path. Given the same committed inputs, the default offline orchestrated replay
SHALL preserve the eight-hit legacy fixture cells, evidence tiers, ranks, analogue/experiment claims,
scope-ablation behavior, promiscuity semantics and report validation; additions SHALL be limited to
orchestration records and explicitly versioned derived artifacts required by this capability.

#### Scenario: Canonical eight-hit replay remains compatible

- **GIVEN** the committed eight-hit fixture, stores, target seed and motif library
- **WHEN** the complete default offline run finishes without authorized live acquisition
- **THEN** the existing report and all cited evidence resolve as before, legacy output cells and ordering
  are unchanged, and the separate manifest accounts for every phase and ledger write without fabricating
  unavailable acquisition, prediction, ZINC or tracing-service results
