Prerequisite changes (assume already implemented and archived): `add-target-curation`, `add-chemistry-curation`, `add-inhouse-screen-ingest`, `add-structure-evidence-mining`, `add-chemotype-matching`, `add-hit-triage-report`, `add-bioactivity-db-mining`, `add-pocket-homology-transfer`, `add-promiscuity-assessment`.

Create the OpenSpec change `add-agent-orchestration` for capability `agent-orchestration`.

### Requirement: Phase sequencing
The orchestrator SHALL run acquisition agents in parallel, gate all their output through curation
before any ledger write, run the inference agents in parallel over the ledger, and run the
assessor last and alone.

  #### Scenario: No direct ledger write from acquisition
  - **GIVEN** an acquisition agent producing candidate records
  - **WHEN** it attempts to write to the ledger
  - **THEN** the write is refused and the records are routed to curation

### Requirement: Inference agents do not read each other
In a single pass the homology, chemotype and promiscuity agents SHALL read only the ledger and
SHALL NOT consume each other's output, so that chemotype grouping cannot become circularly
dependent on homology grouping.

### Requirement: Bounded feedback loops
The orchestrator SHALL support two feedback loops — a targeted re-query when a chemotype has
support in one domain group and no data in another, and a re-run of inference after new records
land — each with an explicit iteration cap that is recorded in the run manifest.

  #### Scenario: Cap reached
  - **GIVEN** an iteration cap of 2
  - **WHEN** a third re-query would be issued
  - **THEN** the run stops and the manifest records that the cap was reached

### Requirement: Conflict policy is explicit
The orchestrator SHALL apply a declared, configurable policy when sources disagree about the same
compound and target, SHALL record which policy was applied, and SHALL retain the losing record as
superseded rather than deleting it.

### Requirement: Run manifest and tracing
Every run SHALL produce a manifest naming the target scope, the agent versions, the motif library
version, the iteration caps, and every ledger row written.

Reuse: follow `MolecularAI/langdmta-lab` (Apache-2.0) for the supervisor-plus-MCP-sub-agent
topology and its LangFuse tracing and evaluation pipeline; follow `molecularmodelinglab/SABLE`
(Apache-2.0) for run persistence, checkpointing and the declarative tool registry
(`config/tools.yml`). Consider `MolecularAI/maize` (Apache-2.0) if the phase order outgrows a
linear DAG. For agent profiles inside Claude Science, load the `customize` skill — it documents
the `host.agents.*` and `host.skills.*` SDK — and `skill-creator` for authoring and evals.
Do not improvise those calls.
