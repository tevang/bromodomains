# Change: add-evidence-ledger

## Why

The workflow's agents need a single, append-only contract to exchange evidence about
bromodomain ligands. Every assertion about a compound and a protein must become one row in one
ledger; agents communicate only through that ledger, never by passing prose to each other. This
is the contract every other capability reads and writes, so it is built first; everything else
can be rebuilt around it.

## What Changes

- Introduce the `evidence-ledger` capability: an append-only store of canonical evidence rows
  (compound, target domain, assay, outcome) with explicit measurement-vs-inference typing.
- Canonical row fields: compound_id (InChIKey of the standardised parent), target_domain_id
  (`<UniProt>:<start>-<end>`), target_sequence, assay (method+observable), outcome
  (active|inactive|inconclusive), value+units, measured_on, transfer_distance, evidence_type
  (direct_measurement|library_implied_inactive|structural_pose|inferred_by_homology),
  confidence with recorded reason, provenance, writing agent + run_id.
- Continuous observables are preserved alongside the thresholded outcome, with the threshold in
  force recorded on the row.
- Ledger is append-only: corrections and retractions are new rows that reference the row they
  supersede; existing rows are never mutated.
- Implementation: file-backed ledger in this repository (no external services), respecting the
  project conventions in `openspec/project.md`.

## Capabilities

### New Capabilities

- `evidence-ledger`: append-only store of compound/target-domain evidence assertions; the only
  inter-agent channel of the workflow.

### Modified Capabilities

None.

## Impact

- New package area: `src/bromodomain_triage/ledger/` (schema, writer, query API) plus tests.
- Foundation for every later capability (target-curation, chemistry-curation, ingest, mining,
  triage); all inter-agent data flows through this ledger.
