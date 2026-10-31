# Design: add-evidence-ledger

## Context

See proposal.md — Why. `openspec/project.md` mandates: append-only ledger as the only
inter-agent channel; target identity = UniProt accession + domain boundaries + domain sequence;
measurements and inferences are distinct record types and never pooled. The build prompt
directs: follow SABLE's persistence *shape* (durable store, run records, audit trail,
schema migrations later) rather than inventing one; a SQLite file is acceptable for milestone 1
(as AgenticMedChem does); provide a thin Python API and a schema-validation function; no agent
logic in this change.

## Goals / Non-Goals

**Goals**

- Durable, file-backed ledger at `data/ledger.sqlite` (path configurable), created via an
  explicit `init`/migration entry point; schema versioned in the file.
- Canonical `evidence_row` schema with the fields and controlled vocabularies from the spec
  (outcome, evidence_type enums), enforced on every write by a schema-validation function.
- Append-only semantics: inserts and a single mutating operation, `supersede`, which marks a
  row superseded and points it at the superseding row. No updates or deletes otherwise.
- `run` records (run_id, agent identity, started_at, config hash) so every row's provenance is
  auditable; rows reference run_id.
- Thin Python API: `append(rows)`, `query(filters)`, `supersede(row_id, new_row)`,
  `validate_row(dict)`.
- Default query semantics exclude superseded rows; aggregates over `outcome` never pool
  `library_implied_inactive` with `direct_measurement` inactives (separate buckets, enforced in
  the query layer).

**Non-goals**

- No agent logic, no claim scoring, no evidence tiering.
- No Postgres/Alembic yet (migration happens when a later capability needs concurrency).
- No chemical standardisation (ledger accepts already-standardised InChIKey strings;
  standardisation belongs to chemistry-curation).
- No structure/pose storage beyond identifiers (structural_pose rows carry PDB ID + chain +
  ligand component id in provenance fields, not coordinates).

## Key decisions

1. **SQLite via Python stdlib `sqlite3`**, WAL mode, single writer. Zero new third-party
   dependencies for the ledger itself (RDKit is already a project dependency but the ledger
   MUST NOT require it; InChIKey validated by fixed format check, not by parsing).
2. **Assertions vs. measurements on one table.** One row per assertion; `measured_on` and
   `transfer_distance` carry the measurement-side facts; `evidence_type` discriminates the four
   kinds. This keeps direct measurements and inferences comparable on one confidence scale
   (spec) while never pooling them in aggregates.
3. **Supersession as a pointer chain.** `superseded_by` (nullable row id) + `run_id` of the
   superseding append. "Current best evidence" = `superseded_by IS NULL`. History never lost.
4. **Confidence = structured reason.** `confidence` is a required free-text reason plus an
   optional numeric value; there is no ledger-enforced ranking (ranking is a query-time,
   higher-capability concern).
5. **Validation on the write path only.** `append` and `supersede` validate the full row and
   fail atomically (whole batch rolls back) listing all violations. Read paths never modify
   data.

## Data model (summary)

- `run(id TEXT PK, agent TEXT, started_at TEXT, config_hash TEXT, code_version TEXT)`
- `evidence_row(id TEXT PK, run_id FK, compound_id TEXT, target_domain_id TEXT,
  target_sequence TEXT, assay_method TEXT, assay_observable TEXT, outcome TEXT,
  value REAL, units TEXT, threshold_value REAL NULL, threshold_comparator TEXT NULL,
  measured_on TEXT, transfer_distance TEXT,
  evidence_type TEXT, confidence_reason TEXT, confidence_value REAL NULL,
  provenance_kind TEXT, provenance_ref TEXT, infra_note TEXT NULL,
  superseded_by TEXT NULL FK->evidence_row.id, created_at TEXT)`
- `target_domain_id` format `<UniProt>:<start>-<end>` enforced by validation;
  `measured_on` (the domain actually assayed) uses the same identity format so
  measurement-side provenance joins back on the same key.
- Indexes: `(compound_id, target_domain_id)`, `evidence_type`, `superseded_by`.

## Risks

- SQLite single-writer limits concurrent agent writes later — accepted for milestone 1;
  migration path (Postgres per SABLE) is recorded here as the trigger condition (first
  multi-writer capability).
- Binary-only NMR records arriving from ingest: rejected by validation when the continuous
  observable is missing — ingest capability must supply CSP values.
