# Design: add-bioactivity-db-mining

## Context

See proposal.md — Why. This capability turns public bioactivity databases into
ledger-ready evidence scoped to the curated domain targets. Prompt expectation (recorded
as anchors, decision 10): ~33 of the 43 reviewed human bromodomain proteins map to
ChEMBL targets, and a pChEMBL ≥ 6 filter yields ~9,866 compounds — so protein-level
domain attribution flags will be the norm, not the exception, on these rows.

**Connector adaptation** (recorded per run instructions): the prompt names
`mcp-chembl` (`target_search`, `compound_search`, bioactivities) and `mcp-chemistry`
(PubChem, BindingDB affinities); neither exists in this host. Equivalent public APIs are
called directly over HTTPS: ChEMBL web services (`www.ebi.ac.uk/chembl/api/data`),
PubChem PUG-REST (`pubchem.ncbi.nlm.nih.gov/rest/pug`), BindingDB public API
(`bindingdb.org`). Network access lives ONLY in explicit miner entry points (mirroring
the structure-mining discipline); the offline check and default pipeline read only the
committed stores.

## Goals / Non-Goals

**Goals**

- Three committed, text-only per-source stores (`data/bioactivity/<source>/` —
  per-(source, target) shards + manifest, decision 2 as amended 2026-11-01) holding
  EVERY mined record — retained, rejected
  (with reason), or ledger-skipped (with reason) — each with retrieval date, source
  identifiers, assay metadata, reported value/units, organism, target linkage, licence
  attribution, and a rule-fingerprint token (structure-mining precedent).
- Online miner entry points (`mine_chembl()`, `mine_pubchem()`, `mine_bindingdb()` or a
  single `mine_bioactivity_dbs()` driving per-source modules): idempotent per
  (source, target); per-entry failure recording; skip/reject censuses in an uncommitted
  `mining_report_*.json` (gitignored, same policy as structure mining).
- pActivity normalisation (decision 5) with unit-agnostic rejection: unresolvable
  records are rejected with a logged reason and never guessed.
- Ledger writer `write_bioactivity_rows(...)`: canonical-compatible `direct_measurement`
  rows (decision 4), atomic per (source, target), idempotent by provenance re-run skip.
- Ledger provenance-vocabulary extension + schema migration (decision 7).
- Offline test suite on committed fixture payloads + committed-store assertions;
  `@online` anchor tests (decision 10).

**Non-goals**

- No patent/literature extraction (literature-evidence-mining's scope).
- No similarity/substructure expansion of compounds (chemotype-matching's scope);
  compounds are curated into the registry exactly as reported (SMILES from the source).
- No cross-source dedup/merging of equivalent assays here (triage/assessor reads the
  ledger with source provenance; merging is promiscuity/orchestration scope).
- No activity cliffs, no SAR analytics.

## Key decisions

1. **Direct public APIs, one thin client per source** (retry/backoff, explicit
   empty-vs-error distinction, response-shape validation — the F8 204-sentinel lesson
   from structure mining): ChEMBL target lookup by UniProt accession → activities with
   pChEMBL/standard_value/standard_units/assay metadata; PubChem PUG-REST by UniProt
   (AID-level activity outcomes + dose-response values where present); BindingDB public
   endpoints by UniProt accession (affinity tables incl. literature DOIs). A source
   whose API schema drifts raises, never degrades to empty.
2. **Stores are the capability's durable product and the audit trail.** One JSONL
   record per (source, source_record_id): fields incl. source licence string (decision
   9), retrieval_date, target accession + organism, assay metadata, reported
   type/value/relation/units, classification, normalised pActivity or
   `rejection_reason`, `ledger_status=written|skipped:<reason>`, and the
   rule-fingerprint token. Records are append/replace keyed per (source, target)
   shard; full refresh is resumable and fingerprint-gated (H1 lesson: a shard whose
   fingerprint is stale can never silently compile).
   **Committed layout (amended 2026-11-01):** per store, a DIRECTORY
   `data/bioactivity/<source>/` holding one `<accession>.jsonl` shard per target —
   split into deterministic sequential `<accession>.<NNN>.jsonl` parts (chunks over
   the `(target_accession, assay_id, source_record_id)`-sorted records) whenever a
   target file would exceed 64 MiB — plus a small checked-in `manifest.json`
   (per-target file list, record counts, retrieval dates; derived from the records,
   no wall clock, byte-identical on re-compile). Rationale for the amendment: the
   originally-planned single files (`data/bioactivity/{chembl,pubchem,bindingdb}.jsonl`)
   totalled 425MB and `chembl.jsonl` alone was 293MB — over GitHub's 100MB per-file
   push limit, so the push would fail. The AUDIT CONTENT is unchanged (same records,
   same fields, same sort order); only the on-disk layout is sharded. The READ API is
   layout-transparent (`read_records(dir)`), re-compiles are deterministic and
   idempotent, and stale shard files are removed on compile.
3. **Target scoping = every curated seed target, any organism.** Mining iterates the
   whole seeded target table (43 human proteins incl. 59 domains' parent proteins,
   plus non-human entries: C. albicans Q5A4W8, C. auris A0AAW0VEM6, S. cerevisiae
   P35817, etc.). Per target and source, a mapping status is recorded
   (`mapped:<source_id>` / `unmapped:<reason>`), and the report carries a per-source
   mapping census — the prompt's 33/43 ChEMBL-human expectation is checked there
   (decision 10). Protein assays are mapped to the seed by UniProt accession; the
   resulting `target_domain_id` is the seeded domain SPAN the assay plausibly covers
   (multi-domain proteins ⇒ the row is attributed at protein level, see token below).
4. **Ledger row shape (canonical-compatible, no new ledger fields).**
   evidence_type=`direct_measurement`; assay_method = the source's assay type/description
   (truncated, with `assay_id` token); assay_observable = the reported observable class
   (`IC50|EC50|Ki|Kd|pactivity-mixed` etc. as reported); value = NORMALISED pActivity,
   units=`pActivity` (decision 5) when normalisable; threshold pair = the activity-call
   rule in force (default `pActivity >= 6.0`, recorded per retrieval config; archived
   validation requires the pair on definitive direct_measurement rows); outcome =
   active iff the call rule fires on the reported activity, inactive for explicitly
   inactive-classified or below-stated-threshold records; infra_note tokens:
   `reported_type`, `reported_value`, `reported_relation`, `reported_units` (verbatim
   preservation per Requirement 1), `source_db`, `organism`,
   `domain_attribution=protein_level|domain_construct`, plus the source assay id;
   confidence_reason naming source + assay type + normalisation basis. A classification-
   only record with NO stated cutoff anywhere (nothing to put in a threshold pair and
   no normalisable value) is NOT ledger-written — it stays retained in the store with
   `ledger_status=skipped:classification_no_threshold` (inactives are retained and
   audited; the archived ledger's threshold-pair requirement is not weakened).
5. **pActivity normalisation, versioned (`PACTIVITY_RULES_VERSION`).**
   pActivity = −log10(molar activity) for standard value/unit pairs in
   {M, mM, µM/uM, nM, pM}; pre-normalised values (pChEMBL, pIC50/pKi/pKd) accepted
   as-is with `pactivity_basis=pre_normalised`; relations {=, <, >, ≤, ≥, ~} preserved
   verbatim in `reported_relation` — the normalised value carries the bound semantics
   (a `>` 100 µM record yields pActivity < 4 semantics and outcome=inactive versus the
   standard call rule, never an active call). Rejections (logged reason in the store +
   census): missing unit (the spec scenario — "active at 10"), unknown/non-molar unit
   (% alone, ratio, counts), conflicting type/unit pairs. Conversion is a pure,
   separately testable table-driven function.
6. **Inactives are a first-class retrieval class.** Source queries request BOTH
   activity and inactivity outcomes (no `pchembl>=` server-side prefilter; the call
   rule is applied at write time, never at retrieval time — that would silently
   restrict retrieval to actives, which Requirement 2 forbids).
7. **Ledger vocabulary extension (MODIFIED evidence-ledger requirement).** Add
   provenance kinds `pubchem_aid` and `bindingdb_id` with format-checked identifiers;
   a ledger schema migration widens the CHECK constraint (table rebuild like prior
   migrations); validation accepts the two new formats; all existing kinds unchanged.
   ChEMBL rows use the existing `chembl_activity_id`.
8. **Egress discipline.** All source queries are keyed by UniProt accession / source
   identifiers — NO compound structure (confidential or otherwise) is transmitted, so
   the ingest egress guard is not on this capability's hot path; the design records
   that explicitly. Retrieval dates are recorded per run for provenance.
9. **Licences recorded per the project convention.** project.md's data-licence
   convention (ChEMBL CC-BY-SA, SureChEMBL attribution, vendor terms) is extended with
   BindingDB (citation required) and PubChem (public-domain status per NCBI) rows with
   source-cited wording; every store record carries its `licence` attribution string.
10. **Anchors (normative vs soft).** NORMATIVE (halt-on-contradiction, same discipline
    as structure mining): (a) ChEMBL human-target mapping census ≥ 33 of the 43
    reviewed human proteins (prompt note; exact census recorded), (b) the unresolvable-
    unit rejection (spec scenario — offline unit test), (c) at least one inactive-
    classified record retained per source that serves any for a curated target
    (report-audited). SOFT (report-only, no halt): at least one known BRD4
    bromodomain inhibitor appears with pChEMBL for O60885. Drift beyond these halts
    the affected source's run with a mismatch report, never a silent edit.
11. **Scale and freshness.** ChEMBL pChEMBL-bearing activities across ~33 targets is
    the dominant load (~tens of thousands of records incl. sub-6 inactives); committed
    JSONL stores of that size are acceptable and reviewable as generated data (packet
    exclusion + row sampling, as for structure mining). Retrieval is incremental per
    (source, target) query set with per-query retrieval dates.

## Risks

- **Source schema drift / rate limits** → pinned parsing with keyed fallbacks, explicit
  empty-vs-error signalling, small concurrency with backoff, resumable shards; anchors
  halt on contradiction (decision 10).
- **% / classification-only records dominate some assays** → they are retained in the
  store with audited skip reasons; the report census makes their volume visible rather
  than silently dropped (decision 4).
- **Protein-level assays misattributed to a single domain** → the
  `domain_attribution=protein_level` token is mandatory on such rows (the prompt's own
  warning); domain-construct assays (rare, construct-described) record
  `domain_construct` with the construct note.
- **Licence drift** → pinned licence strings with retrieval date; changes are
  reviewable diffs.

## Review round 1 amendments (2026-11-01)

Post-review hardening folded into the implementations of decisions 1/2/4/10
(findings F1–F14; tasks 7.1–7.9):

- **Rules provenance (F1/F2/F8).** Every ledger row is stamped
  `pactivity_rules=<version>` + `call_rule=pActivity>=<threshold>`; a rules bump
  re-mining a shard supersedes the stale-rule rows via the append-only trail (the
  old-rule rows stay visible via `include_superseded`); a live row with NO rules
  token HALTs the write loudly rather than being silently skipped or overwritten.
  Idempotency queries see full history, so an all-superseded triple yields
  `skipped:superseded` — a human correction is never resurrected. Identical
  in-batch duplicates collapse to `skipped:already_ledgered`; duplicates with a
  differing outcome both write (binding-mode disagreement is real evidence).
- **Compile safety (F3/F13).** The committed per-target shards are snapshotted at
  run start; a failed query for one aborts that source's compile with
  `report["compile_aborted"]`, leaving the previous store byte-intact. The PubChem
  manifest durably records `truncated_aids` (scale-excluded assays), not only the
  gitignored report.
- **Failure taxonomy (F5/F6/F7/F12).** Only PubChem's structured
  `PUGREST.NotFound` fault body is an authoritative no-match — every other terminal
  404 body is a counted failure, and a zero-record compile with failed queries
  HALTs the inactive-retention anchor. New audited statuses:
  `skipped:ledger_disabled`, `skipped:no_definitive_call` (value-carrying
  inconclusive), `skipped:unseeded_accession` — each registered in the store
  contract and censused separately.
- **Attribution + relations (F4/F11).** Tandem constructs ("BD1,2", "BD1/BD2",
  "BD1+BD2") attribute at protein level to EVERY seeded domain, flagged and
  confidence-capped (never silently to the first matched ordinal); Unicode
  `≤`/`≥` relations are accepted verbatim with the ASCII bound semantics.
- **Store auditability (F9/F10/F14).** PubChem rows carry `pubchem_sid=` +
  `store_record_id=` tokens (the `#<n>` panel-dup suffix the bare AID lacks);
  `read_records` re-verifies per-target manifest entries (stale shards, per-target
  counts, missing shards); the soft pChEMBL anchor machinery is factored so both
  its warn and satisfied paths are truly asserted (tautology removed).
