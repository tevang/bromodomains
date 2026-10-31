# Tasks

## 1. Clients and stores

- [ ] 1.1 Implement the three online-only source clients (ChEMBL web services by
      UniProt accession; PubChem PUG-REST by UniProt; BindingDB public API by UniProt)
      with retry/backoff, explicit empty-vs-error signalling, and response-shape
      validation per design decisions 1 (no new package dependencies unless justified —
      reuse the discipline of structures/rcsb.py)
- [ ] 1.2 Implement the per-source committed stores (`data/bioactivity/{chembl,pubchem,
      bindingdb}.jsonl`) per design decision 2: per-(source,target) shard idempotency,
      rule-fingerprint gating, atomic compile (mkstemp+os.replace), uncommitted
      `mining_report_*.json` gitignored
- [ ] 1.3 Offline tests of client parsing against committed JSON fixtures (no network):
      activity + inactive payloads, missing-unit payloads, schema-drift raises

## 2. Normalisation and rejection

- [ ] 2.1 Implement the pure pActivity normalisation (decision 5: molar unit table,
      pre-normalised p-values, relation preservation, `PACTIVITY_RULES_VERSION`) with
      rejection reasons for unitless/unknown/non-molar/conflicting records
- [ ] 2.2 Tests: spec scenario ("active at 10" → rejected with logged reason, no ledger
      row); IC50 1 µM → 6.0 and Ki 10 nM → 8.0 on one scale; `>`-bounded record never
      active; % / ratio / counts rejected; pre-normalised pChEMBL accepted

## 3. Mining orchestration

- [ ] 3.1 Implement `mine_bioactivity_dbs()` over every curated seed target (any
      organism) × all three sources: per-(source,target) idempotency, per-query
      retrieval dates, per-source/organism/mapping censuses, no active-only retrieval
      parameter (decision 6), anchors halt-on-contradiction (decision 10)
- [ ] 3.2 Offline orchestration tests on fixtures: full pipeline produces store records
      with all required fields (assay metadata, reported units, organism, licence,
      fingerprint); mapping status recorded for unmapped targets

## 4. Ledger integration

- [ ] 4.1 Ledger schema migration widening provenance kinds with `pubchem_aid` +
      `bindingdb_id` (format-checked; table rebuild; existing rows preserved; check the
      ledger's current SCHEMA_VERSION and append, never rewrite)
- [ ] 4.2 Implement `write_bioactivity_rows(...)` per design decision 4 (threshold pair
      = call rule in force, reported-* infra_note tokens, domain_attribution and
      organism tokens, classification-only-without-cutoff ⇒ store-retained skip with
      audited reason), atomic per (source,target), idempotent by provenance
- [ ] 4.3 Tests for every row class: active / inactive (explicit + below-threshold) /
      store-retained skip; row shape validates against the migrated ledger validation;
      organism recorded on human AND non-human rows

## 5. Project licence table

- [ ] 5.1 Extend openspec/project.md's data-licence convention with BindingDB
      (citation required) and PubChem (public licence per NCBI) rows, source-cited;
      store records carry the licence string (design decision 9)

## 6. Dataset production and anchors

- [ ] 6.1 RUN the online mining over all curated targets × 3 sources and commit the
      produced stores; HALT on any normative-anchor contradiction (ChEMBL human census
      ≥ 33/43 — record the exact census; inactive-retention per source) and report the
      mismatch instead of editing data
- [ ] 6.2 `@online` anchor tests (normative set + soft BRD4/O60885 pChEMBL spot check);
      offline anchor tests asserting committed-store rows (fail-hard, `__file__`
      anchored — the F10 lesson)
- [ ] 6.3 Run `~/.local/bin/uv run pytest -q -m "not online"` and `openspec validate
      add-bioactivity-db-mining --strict --no-interactive`; both green
