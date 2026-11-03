# Tasks

## 1. Clients and stores

- [x] 1.1 Implement the three online-only source clients (ChEMBL web services by
      UniProt accession; PubChem PUG-REST by UniProt; BindingDB public API by UniProt)
      with retry/backoff, explicit empty-vs-error signalling, and response-shape
      validation per design decisions 1 (no new package dependencies unless justified —
      reuse the discipline of structures/rcsb.py)
- [x] 1.2 Implement the per-source committed stores (`data/bioactivity/{chembl,pubchem,
      bindingdb}.jsonl`) per design decision 2: per-(source,target) shard idempotency,
      rule-fingerprint gating, atomic compile (mkstemp+os.replace), uncommitted
      `mining_report_*.json` gitignored
- [x] 1.3 Offline tests of client parsing against committed JSON fixtures (no network):
      activity + inactive payloads, missing-unit payloads, schema-drift raises

## 2. Normalisation and rejection

- [x] 2.1 Implement the pure pActivity normalisation (decision 5: molar unit table,
      pre-normalised p-values, relation preservation, `PACTIVITY_RULES_VERSION`) with
      rejection reasons for unitless/unknown/non-molar/conflicting records
- [x] 2.2 Tests: spec scenario ("active at 10" → rejected with logged reason, no ledger
      row); IC50 1 µM → 6.0 and Ki 10 nM → 8.0 on one scale; `>`-bounded record never
      active; % / ratio / counts rejected; pre-normalised pChEMBL accepted

## 3. Mining orchestration

- [x] 3.1 Implement `mine_bioactivity_dbs()` over every curated seed target (any
      organism) × all three sources: per-(source,target) idempotency, per-query
      retrieval dates, per-source/organism/mapping censuses, no active-only retrieval
      parameter (decision 6), anchors halt-on-contradiction (decision 10)
- [x] 3.2 Offline orchestration tests on fixtures: full pipeline produces store records
      with all required fields (assay metadata, reported units, organism, licence,
      fingerprint); mapping status recorded for unmapped targets

## 4. Ledger integration

- [x] 4.1 Ledger schema migration widening provenance kinds with `pubchem_aid` +
      `bindingdb_id` (format-checked; table rebuild; existing rows preserved; check the
      ledger's current SCHEMA_VERSION and append, never rewrite)
- [x] 4.2 Implement `write_bioactivity_rows(...)` per design decision 4 (threshold pair
      = call rule in force, reported-* infra_note tokens, domain_attribution and
      organism tokens, classification-only-without-cutoff ⇒ store-retained skip with
      audited reason), atomic per (source,target), idempotent by provenance
- [x] 4.3 Tests for every row class: active / inactive (explicit + below-threshold) /
      store-retained skip; row shape validates against the migrated ledger validation;
      organism recorded on human AND non-human rows

## 5. Project licence table

- [x] 5.1 Extend openspec/project.md's data-licence convention with BindingDB
      (citation required) and PubChem (public licence per NCBI) rows, source-cited;
      store records carry the licence string (design decision 9)

## 6. Dataset production and anchors

- [x] 6.1 RUN the online mining over all curated targets × 3 sources and commit the
      produced stores; HALT on any normative-anchor contradiction (ChEMBL human census
      ≥ 33/43 — record the exact census; inactive-retention per source) and report the
      mismatch instead of editing data
- [x] 6.2 `@online` anchor tests (normative set + soft BRD4/O60885 pChEMBL spot check);
      offline anchor tests asserting committed-store rows (fail-hard, `__file__`
      anchored — the F10 lesson)
- [x] 6.3 Run `~/.local/bin/uv run pytest -q -m "not online"` and `openspec validate
      add-bioactivity-db-mining --strict --no-interactive`; both green

## 7. Review round 1 fixes (post-review hardening, F1–F14)

- [x] 7.1 F1/F2/F8 — ledger-write rules provenance (`pactivity_rules` + `call_rule`
      infra-note tokens; a rules bump supersedes stale-rule rows via the append-only
      trail; a token-less live row HALTs the write), full-history idempotency
      (`include_superseded=True`; all-superseded triple ⇒ `skipped:superseded`, never
      resurrected) and in-batch duplicate collapse (`skipped:already_ledgered`;
      differing outcomes both write); tests: rules-bump supersession, HALT on
      token-less rows, supersession memory, duplicate/outcome split
- [x] 7.2 F3 — snapshot committed (source, target) shards at run start; a failed
      query for a committed target aborts that source's compile with `SourceError`
      + `report["compile_aborted"]`, previous store byte-intact; offline tests
      (committed ⇒ abort + byte-intact, fresh store ⇒ audited, non-fatal)
- [x] 7.3 F4 — tandem-construct attribution: `BD1,2` / `BD1/BD2` / `BD1+BD2`
      extract BOTH ordinals ⇒ flagged protein-level rows on every seeded domain;
      whitespace-separated prose is never a tandem; tests over the real ChEMBL
      fixture phrasings
- [x] 7.4 F5 — only PubChem's `PUGREST.NotFound` fault body is an authoritative
      no-match (bare/foreign 404 bodies ⇒ counted `SourceError`); a zero-record
      compile with failed queries HALTs the inactive-retention anchor; transport,
      client and miner tests
- [x] 7.5 F6/F7/F12 — new audited store statuses `skipped:ledger_disabled`,
      `skipped:no_definitive_call` (value-carrying inconclusive) and
      `skipped:unseeded_accession`, registered in the store contract with the
      session census splitting by the full reason; tests incl. store validation
- [x] 7.6 F9/F13 — PubChem ledger rows carry `pubchem_sid=` / `store_record_id=`
      tokens; the committed PubChem manifest records the durable `truncated_aids`
      exclusion census; tests
- [x] 7.7 F10 — `read_records` re-verifies the committed per-target layout against
      the manifest (stale extra shards, per-target counts, missing shards) with the
      global census kept consistent so only the new checks fire; new test module
- [x] 7.8 F11/F14 — Unicode `≤`/`≥` relations accepted verbatim with ASCII bound
      semantics; soft pChEMBL anchor machinery factored with real warn/no-warn
      assertions (the `assert o60885 or not o60885` tautology removed)
- [x] 7.9 Refresh the committed artefacts: live F5 re-check of the 4 PubChem-unmapped
      accessions (A0AAW0VEM6, P35817, Q5A4W8, Q5HYC2), ledger rebuilt from the
      committed stores (two offline resume runs), stores recompiled with the manifest
      census verified, offline suite + `openspec validate --strict --no-interactive`
      green

## 8. Review round 3 verification fixes (G1–G5)

- [x] 8.1 G1 — per-triple rules-bump reconciliation: EVERY stale live row on a
      (provenance, compound, domain) triple supersedes as its recomputed counterpart
      processes (the F8 differing-outcomes pair bumps cleanly at either batch order);
      the "different outcome" HALT fires only when NO stale sibling exists on the
      triple; tests: differing-outcome pair bump + no-stale-sibling HALT retained
- [x] 8.2 G2 — assay-field drift across a rules bump: stale-row pick ranks same
      outcome then identical assay fields; a stale row differing only on
      `assay_method`/`assay_observable` supersedes with `allow_key_change=True`
      (mis-typed-key correction path) instead of aborting the batch; test
- [x] 8.3 G3 — durable per-AID failure census: PubChem per-AID failures recorded in
      the committed per-source `manifest.json` (`failed_aids`: AID + retrieval date +
      reason, the F13 `truncated_aids` pattern) so the durable-store shrink stays
      auditable from the committed artefacts; test
- [x] 8.4 G4 — word-phrased tandem attribution: "first and second bromodomains",
      "both/all bromodomains", "N-terminal and C-terminal bromodomain" and
      "tandem bromodomains" resolve multi-domain ⇒ protein-level + unverified flag
      (same as the digit tandem) when no resolvable single domain is named; tests for
      the word forms incl. corpus-verbatim phrasings + single-domain control
- [x] 8.5 G5 — cross-shard panel-dup disambiguation runs BEFORE the ledger audit, so
      the PubChem `store_record_id` ledger token mirrors the authoritative committed
      id for re-suffixed records; test: panel-collision token equality with the store
- [x] 8.6 Refresh: ledger rebuilt from the committed stores (delete
      `data/ledger.sqlite*`; clean RUN1 + RUN2 idempotency audit — RUN2 0 writes/0
      supersessions), stores recompiled (byte-level changes limited to the explainable
      classes — manifest `failed_aids` + work-shard id restamps — counts reported),
      before→after numbers per fix, full offline suite + `openspec validate --strict
      --no-interactive` + the 3 `@online` anchor tests green

## 9. Review cap-extension fixes (final batch: H1–H2)

- [x] 9.1 H1 — digit-conjunctive tandem attribution: "bromodomain 1 and 2" /
      "bromodomain 1/2 (residues spanning both domains)" and the parallel
      "BD N and M" gap union ALL continuation ordinals through ONE shared
      continuation class (`(?:[,/+&]|\s+(?:and|or)\s+)[1-9](?![0-9])` — the
      `(?![0-9])` guard keeps assay-volume prose like "40 μL for BD2" from
      misreading a quantity's leading digit); residue-spanning BROMOscan
      phrasings resolve protein-level + unverified flag, never a full-confidence
      single-domain row; tests: corpus-VERBATIM fixtures from the six
      reviewer-named records + single-domain guard ("bromodomain 1 (N44 to
      S168)") + multi-digit quantity guard
- [x] 9.2 H2 — unversioned-row HALT is dominant: the token-less-row HALT gates
      BEFORE the current-rules skip and stale-row supersession on the triple, so
      a mixed triple (unversioned + stale/current live rows) can never
      supersede+append alongside a foreign row; test: one unversioned + one
      stale live row on the triple asserts the HALT and that nothing moved
- [x] 9.3 Refresh: ledger rebuilt from the committed stores with the fixed
      parser/gate (delete `data/ledger.sqlite*`; clean RUN1 + RUN2 idempotency
      audit — RUN2 0 writes/0 supersessions), stores restamped (byte-level
      changes limited to the explainable classes — counts reported), before→after
      numbers per finding incl. per-named-record flip verification for the six
      GLM-enumerated records, full offline suite + `openspec validate --strict
      --no-interactive` green

