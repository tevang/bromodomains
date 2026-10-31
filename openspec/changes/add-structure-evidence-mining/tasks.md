# Tasks

## 1. Dependency and datastore scaffolding

- [x] 1.1 Add `gemmi` to `pyproject.toml` and refresh `uv.lock`
- [x] 1.2 Implement the mined-evidence store (`data/structures/structure_evidence.jsonl`)
      + exact-lookup cache (`data/structures/exact_lookup_cache.json`): atomic append/
      replace via mkstemp+os.replace, per-entry idempotent replacement, provenance fields
      (retrieval date, query/endpoint), JSONL schema validation on write
- [x] 1.3 Unit tests for store semantics (idempotent per-entry replace, atomicity, schema
      validation, exclusion records preserved)

## 2. RCSB clients (online entry points)

- [x] 2.1 Implement the online-only RCSB client layer (Search API for PF00439 entries and
      graph-exact chemical queries; Data API for polymer/non-polymer metadata, UniProt
      xrefs, deposition metadata; mmCIF download) with retry/backoff and per-entry failure
      recording, per design adaptation note
- [x] 2.2 Offline tests of the client parsing layer against committed JSON/mmCIF fixtures
      (no network); `@online` smoke tests for endpoint reachability

## 3. Exclusion engine and contact engine

- [x] 3.1 Implement the additive exclusion engine (versioned class list per design
      decision 5 + heavy-atom floor + cofactor reason); every exclusion recorded with
      reason
- [x] 3.2 Implement the gemmi contact engine: ≤4.5 Å heavy-atom contacts per ligand
      against the polymer chain; contact residues mapped to UniProt numbering via
      struct_ref_seq / auth_seq_align (decision 4); unmapped chains recorded with
      skip_reason
- [x] 3.3 Implement the KAc-Asn detector (decision 6: YN dipeptide in the BC-loop window
      of the seeded domain sequence; window/tolerance constants documented; per-target
      failure reporting)
- [x] 3.4 Offline tests on synthetic mmCIF fixtures: exclusion classes+floor with
      reasons; contact distances/counts; UniProt mapping (incl. offset chains); kac_asn
      detection positive/negative

## 4. Miner and ledger writer

- [x] 4.1 Implement `mine_pf00439_dataset()` orchestrating retrieve→parse→exclude→
      contacts→kac_asn→store with campaign derivation (decision 7), per-entry idempotency
      and resumable shards (decision 9), halting on 5R4Z/GWA anchor mismatch (nine
      contacts, kac_asn=true)
- [x] 4.2 Implement `write_structural_pose_rows(...)` mapping retained domain-contacting
      ligands to ledger rows per design decision 10 (structural_pose, no threshold pair,
      provenance_kind=pdb_id, infra_note tokens), batch-atomic, idempotent by provenance
      re-runs skipped
- [x] 4.3 Offline pipeline tests: fixture entries through the full miner path produce
      correct store records; ledger writer row shape validates against archived ledger
      validation; unresolvable chains get skip_reason and no ledger row

## 5. Exact-structure lookup

- [x] 5.1 Implement `refresh_exact_lookup(compounds, allow_external_egress=False)`:
      egress-guard per compound (decision 8), graph-exact RCSB Search API query,
      bromodomain/non-bromodomain labelling by PF00439 membership (decision 3), cache
      writes with retrieval date + egress provenance
- [x] 5.2 Implement the offline cache read API used by triage (compound_id → labelled
      entries)
- [x] 5.3 Offline tests on cache with fixtures; `@online` test: standardised Plate 4 B5
      (SMILES COCC(=O)NC1=CC=CC(NC(C)=O)=C1) returns 5R4Z labelled bromodomain AND 5QIA,
      5QRT, 5RB0, 7H2R labelled non-bromodomain

## 6. Dataset production and anchors

- [x] 6.1 RUN the online miner for the full PF00439 set and commit the produced
      `structure_evidence.jsonl` (5R4Z/GWA anchor row present; nine contacts,
      kac_asn=true); HALT and report if any scenario anchor contradicts live data
- [x] 6.2 RUN the exact-lookup refresh for the 8 dossier hits (explicit
      `allow_external_egress=true`; record retrieval date) and commit the cache
- [x] 6.3 `@online` anchor test reproducing both spec scenarios against live RCSB;
      offline anchor test asserting the committed store/cache rows
- [x] 6.4 Run `~/.local/bin/uv run pytest -q -m "not online"` and `openspec validate
      add-structure-evidence-mining --strict --no-interactive`; both green
