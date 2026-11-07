# Tasks: add-promiscuity-assessment

## 1. Validated public observed-binding evidence

- [ ] 1.1 Add `promiscuity-assessment` package models, canonical JSON hashing/fingerprints, and a strict
  reader/atomic writer for `data/promiscuity/observed_binding.jsonl`. Validate compound/PDB/CCD/entity
  identities, accession/boundaries/sequence, contiguous SIFTS coordinates, class/taxonomy provenance,
  source timestamps/terms, unique keys, and exact-cache coverage. Add malformed, mismatch, ambiguity,
  duplicate, missing-coverage and fingerprint-tampering tests.
- [ ] 1.2 Add a deterministic one-time artifact builder using the three audited public metadata files in
  design.md and produce exactly 15 records for the current non-bromodomain lookup pairs. Preserve RCSB
  titles/descriptions, CC0 PDB/CCD terms, integrated SIFTS attribution/provider terms, CCD SMILES and
  2026-11-07 retrieval provenance. Do not add a runtime `/tmp` dependency or make network requests in tests.
- [ ] 1.3 Curate the version-1 class/group mapping with the five normative F8 assignments and all remaining
  observations. Assert `5S39`, `5S5N`, `7G95`, `7HMM`, `7IMS` and W0Y identity, exact UniProt/SIFTS spans,
  and the five expected class names; include repeated nucleoprotein context and all four other ligand mappings.
  Store selection rationales without asserting unmeasured residue contacts.
- [ ] 1.4 Implement idempotent, batch-atomic non-bromodomain `structural_pose` ledger replay with selected
  entity PDB provenance and observation/class tokens. Integrate it into ordinary store replay. Test fresh
  replay uniqueness, exact sequence identity, rerun idempotence, non-seeded-target selection, unchanged PDB
  binder universes, and unchanged A–D tiers/ranking.

## 2. Recurrence and detailed structural alerts

- [ ] 2.1 Implement class-level recurrence assessment returning separate entry, class and unrelated-group
  counts, canonical class names, contributing observations, evidence refs and a three-or-more liability flag.
  Test the F8 count/classes, same-class collapse, zero/one/two/three-class boundaries, contradictory class
  mappings, and the rule that recurrence never upgrades a tier.
- [ ] 2.2 Preserve the legacy `ExactStructureEvidence.promiscuity_flag` output and all fixture fields while
  attaching the new recurrence result to hit assessments. Verify repeated PDB entries are not substituted
  for unrelated target-class counts and every recurrence claim resolves uniquely after fresh replay.
- [ ] 2.3 Pin `medchem==2.1.1`, retain the legacy alert-pair API, and add detailed aggregation/frequent-hitter
  and reactive/unstable screens using the catalogue sets in design.md. Expose category, catalogue, filter,
  zero-based sorted atom indices, canonical matched-substructure SMILES, package/rule versions and stable
  match fingerprints; test known positive controls, no-match compounds, multiple atom sets, deduplication,
  parent identity and regeneration of every substructure from its indices.

## 3. ZINC availability, replay, and egress

- [ ] 3.1 Add stable growth-vector identities and typed availability to `NextExperiment`, retaining all
  existing growth/analogue/experiment text and refs. Bind MMP vectors to public binder/transform context
  and fallback vectors to their cited public analogue/no-MMP reason. Never add confidential query-side
  variables to availability artifacts.
- [ ] 3.2 Implement a strict ZINC availability store for complete and unavailable/incomplete query records,
  including versioned request/response fingerprints, exact similarity parameters, candidate parent/supplier/
  offer/space records, pagination and resolution terminals, source timestamps/terms and failure reasons.
  Recompute counts on load and reject hash drift, count drift, missing provenance, unsupported states,
  confidential committed source structures and cache/query mismatches.
- [ ] 3.3 Implement candidate standardisation, seed exclusion, supplier-offer qualification and independent
  `catalogue`/`make_on_demand` parent counts plus overlap and distinct-union computations. Test the normative
  two-plus-three-with-one-overlap result, duplicate suppliers/candidates, unknown availability tokens,
  uncuratable candidates, unresolved structures/suppliers, zero catalogue with positive make-on-demand,
  and a genuinely complete zero as `synthesis-required`.
- [ ] 3.4 Add an injected `mcp-zinc` similarity/supplier adapter with exact operation/version metadata and
  explicit supplied similarity configuration. Default offline reads use no transport; absent configuration
  yields `availability-unavailable:mcp-zinc not configured`. Timeouts, missing operations, malformed/partial
  pages, nonterminal suppliers and cache misses never yield numeric zero or synthesis-required. Do not guess
  or call unverified CartBlanche REST endpoints.
- [ ] 3.5 Reuse `assert_egress_allowed` before any live ZINC call, validating a whole request batch before
  transport and auditing explicit egress. Test default refusal for an in-house hit by structure, full ID
  and connectivity skeleton, public-seed behavior, the no-client-invocation assertion, allowed-query
  fingerprints, and the rule that refused egress creates no fabricated empty response.
- [ ] 3.6 Seed the committed public-fixture availability state truthfully for all current A/B vectors as no
  configured MCP resource, with null counts and distinguishing cache miss/not-configured/failed/completed
  states in tests. Keep all positive and zero-analogue responses synthetic and confined to test fixtures.

## 4. Dossier integration and verification

- [ ] 4.1 Append recurrence count/classes/liability, detailed alert and growth-vector availability fields to
  assessments and CSV/dossier outputs without changing existing columns, fixture values, tier calculations,
  PDB/ChEMBL scope ablation, ranks or strength logic. Render catalogue and make-on-demand counts separately,
  expose overlap/union when known, and state unavailable/incomplete reasons without unknown zeros.
- [ ] 4.2 Keep compound–target recurrence in `claim_refs` and add typed post-render validation for medchem
  parent/match fingerprints and ZINC query/response/completeness invariants. Test missing, ambiguous,
  contradictory, stale and tampered derived evidence, all rendered source IDs, fresh-ledger citation
  resolution, and the absence of synthetic availability claims from production artifacts.
- [ ] 4.3 Regenerate committed observation/availability stores and triage CSV/dossier deterministically.
  Verify Plate 5 F8 names all five normative classes, the eight legacy fixture comparisons remain exact,
  twice-run offline artifacts are byte-identical, no raw ledger UUID/confidential query payload is emitted,
  and all three current growth vectors report `mcp-zinc not configured` rather than synthesis-required.
- [ ] 4.4 Update focused package documentation only where behavior changed. Mark any genuinely live service
  tests `@pytest.mark.online`; run the complete `uv run pytest -q -m "not online"` suite and
  `openspec validate add-promiscuity-assessment --strict --no-interactive`, then `git diff --check`. Do not
  self-approve completion if acceptance tests, artifact integrity or independent review findings remain open.
