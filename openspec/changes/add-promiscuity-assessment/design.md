# Design: add-promiscuity-assessment

## Context

See proposal.md for scope. `ExactStructureEvidence.promiscuity_flag` currently counts PDB entries and
cannot name target classes. The exact lookup has 15 non-bromodomain compound/entry occurrences across
15 unique PDB IDs but no target or CCD mapping. Medchem 2.1.1 is already locked and its matcher returns
only `(catalogue, filter_name)` pairs, losing atom matches. Tier-A/B next experiments have no candidate
availability model or ZINC cache. The MCP inventory advertises no ZINC resource; CartBlanche retrieval
timed out during planning and no live availability response has been verified. Consequently no real
purchasable count or verified-empty production result may be claimed.

Planning retrieved only public RCSB metadata on 2026-11-07. The temporary audited inputs for the
one-time builder are `/tmp/opencode/add-promiscuity-assessment-rcsb-metadata.json`,
`/tmp/opencode/add-promiscuity-assessment-rcsb-identity.json`, and
`/tmp/opencode/add-promiscuity-assessment-ccd-identity.json`. They cover all 15 occurrences, all five
CCDs, UniProt accessions, deposited canonical entity sequences and contiguous SIFTS aligned regions.
The implementation must copy validated facts into version-controlled artifacts; runtime and tests must
never depend on `/tmp`. wwPDB/CCD data are CC0-1.0; RCSB API data use the same terms except integrated
resources. Store the policy URLs, RCSB/SIFTS/UniProt attribution and EMBL-EBI terms for the integrated
SIFTS mapping rather than mislabelling integrated metadata as wholly CC0.

## Goals / Non-Goals

**Goals:**

- One complete, validated public observation for every current non-bromodomain exact-cache occurrence,
  ledger replay, and distinct class-level recurrence with stable citations.
- Detailed reproducible medchem matches and typed growth-vector availability, including catalogue versus
  make-on-demand separation and a strict verified-empty state.
- Deterministic offline replay and additive report fields, preserving all existing evidence tiers,
  ranking and legacy fixture values.
- Default-deny egress before every live similarity query; unavailable and partial service states remain
  visible and nonnumeric.

**Non-Goals:**

- No entry-count proxy for classes, automatic ontology inference, affinity/selectivity inference from
  recurrence, electron-density reassessment, or promotion of non-bromodomain observations to tier A.
- No claim that every PAINS/frequent-hitter alert is experimentally proven aggregation, no hand-written
  SMARTS substitutes for medchem, and no newly chosen analogue similarity cutoff fitted to a desired count.
- No fabricated ZINC response, guessed MCP operation, silent substitution of a different vendor database,
  or production `synthesis-required` label based on timeout, missing configuration or absent cache.
- No ledger schema migration and no change to confidential-query discretion beyond the existing explicit
  `allow_external_egress=true` gate.

## Decisions

1. **A separate versioned observation store enriches the immutable exact cache.** Add
   `data/promiscuity/observed_binding.jsonl` with one record per `(compound_id, pdb_id, selected
   nonpolymer entity, selected polymer entity)`. Include CCD and its descriptor compound match, title and
   entity descriptions, target class/group, taxonomy version, entity/auth-chain identifiers, SIFTS
   `entity_beg_seq_id`, `ref_beg_seq_id`, `length`, source/retrieval/query fingerprints and data-use terms.
   The exact lookup remains schema 1 and byte-identical; the enrichment must cover exactly its 15 current
   non-bromodomain pairs, with no extras or omissions.

   For the normative contiguous alignments, target boundaries are `ref_beg_seq_id` through
   `ref_beg_seq_id + length - 1`; `target_sequence` is the exact deposited canonical entity substring at
   `entity_beg_seq_id` for `length` residues. Validate the length, accession and both entity/target IDs.
   Tags outside the aligned interval are excluded. Do not invent residue 1 boundaries from construct
   length. Any split, ambiguous or inconsistent mapping fails the record rather than concatenating gaps.
   Source SMILES goes through the chemistry registry once; its standardised parent must equal both the
   CCD InChIKey mapping and exact-cache key.

   Plate 5 F8 maps as required to `5S39/W0Y` viral non-structural protein (`P0DTD1`), `5S5N/W0Y`
   tubulin-tyrosine ligase (`A0A8V0Z8P0`), `7G95/W0Y` Rho GEF (`Q92974`), `7HMM/W0Y` E3 ligase
   (`Q62191`), and `7IMS/W0Y` nucleoprotein (`P0DTC9`). The record basis distinguishes the prompt's
   target-class scenario from RCSB complex/entity metadata; it does not invent a ligand–residue contact
   measurement. The other public occurrence classes are similarly curated from their explicit complex
   titles and selected target entities, including repeated nucleoprotein observations as one class.

2. **Ledger replay reuses `structural_pose`; recurrence dilution is prevented by selection.**
   `promiscuity-assessment` writes immutable `structural_pose` rows with exact sequence and boundaries,
   `assay_observable="modelled ligand in selected polymer entity"`, `outcome=active` meaning observed
   bound only, `measured_on=target_domain_id`, `provenance_kind=pdb_id`, and unique
   `provenance_ref=<PDB>/<CCD>/<nonpolymer_entity>/<polymer_entity>`. `infra_note` includes the taxonomy
   version, class/group, observation hash and `binding_context=non_bromodomain`. Batch writes are atomic,
   idempotent by provenance and use the canonical register/validate/append path. There is no new evidence
   type, provenance kind or database rebuild.

   Replay is called from `replay_stores_into_ledger` after ordinary PDB/ChEMBL replay. Direct tier-A
   selection remains restricted to seeded domains; the existing binder universes remain the source of
   chemotype matching. Recurrence references resolve by the original five-field content key, never by a
   prose PDB list. Fresh-ledger tests must prove the added public observations never add a seeded-domain
   direct pose or change any tier/ranking result.

3. **Recurrence uses an explicit two-level class mapping and keeps legacy cells.** Version
   `TARGET_TAXONOMY_VERSION=1` maps each curated `target_class_id` to a canonical display label and a
   broader `unrelated_group_id`. Classes are collapsed first by class ID and then by unrelated group;
   only distinct groups contribute to the liability count. This permits aliases without arbitrarily
   counting closely related labels as unrelated. Every record carries its class rationale and source;
   unmapped or newly ambiguous classes fail closed for review rather than being guessed.

   Emit `PDB entry count`, `distinct observed class count`, `distinct unrelated group count`, class names
   and contributing observation IDs separately. The liability flag is set at three or more distinct
   unrelated groups and names all contributing groups. Counts zero through two remain visible but
   unflagged. Existing `promiscuity_flag` text and its CSV column remain byte-compatible with the
   acceptance fixture; new `promiscuity_liability`, `unrelated_target_class_count` and
   `promiscuity_target_classes` are additive. The legacy flag is never used as the new count's input.

4. **Detailed medchem matching is additive.** Pin `medchem==2.1.1` in `pyproject.toml` and regenerate the
   lock without changing versions. Preserve `match_alerts()` pairs for registry compatibility. Add a
   detailed result API over the standardised parent with two versioned categories:
   `aggregation_frequent_hitter_risk` = PAINS A/B/C, `alarm_nmr`, and `hitters`;
   `reactive_unstable_group` = `reactive_unstable_toxic`, BRENK, NIH and SureChEMBL. This is a broad
   screening proxy, not a mechanistic aggregation assertion. Existing registry catalogues continue to be
   applied alongside the newly selected catalogues.

   For each RDKit match retain catalogue, category, entry description, sorted atom indices and
   `Chem.MolFragmentToSmiles(..., atomsToUse=indices)` canonical matched SMILES. Preserve duplicate
   matches at distinct atom sets but deterministically deduplicate true repeats. Record package version,
   category/catalogue-rule version and a SHA-256 fingerprint over ordered factory/entry/match output.
   Atom indices are zero-based RDKit parent indices and each matched substructure must regenerate from
   those indices. Alert annotations stay advisory and out of tier scoring. No filters are tuned to make
   the eight disclosed hits alert-free or alert-rich.

5. **A growth vector owns a query specification; ZINC supplies the enumerated candidate set.** Extend
   `NextExperiment` with a stable `growth_vector_id` and typed `GrowthVectorAvailability`. For an MMP
   vector, bind the public binder ID, transform hash, public variable and `[*:1]` context; for fallback
   vectors bind the public nearest-analogue ID and the no-MMP reason. Confidential query-side variables
   remain absent. A live query needs an explicit caller-supplied similarity configuration (algorithm,
   threshold, result/page limits and requested spaces); the implementation invents no universal cutoff.
   The candidate set is the complete, deduplicated result of the recorded ZINC similarity query associated
   with that vector, excluding exact seed parent identity. It is not a locally imagined R-group library
   and is not advertised as exhaustive synthesis space.

   `data/promiscuity/zinc_availability.json` stores keyed records with state, request/response hashes,
   source service/server/operation/version, query parameters, requested spaces, retrieval timestamp,
   egress decision, candidate/parent IDs, suppliers/offers, availability-space assignments, page and
   resolution completion, terms and failure reason. A cache miss is not a response. Only public-fixture
   artifacts may be committed; private queries use gitignored local storage and their structures are not
   exported into report provenance.

6. **The ZINC boundary uses supplied `mcp-zinc` capabilities and cannot guess an API.** Define a narrow
   adapter protocol for similarity search and supplier resolution with explicit operation names,
   versioned request/response schemas, all pages and terminals, and injected config/client. Default
   offline assessment constructs no network client. Default online assessment returns
   `availability-unavailable:mcp-zinc not configured` when no MCP resource was discovered. If configured,
   the adapter requires an explicitly supplied/discovery-backed ZINC22/CartBlanche22 client; no guessed
   REST route or home-grown API stands in for it.

   Similarity search and supplier responses normalise through validated models. Error, timeout, unknown
   operation, schema mismatch, unknown availability token, truncation and nonterminal supplier state map
   to unavailable/incomplete with no counts. Unit/replay tests use synthetic public molecules and an
   injected client or serialized responses, clearly isolated from production facts. Explicitly marked
   live tests are optional and cannot turn the ordinary offline fixture into a claimed live result.

7. **Only complete zero means synthesis-required.** Candidate structures are standardised once and deduped
   by parent InChIKey. Supplier resolution must attach at least one current offer and non-empty supplier
   identifiers to count a parent. Availability tokens map through one versioned mapping to `catalogue`,
   `make_on_demand`, `not_purchasable`, or unknown; unknown state invalidates completeness rather than
   becoming not purchasable. Count each parent independently in each applicable space, then compute
   `catalogue_count`, `make_on_demand_count`, `overlap_count`, and `distinct_union_count` from the same
   candidate maps. Supplied serialized counts are cross-checks only and are recomputed at load.

   `complete` with positive counts renders `available`; a complete empty union after both requested
   spaces and terminal supplier resolution renders `synthesis-required`. A catalogue-only zero beside
   positive make-on-demand results is not synthesis-required. Any other state renders `unavailable` or
   `incomplete` with null counts and no `synthesis-required` text. A status fixture must cover genuine
   empty, make-on-demand-only, overlap/deduplication, missing cache, partial pages, unresolved suppliers,
   service error and changed query fingerprints.

8. **Egress and caching are independent gates.** Offline cache reads never call transport. Live similarity
   refresh resolves every seed structure and calls `assert_egress_allowed` for all seeds before any client
   operation; supplier-only calls receive public result identifiers only after an allowed search. Full
   IDs, structures and 14-character connectivity skeletons all use the existing guard. Default is false;
   explicit true is audited per request. Graph-equal public seeds that collide with an in-house skeleton
   remain refused under the existing conservative rule.

   Ordinary search/parse/supplier errors do not create a completed zero cache entry. Service failures MAY
   be persisted locally as failures for diagnostics but never as empty analogue sets. Committed cache
   validation blocks confidential aliases/in-house source identities and arbitrary structures. Similarity
   configuration changes create a different query key and cannot reuse stale counts.

9. **The report validates each evidence class appropriately.** Add assessment objects and CSV columns for
   recurrence count/classes/liability, detailed aggregation and reactive alerts, and growth-vector
   availability. Preserve every column in `REPORT_COLUMNS` and append `PROMISCUITY_COLUMNS`; legacy fixture
   comparisons remain unchanged. C/D hits have no proposed vector and therefore no availability claim.
   For the three current A/B vectors, the default committed result is the truthful unavailable reason
   `mcp-zinc not configured`, not `0` or `synthesis-required`.

   Recurrence claims join `claim_refs` and resolve to every contributing non-bromodomain structural row.
   Existing PDB tier claims remain separate. Alerts are recomputed from the same standardised parent at
   build time and post-render validation recomputes the catalogue fingerprint/atom-index substructures;
   medchem/filter/version citations are rendered with the matches. Availability validation reloads the
   supplied query record, recomputes counts and completion invariants and checks request/response hashes.
   An unavailable claim must match its ledger-independent unavailable record; none of these chemistry or
   service annotations are disguised as artificial ledger evidence. Missing or contradictory derived
   evidence aborts report generation or renders the specifically allowed unavailable state.

10. **Current data and tests remain honest.** Build all 15 public observation records from the three
    audited planning inputs, assert the F8 five-class scenario and K24 repeated nucleoprotein context,
    and regenerate report artifacts. Production ZINC status records say only that no resource is
    configured. Synthetic test catalogues never enter those records. No live ZINC test is required for
    acceptance because the connector is unavailable; the offline replay tests prove semantics without
    pretending real availability was observed.

## Risks / Trade-offs

- **A PDB complex can contain several polymers and ligand copies** → persist selected ligand/polymer
  entity IDs and the mapping basis, never infer a contact graph from title alone; prompt-provided F8
  class mappings remain explicit. Ambiguity fails validation.
- **Functional ontologies can have overlapping ancestors** → use a small versioned curated class/group
  mapping, preserve rationales, and count separately labelled entries/classes/groups. Do not present the
  local taxonomy as a universal biological ontology.
- **Structural alerts are nonspecific** → call the first category aggregation/frequent-hitter risk, include
  all matched details and avoid claiming measured aggregation or automatic rejection.
- **Similarity results are finite query products, not all purchasable chemistry** → bind exact parameters,
  page completeness, seed exclusion and result limits to every count; no universal supplier-space claim.
- **No live ZINC connector is currently verifiable** → ship an honest unavailable dossier and tested
  adapter/replay behavior; configuration of a real server is a later operational action, not a data fix.
- **Adding public structural rows can affect generic ledger consumers** → keep them non-seeded, label the
  binding context, test unchanged binder universes/tier metrics and document generic `structural_pose`
  consumers must retain their target filters.

## Migration Plan

No ledger migration is required; `structural_pose`/`pdb_id` already support direct public observations.
Add modules and text stores, pin the existing medchem version, extend replay idempotently, then regenerate
only the additive triage outputs and new artifacts. Existing SQLite ledgers opt into new records through
ordinary replay. Rollback stops new recurrence assessment and removes the derived fields; any already
append-only rows remain history and must be superseded by a later correction rather than deleted.
