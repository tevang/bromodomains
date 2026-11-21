## Context

See `proposal.md` — Why. The repository has two reporting seams: the legacy fresh-store replay and the canonical supervised orchestrator. The canonical orchestrator already composes cached acquisition, exact-once curation, immutable snapshots, chemotype/homology/promiscuity inference, triage assessment, report rendering, and post-render citation checks. Prompt 14 must exercise that complete path rather than infer survival from a fixture or a hand-built ledger view.

A disposable real reconnaissance replay established the current baseline tiers (B5=A; E6,F8=B; E7,D6,E9=C; B8,F6=D) and exactly one current 5R4Z/GWA/A structural row for compound `ZDALGCTWWSVNDR-UHFFFAOYSA-N` on `Q6PL18:980-1094`. Deleting that SQLite row while reusing committed match artifacts raises `CitationError` for the acetamido-aryl motif justification. This is stale derived input, not evidence that an alternate route fails. The static motif library also justifies that motif with 4A9J/TYL, and the exact-lookup cache independently exposes 5R4Z; both need holdout censoring before a truthful rerun.

The committed homology calibration has no real Candida albicans/Candida auris paired-screen observations and one human ATAD2-to-CREBBP transfer. Honest current calibration output is therefore unavailable, not 0%, 100%, or a synthetic example. Existing real controls already provide two D-tier compounds and a five-class F8 recurrence liability; no new compound evidence is needed.

## Goals / Non-Goals

**Goals:**

- Reuse canonical orchestration for real baseline, holdout, and PDB-only ablation behavior.
- Make the holdout evidence universe internally consistent and prove the selected row cannot leak back through acquisition or static assertion caches.
- Produce auditable, deterministic scientific comparisons and independently failing validation gates.
- Keep current missing calibration and service states explicit without converting them into failures or fabricated numbers.

**Non-Goals:**

- No changes to default eight-hit CSV/dossier generation or its committed bytes.
- No deletion/supersession API for the production append-only ledger and no committed-data mutation.
- No new assessor, tiering rule, calibration rule, synthetic Candida observations, live acquisition, or literature integration.
- No requirement that ATAD2 must survive or must disappear; either completed scientific outcome is valid.
- No use of execution metadata or `self-awareness`; the local run/snapshot artifacts provide all required introspection.

## Decisions

### 1. One validation coordinator drives the canonical orchestrator

Add `bromodomain_triage.validation` with small modules for run preparation, conclusion comparison, calibration reporting, regression/negative gates, result validation/rendering, and the CLI. Expose `bromodomain-triage-validate` alongside the existing scripts. The public Python entry point accepts explicit run/output roots and optional canonical input paths, constructs content-pinned `RunSpec`s with egress disabled and no external feedback requery, and invokes `run_orchestrated` for baseline and holdout.

The baseline run owns its temporary ledger/registry. The holdout starts from SQLite backups of the completed baseline databases, removes exactly the selected current row from only that private ledger copy, and uses unique run IDs/roots and destination CSV/dossier paths. No result writes target `data/triage/hit_triage_report.*`. SQLite backup handles WAL state consistently. The only raw SQL deletion is this deliberately isolated validation fixture; production `Ledger` remains append-only.

Alternative considered: implement a holdout-only assessor against a filtered ledger. Rejected because it would omit acquisition/inference and could duplicate or drift from production assessment. Also rejected: catching the raw-deletion `CitationError` as non-survival, because the stale artifact prevents alternate routes from being tested.

### 2. Censor the exact dependent source/citation closure, then regenerate everything

Define a stable `EvidenceSelector` from evidence type, provenance kind/reference, compound ID, and target domain ID. Resolve it against current baseline ledger rows and require exactly one. For 5R4Z/GWA/A, the preparation step additionally maps that identity to the one retained/contacting source-store record and its PDB-only exact-lookup entry and motif-library justification. It creates run-local copies that:

- remove the matching structure-store record only (other ligands or non-bromodomain observations are untouched);
- remove only the matching motif justification, retaining independent justifications such as 4A9J/TYL and retaining all motif SMARTS and DOI metadata;
- remove only PDB entry 5R4Z from the matching query's exact-lookup entries, retaining its non-bromodomain recurrence entries; and
- recompute the motif census from these censored inputs using the existing `compile_census` function.

`CanonicalInputPaths` for the holdout points to those copies. Match/homology/recurrence artifacts are never copied as inputs for reuse; canonical inference regenerates them from the holdout snapshot. Before assessment and again after the run, assert that no current selected row exists in the holdout ledger/snapshots and that neither reduced source input contains the selected assertion. Baseline committed-input hashes are captured before and after the entire validation and compared.

A general named-row holdout requires an explicit source/censor adapter; unknown dependent citation closures fail preparation rather than pretending to be complete. The shipped real acceptance uses the fully specified 5R4Z adapter. This bounded adapter approach avoids guessing that all PDB IDs for a compound should disappear or censoring unrelated evidence.

Alternatives considered: filter evidence only during tier evaluation, or suppress every missing motif/NN citation. Rejected because those alter production semantics and leave exact-lookup and acquisition leaks. Rebuilding the closed universe leaves baseline algorithms unchanged.

### 3. Compare stable scientific conclusions, not prose or local IDs

Create normalized conclusion records from each actual `TriageReport`:

- one tier/rank conclusion per hit;
- one target-association route per `(hit, claim kind, subject compound, evidence compound, target domain)` in the report claim reference map; and
- route tags for exact subject evidence versus public analogue/context evidence and the stable evidence content keys supporting that route.

Use a deterministic conclusion ID from that semantic tuple, never a ledger UUID or rendered sentence. Compare the union of baseline and holdout IDs. Report baseline/holdout presence, baseline and surviving evidence keys, tier/rank changes, and one of `independently_reproduced`, `single_record_retrieval`, `lost_multiroute_or_threshold_dependent`, `new_holdout_only`, or `not_assessable_execution_failure`. New holdout-only records are visible but cannot be called survival. A lost conclusion earns `single_record_retrieval` only when that baseline route has the selected row as its sole evidence key; other loss stays explicitly mixed/threshold-dependent.

For the named ATAD2 gate, filter B5 target-association routes to `Q6PL18:980-1094`. Report `survives_via_other_evidence` when at least one baseline association is reproduced without 5R4Z, `not_reached_without_held_out_row` when baseline associations exist and none survive, and the appropriate not-in-baseline/execution-failure state otherwise. Include direct and analogue outcomes separately so an analogue cannot silently masquerade as an exact pose. Tier A is not required for association survival.

The validation gate requires a completed comparison and an ATAD2 terminal classification, not a particular direction. Failed orchestration is serialized as a separate stage status and causes a nonzero validation result without a fabricated conclusion list.

### 4. Calibration is an adapter over existing measured summaries

Read and validate committed `calibration_status.json` and `transfer_records.jsonl`. Discover pair records by exact source/claimed target-domain linkage and Candida organism identity. Reuse calibrated status candidates/anchor data created by `summarize_paired_screen`; never invoke that routine with invented observations. For each pair, expose measured paired/exclusion counts, numerator, denominator, agreement, transfer similarity, calibrated confidence, and explicit comparison availability.

For the current awaiting document, emit an empty measured-pair list plus a top-level `awaiting_paired_screen` record with agreement and numeric deltas null. Distinguish `no_real_paired_observations` from `no_applicable_transfer_record`; a real zero denominator, if encountered, remains zero with agreement null and is not calibration. Synthetic unit fixtures may test formatting/comparison arithmetic, but the real acceptance must assert byte-identical committed awaiting/calibration and transfer inputs.

### 5. Regression and negative controls evaluate fresh real reports

Commit a small `data/validation/eight_hit_tiers.json` containing schema/rule/input version and all eight canonical ranks/tiers, plus a structured drift-reason document (initially no approved drift). The gate compares actual baseline results to these external pins. It fails on hit-set/rank/tier differences unless a drift record exactly matches the hit and old/new value and has a nonempty reason. Holdout drift is output under holdout comparisons and never edits baseline expectations.

The real negative-control gate reads B8/F6/F8 from the same completed baseline report. It verifies B8/F6 D and absence of positive public bromodomain support, F8's five observed recurrence citations and liability flag, disjoint recurrence/tier references, and independent ChEMBL qualification. Run assessment with `allowed_sets=("pdb",)` through the established assessor inputs and compare F8 C versus baseline B. No recurrence row can enter the tier evaluator in either path. Gate messages identify real observed values.

### 6. Deterministic artifacts and independent gate status

Use schema-versioned models, strict unknown-field/status validation, canonical JSON, and SHA-256 content hashes. Persist a machine report and Markdown summary only after required real artifacts exist and validate. Bind each section to report/snapshot/input hashes. Normalize or omit run IDs, wall-clock timestamps, and absolute paths from the deterministic scientific comparison document; keep them only inside private run state when orchestration requires them.

The result has separate `baseline_regression`, `held_out_execution`, `atad2_comparison`, `negative_controls`, and `report_integrity` gates. Calibration has availability/status rather than a mandatory-real-observations pass requirement. Overall failure includes unexplained drift, negative-control violations, leakage/lineage contradictions, or execution failure; ATAD2 loss and awaiting calibration alone do not fail validation. A safe recursive string scan reuses established structure-free report restrictions and no validation function accepts a network transport.

Alternatives considered: one Boolean covering science and infrastructure, and a static expected-result JSON. Rejected because loss can be a valid scientific result and expected JSON cannot prove a real path ran.

## Risks / Trade-offs

- [Full canonical baseline and holdout replay increases offline CI time] → Share one module-scoped real acceptance run, keep unit contracts separate, cap workers at two, and avoid external/feedback acquisition.
- [Incomplete censor closure can create false survival or citation crashes] → Use exact selectors, reduced source/citation/census inputs, post-run leakage checks, and fail closed for unsupported holdout adapters.
- [Deleting a ledger row appears to violate append-only evidence conventions] → Restrict deletion to a private completed-run SQLite copy, never expose it as a production operation, and prove committed hashes unchanged.
- [Conclusion extraction from claim references may overcount one assertion across several claims] → Retain claim kind in stable IDs and aggregate ATAD2 explicitly; this is intentional per-conclusion audit detail, not a new biological claim.
- [An unrelated analogue could be mistaken for direct ATAD2 proof] → Preserve evidence compound IDs and exact/analogue route labels and report direct survival independently.
- [The calibration capability currently has no Candida pair to compare] → Emit explicit unavailable fields and real-input hashes; future calibrated candidates activate the numeric comparison without changing the schema.
- [Operators could silence regression by adding weak drift prose] → Require structured old/new/hit matching, keep fixtures reviewable in version control, and reject stale or inapplicable reasons.

## Migration Plan

1. Add the validation models, CLI, fixture, and tests without changing production defaults.
2. Run focused unit/integration tests, then the real offline canonical baseline/holdout acceptance and inspect the observed ATAD2 classification rather than editing it to a preferred answer.
3. Run the full offline suite and strict OpenSpec validation. Commit only validation code/fixtures/tests; do not commit generated private ledgers, confidential structures, or rewritten baseline deliverables.
4. Rollback is removal of the validation package/entry point/fixtures; no production database or data migration is required.
