# Design: add-inhouse-screen-ingest

## Context

See proposal.md — Why. This is the first capability to orchestrate the existing three: it
resolves screened targets through `target-curation`, curates fragment structures through
`chemistry-curation`, and writes canonical rows into the `evidence-ledger`. All flags must
therefore ride fields those schemas already accept (ledger `infra_note` +
`confidence_reason` precedent; registry aliases with in-house plate/well).

**Skill adaptation** (recorded per run instructions): the prompt directs using
`pdf-explore` to parse screening reports and plate tables. No such skill exists in this
host. Adaptation: ingest consumes structured tabular input — CSV files or in-memory record
iterables — with a documented column/field contract. No PDF parsing is implemented; a raw
report is expected to have been exported to CSV beforehand. The tabular contract is the
capability's public input surface (design decision 1).

## Goals / Non-Goals

**Goals**

- `ingest_screen(batch) -> IngestReport`: one call per screening campaign batch (one
  library × one domain × one experiment read). Registers all fragment structures via
  `curate_structure`, resolves the assayed domain to `target_domain_id` + sequence via
  target-curation, computes outcomes, and appends one ledger row per screened
  compound–domain pair in a small number of ledger transactions.
- Screening detail on every row: weighted CSP (ppm) as the continuous observable with the
  cutoff in force (threshold), experiment type (e.g. 15N-HSQC, TSA), mixture membership
  (mixture_id), and pre-/post-deconvolution status — encoded in canonical-compatible
  ledger fields per design decision 3.
- Mixture semantics per spec: pre-deconvolution above-cutoff mixture ⇒ N `inconclusive`
  rows sharing a mixture_id, none active; post-deconvolution singles resolve to
  active/inactive by the cutoff in force at that time.
- KD rows (orthogonal ITC/SPR follow-ups or quantitative NMR titrations): value + units +
  uncertainty recorded, and ligand efficiency computed as |ΔG|/HA at 298.15 K
  (ΔG = RT·ln KD), with analytical uncertainty propagation, recorded per design
  decision 4.
- Confidentiality: in-house registrations are marked confidential (derivable from
  registry provenance), and a reusable `assert_egress_allowed(compound_id_or_structure,
  allow_external_egress=False)` guard raises `EgressRefused` naming the compound unless
  the flag is true; public-only compounds pass.
- Batch idempotency: re-running the same batch id is refused (append-only ledger has no
  uniqueness; the guard prevents double-populating a campaign).

**Non-goals**

- No PDF/CSV-layout sniffing beyond the documented tabular contract; no PDF parsing.
- No downstream aggregation/triage (that is hit-triage-report / chemotype-matching).
- No TSA-specific observable modelling beyond recording value+units+experiment type.
- No schema changes to ledger, registry, or seed (all integration via existing fields).

## Key decisions

1. **Tabular input contract.** `ScreenObservation`: plate, well, smiles, library name,
   mixture_id (nullable), csp_ppm (nullable), kd_mm (nullable), kd_uncertainty_mm
   (nullable), experiment_type, deconvolution_status (pre|post), plus batch-level:
   batch_id, target (accession or target_domain_id + organism), cutoff_ppm,
   screened_at, description. CSV loader maps columns 1:1; missing required fields fail
   the row with a named error naming plate/well. The fixture dossier's
   "Plate 4 B5" hit naming maps to plate=`Plate 4`, well=`B5`.
2. **Outcome computation, not transcription.** For HSQC-style rows: post-deconvolution
   outcome = active iff csp_ppm >= cutoff else inactive; pre-deconvolution mixture
   members above cutoff = inconclusive (never active), below-cutoff singles in
   mixtures that were NOT flagged = inactive. All NMR-screen rows carry
   evidence_type=direct_measurement (internal measurements; the
   `library_implied_inactive` value stays literature-only per spec scenario).
3. **Ledger field mapping (canonical-compatible).** assay_method = experiment type +
   mixture context (e.g. `15N-HSQC (mixture of 4)`), assay_observable =
   `weighted CSP` (or ΔTm, KD per row kind), value/units = numeric observable,
   threshold_value/threshold_comparator = cutoff (`>=`), measured_on = assayed
   construct domain id (= target domain id when the construct spans the domain; flag
   otherwise via target-curation construct registry if the batch reports construct
   boundaries), evidence_type as above, provenance_kind=`internal`,
   provenance_ref=`<batch_id>/<plate>/<well>`, mixture_id + deconvolution status as
   tokens in `infra_note` (`mixture_id=M12`, `deconvolution=pre`), confidence_reason
   naming the experiment + read method. Reuses the exact token discipline from
   target-curation's row_flags (design decision 4 there).
4. **KD + LE rows.** KD: assay_observable=`KD`, value in mM with uncertainty stored
   machine-readably in infra_note (`kd_uncertainty_mm=...`). LE: computed at ingest,
   stored as its own ledger row (assay_observable=`ligand_efficiency`,
   units=`kcal/mol/HA`, value, infra_note tokens `le_uncertainty`, `le_temperature_k`,
   `le_basis=|dG|/HA`, heavy_atom_count), evidence_type=direct_measurement (derived
   directly from a stored measurement; derivation recorded in confidence_reason).
   Reference math (spec scenario): ΔG = RT·ln KD = 0.0019872·298.15·ln(0.001138)
   kcal/mol = −4.017 kcal/mol; LE = 4.017/14 = 0.287; σ_LE = RT·(σ_KD/KD)/HA
   = 0.5924·0.1089/14 ≈ 0.005. The exact constants (R = 1.9872e-3 kcal/mol/K,
   T = 298.15 K) are module-level and tested against this anchor.
5. **Confidentiality is computed from provenance, with the guard as the contract.**
   `is_confidential(compound_id)` = the compound registry holds ≥1 alias with
   source_kind=in_house for that compound. `assert_egress_allowed` (a) resolves a
   structure argument through chemistry-curation first (confidentiality follows the
   PARENT identity — a public-looking salt of an in-house fragment stays
   confidential), (b) raises `EgressRefused(compound_id)` when confidential and the
   flag is false. This change introduces the guard and uses it in its own tests;
   later capabilities that call external services MUST call it first (their specs
   will enforce that).
6. **Batch idempotency by refusal.** Before appending, `ingest_screen` checks for any
   existing ledger row with `provenance_ref` starting with the batch id; if present,
   it refuses with `BatchAlreadyIngestedError` naming the batch. Correcting a bad
   ingest = supersession rows (ledger semantics), not re-ingest.
7. **Scale.** 900 compounds × 4 domains ≈ 3.6k rows/batch set: trivially small for
   SQLite, but ingest batches its ledger appends per batch for atomicity-per-batch.

## Risks

- CSV exports vary in column naming → mitigated by the explicit mapping contract and
  fail-loudly row errors naming plate/well (decision 1); the real campaign export gets
  a thin loader config at integration time (milestone work).
- Mixture bookkeeping relies on the export carrying mixture membership; if absent,
  ingest fails the batch rather than guessing membership (mixture_id required when
  deconvolution_status=pre).
- `is_confidential` depends on future in-house registrations going through
  `curate_structure` with source_kind=in_house — enforced by making `ingest_screen`
  the only path that could create such aliases in-repo, and by the registry rejecting
  in-house aliases without plate+well (chemistry-curation).
