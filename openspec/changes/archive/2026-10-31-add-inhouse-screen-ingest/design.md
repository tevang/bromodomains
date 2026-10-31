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
- No TSA-specific observable modelling beyond the ΔTm read plus its optional hit-call
  cutoff (decision 2); e.g. no DSF curve fitting or Tm estimation.
- No schema changes to ledger, registry, or seed (all integration via existing fields).

## Key decisions

1. **Tabular input contract.** `ScreenObservation`: plate, well, smiles, library name,
   mixture_id (nullable), csp_ppm (nullable), kd_mm (nullable), kd_uncertainty_mm
   (nullable), dtm_c (nullable; the orthogonal TSA read, review finding F5),
   experiment_type, deconvolution_status (pre|post), plus batch-level:
   batch_id, target (accession or target_domain_id + organism), cutoff_ppm,
   screened_at, description, dtm_cutoff_c (nullable; the optional TSA hit-call
   cutoff). CSV loader maps columns 1:1; missing required fields fail
   the row with a named error naming plate/well. The fixture dossier's
   "Plate 4 B5" hit naming maps to plate=`Plate 4`, well=`B5`. The loader rejects
   repeated (plate, well, observable) keys (review finding F7) — the same line twice
   would double-populate the ledger; KD/ΔTm follow-up rows legitimately repeat
   plate/well under a different observable, so the deduplication key includes the
   observable kind.
2. **Outcome computation, not transcription.** For HSQC-style rows: post-deconvolution
   outcome = active iff csp_ppm >= cutoff else inactive; pre-deconvolution mixture
   members above cutoff = inconclusive (never active), below-cutoff singles in
   mixtures that were NOT flagged = inactive. TSA/ΔTm rows use the identical
   cutoff-threshold pattern against the optional batch-level `dtm_cutoff_c`; when the
   batch supplies no `dtm_cutoff_c`, the ΔTm row records the observable with outcome
   `inconclusive` and NO threshold pair (review finding F5 — the archived validation
   requires the pair only on definitive direct-measurement calls, and a TSA hit call
   without a cutoff in force would be transcribed, not computed). All NMR-screen rows
   carry evidence_type=direct_measurement (internal measurements; the
   `library_implied_inactive` value stays literature-only per spec scenario).
3. **Ledger field mapping (canonical-compatible).** assay_method = experiment type +
   mixture context (e.g. `15N-HSQC (mixture of 4)`), assay_observable =
   `weighted CSP` (or ΔTm, KD per row kind), value/units = numeric observable,
   threshold_value/threshold_comparator = cutoff (`>=`), measured_on = assayed
   construct domain id (= target domain id when the construct spans the domain; flag
   otherwise via target-curation construct registry if the batch reports construct
   boundaries), evidence_type as above, provenance_kind=`internal`,
   provenance_ref=`<batch_id>/<plate>/<well>`, mixture_id + deconvolution status +
   screen date as
   tokens in `infra_note` (`mixture_id=M12`, `deconvolution=pre`,
   `screened_at=<date>` — the latter records when the measurement was made; the
   row's only other date is the ledger's ingest created_at, review finding F6),
   confidence_reason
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
   The archived write-path validation forces the threshold pair onto these definitive
   direct-measurement rows, so the batch's ppm screen cutoff lands on mM /
   kcal/mol/HA rows — dimensionally NOT a KD/LE threshold. KD and LE rows therefore
   carry the machine-readable infra_note tokens
   `threshold_semantics=primary_screen_cutoff_ppm` and `screen_cutoff_ppm=<value>`
   recording what the pair actually means (review finding F2), and downstream
   re-thresholding MUST be scoped to assay_observable=`weighted CSP` — a
   cross-observable value filter is dimensional nonsense (1.138 mM is not
   ">= 0.10 ppm"). No per-row-kind "KD cutoff" exists in the input; none is
   fabricated. Recorded requirement on later capabilities (review finding G4,
   advisory): any downstream consumer that filters on value/threshold WITHOUT
   scoping to assay_observable will still miscount (it would compare a
   mM / kcal/mol/HA value against a ppm threshold). The future triage/query
   capabilities (e.g. hit-triage-report) MUST therefore make observable-scoped
   re-thresholding a helper/query API rather than a documented convention, and
   their specs must exercise cross-observable filtering as a hazard case.
5. **Confidentiality is computed from provenance, with the guard as the contract.**
   `is_confidential(compound_id)` = the compound registry holds ≥1 alias with
   source_kind=in_house for that compound. `assert_egress_allowed` (a) resolves a
   structure argument through chemistry-curation first (confidentiality follows the
   PARENT identity — a public-looking salt of an in-house fragment stays
   confidential), (b) matches confidentiality on the 14-char InChIKey connectivity
   SKELETON (the first block; review finding F3): block 2 encodes stereochemistry, so
   a stereo-stripped sketch of an in-house chiral fragment standardises to the same
   skeleton with a different compound_id, and identity-only matching would let
   "structures derived from" a confidential compound escape (spec: "the compound (or
   a structure derived from it)"). Skeleton-level confidentiality is deliberately
   stricter than compound-level: an achiral public analogue of an in-house chiral
   compound is also refused — fail-closed is correct for confidential structures.
   Dispatch disambiguation (review finding H1): guard input of skeleton shape (14
   bare uppercase chars) is tried as a structure FIRST; only if the standardiser
   rejects it with a chemistry error is it treated as the id-like bare skeleton
   (the G3 `compound_id[:14]` form). Otherwise a 14-bare-uppercase-atom SMILES
   (e.g. n-tetradecane, `CCCCCCCCCCCCCC`) would be skeleton-matched on text no
   InChIKey can start with — the guard passing fail-open — and echoed back as
   its own compound_id.
   (c) raises `EgressRefused(compound_id)` when confidential and the
   flag is false. This change introduces the guard and uses it in its own tests;
   later capabilities that call external services MUST call it first (their specs
   will enforce that).
6. **Batch idempotency by refusal.** Before appending, `ingest_screen` checks for any
   existing ledger row for the batch's deterministic run id, INCLUDING
   already-superseded rows (review finding F1); if present, it refuses with
   `BatchAlreadyIngestedError` naming the batch. Correcting a bad
   ingest = supersession rows (ledger semantics), not re-ingest — and supersession
   must never clear the batch's footprint, otherwise a mistaken re-ingest would
   double-populate the ledger alongside the superseding rows (a run-scoped default
   query would find nothing once every original row is superseded).
7. **Scale.** 900 compounds × 4 domains ≈ 3.6k rows/batch set: trivially small for
   SQLite, but ingest batches its ledger appends per batch for atomicity-per-batch.

## Risks

- CSV exports vary in column naming → mitigated by the explicit mapping contract and
  fail-loudly row errors naming plate/well (decision 1); the real campaign export gets
  a thin loader config at integration time (milestone work).
- Mixture bookkeeping relies on the export carrying mixture membership; if absent,
  ingest fails the batch rather than guessing membership (mixture_id required when
  deconvolution_status=pre).
- Orphan registry aliases (review finding F4): `ingest_screen` builds and validates
  every observation's rows PURELY (standardisation computes the compound_id the
  registry will assign, and the ledger's own write-path `validate_row` — the same
  function `Ledger.append` re-runs — validates each built row, violations folding
  into a `ScreenValidationError` naming plate/well) before any `curate` call, then
  curates the whole batch, then appends once — a failing observation (row
  validation) cannot leave in-house aliases for a screen that produced no evidence,
  and the clean pure pass precludes a *validation* rejection at append time. The
  remaining orphan windows are
  (a) a registry-side fail-closed rejection the pure pass cannot check (the stereo
  guard inside `curate`, which ingest deliberately does not duplicate) and (b) a
  non-validation ledger-append failure (I/O) after the registry writes. Both are
  acceptable-or-better
  than the alternative: the alias is then still true provenance-of-record (the
  structure WAS registered into the batch at plate/well), in-house provenance errs
  on the confidentiality side (fail-closed), and `curate` is idempotent on an
  identical provenance tuple so retrying the batch after a failed append or
  rejection registers nothing twice.
- `is_confidential` depends on future in-house registrations going through
  `curate_structure` with source_kind=in_house — enforced by making `ingest_screen`
  the only path that could create such aliases in-repo, and by the registry rejecting
  in-house aliases without plate+well (chemistry-curation).
