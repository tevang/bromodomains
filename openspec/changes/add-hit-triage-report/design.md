# Design: add-hit-triage-report

## Context

See proposal.md — Why. All inputs exist as committed, deterministic artefacts:
the in-house registry (ingest), structure store + exact-lookup cache (PDB evidence
per hit — B5 → 5R4Z BRD + 5QIA/5QRT/5RB0/7H2R non-BRD; F8 → 5 entries; E9 → 4;
B8 → 5RW0; F6 → 7HU1; E6/E7/D6 → 0), bioactivity ledger rows (ChEMBL/PubChem/
BindingDB-derived binders), and the chemotype match artefact (motifs, prevalence,
containment/MMP hits with stable `evidence_refs`, NN numbers, `binder_coverage`).
The acceptance fixture `bromodomain_openspec_prompts/fixtures/
fragment_hit_evidence_dossier.csv` defines the ranked-table shape and the reference
tiers.

**Skill adaptation** (recorded per run instructions): the prompt names `figure-style`
and `docs` skills for the dossier — neither exists in this host. The dossier ships as
a deterministic templated Markdown document; no figures are shipped. Recorded here.

## Goals / Non-Goals

**Goals**

- Deterministic tier assignment per in-house hit (decision 1) with ledger-row
  citations for every emitted claim (decision 3).
- Per-hit promiscuity context from non-bromodomain PDB appearances (decision 2).
- Strength/tier separation with the best-measured-vs-best-supported tension statement
  (decision 4).
- Next-experiment proposals for tier A/B hits (decision 5).
- Ranked CSV (fixture-shaped) + templated dossier, both committed (decision 6).
- The acceptance replay path (decision 7): full offline determinism from committed
  stores → replayed ledger → rendered reports.

**Non-goals**

- No tier-defining role for NN similarity (reported number only — per
  chemotype-matching, and E6/F8 must demote to C on a PDB-only universe, decision 8).
- No new ledger rows; the assessor reads, never writes (ledger append authority stays
  with the intake writers).
- No growth-vector model novelty beyond evidence-derived rules (decision 5).
- No orchestration/agency (change 12), no validation hold-outs (change 14).

## Key decisions

1. **Tier rules (exact, evaluator-order).** For each query compound:
   - **A** iff ≥1 `structural_pose` ledger row exists whose target_domain_id is a
     seeded bromodomain domain (i.e. structure-store exact-in-house-structure
     evidence against a bromodomain — this is the structure-mining
     exact-lookup/ledger chain). Non-bromodomain PDB rows NEVER support A.
   - **B** iff not A and the chemotype match artefact records ≥1 containment hit OR
     ≥1 MMP hit in either binder set (PDB-derived bromodomain binders or
     ChEMBL-derived binders on seeded targets). NN Tanimoto is reported beside the
     tier but never supports it.
   - **C** iff not A/B and the artefact records ≥1 motif match (with prevalence
     attached).
   - **D** otherwise.
   Every tier assignment emits the resolving `evidence_refs` (or
   `{provenance_kind, provenance_ref}` tuples for the A-path structural rows) — the
   citation chain change 7 built.
2. **Promiscuity context**: non-bromodomain exact-structure ledger rows (PDB entries
   against non-seeded targets) are reported as a flag with the entry list (B5's
   5QIA/5QRT/5RB0/7H2R → "appears in ≥3 unrelated fragment campaigns" class per the
   fixture); the flag never raises the tier.
3. **Traceability (hard machine gate)**: the writer renders each claim from a claim
   record carrying its refs; a claim with an empty ref list is a build error, and a
   post-render verification pass re-resolves every rendered ref against the replayed
   ledger (fail-hard). Dossier claims inherit the same chain.
4. **Strength/tier separation**: affinity = registry measured KD (only Plate 11 D6
   has one); ligand efficiency = 1.37·pKD/HA_Brønsted… (heavy-atom LE, standard
   astex convention: LE = −RT·ln KD / HA) reported as separate CSV/dossier columns;
   the tension statement is emitted whenever argmax(measured affinity) ≠
   argmin(tier rank) across the hit set — D6 vs B5 in the reference set.
5. **Next-experiment rule (deterministic, evidence-derived)**: for tier A/B hits —
   growth vector = the attachment vectors visible in the matched binders' MMP
   variables that extend the query (from the match artefact's MMP variable
   descriptions; fallback: the matched binder's elaboration face nearest the KAc
   pocket); nearest literature analogue = the binder behind the highest-NN-Tanimoto
   hit carrying evidence refs (cited via those refs, e.g. the ChEMBL/PDB identity);
   discriminating experiment = named from the evidence class (e.g. for A with
   non-BRD appearances: a counter-screen/crystallisation attempt distinguishing
   bromodomain-driven from promiscuous binding; for B via ChEMBL-only precedent: an
   SPR/DSF direct-binding measurement against the cognate bromodomain). The rendered
   name may be templated prose, but its SUBJECT (which binder, which entry, which
   assay type) must resolve to the cited rows.
6. **Deliverables and their shape**: `data/triage/hit_triage_report.csv` with EXACTLY
   the fixture's columns (hit,smiles,MW,HA,cLogP,TPSA,RotB,stereo,motifs,
   nn_tanimoto_PDB,nn_tanimoto_ChEMBL,is_substructure_of_PDB_BRD,
   is_substructure_of_ChEMBL_BRD,chembl_id,chembl_activity_records,
   pdb_bromodomain_entries,pdb_entries_non_bromodomain,evidence_tier,
   promiscuity_flag) plus appended strength columns
   (measured_kd_uM, ligand_efficiency, best_measured_note); ranked by tier (A→D)
   then NN evidence. `data/triage/hit_triage_dossier.md` templated sections:
   acceptance triage table, per-tier-A/B hit narrative with citations, tension
   statement, promiscuity context, method note (inputs + replay provenance).
   Committed (the 8 hits are disclosed; no confidential structures in repo — the
   generic writer stays id-keyed for anything else).
7. **Acceptance replay path**: `run_triage_report()` drives: registry hits (the
   disclosed 8 by well id) → store replays ledger (gitignored, fresh) → structure
   exact lookups (committed cache read-only) → chemotype artefact (committed) →
   tierer → renderer. Deterministic; byte-stable CSV across runs; the acceptance
   test diffs produced-vs-fixture on all evidence columns for all 8 rows.
8. **Anchors**: NORMATIVE (halt-on-contradiction): (a) reference triage — B5=A citing
   5R4Z; B8=D; F6=D (spec scenario); E6=B, F8=B, E7=C, D6=C, E9=C (fixture); (b) the
   tier-B bioactivity dependence — a PDB-only ablation run demotes exactly E6 and F8
   to C and changes nothing else (executable A/B test, reported not shipped as a
   mode); (c) promiscuity scenario — a synthetic 5-non-BRD-entry fragment is not A
   and flags; B5's real flags render; (d) D6 tension statement present; (e) every
   rendered claim resolves (decision 3 gate); (f) CSV-vs-fixture evidence-column
   agreement for all 8 rows (acceptance). SOFT (report-only): dossier section census
   sanity (3 A/B narratives = B5, E6, F8).
9. **Egress**: zero network I/O (committed stores, local registry, committed cache).
   Confidentiality: deliverables committed for the disclosed 8 only; the writer's
   generic path is id-keyed.

## Risks

- **Fixture-column drift vs computed values** (e.g. chembl_activity_records counts) →
  acceptance test diffs per-cell with named-column reporting; any mismatch halts
  (decision 8f), never auto-conforms.
- **Determinism regressions from dict ordering** → sorted rendering, byte-stability
  test across two runs.
- **Growth-vector over-claim** → rule pins subjects to cited evidence (decision 5);
  templated prose declares its derivation class.
- **Replay cost** (~15 min citation replay) → replay once per pipeline run; the
  acceptance test reuses the change-7 machinery.
