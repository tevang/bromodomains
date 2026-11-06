# Design: add-hit-triage-report

## Context

See proposal.md — Why. All inputs exist as committed, deterministic artefacts:
the in-house registry (ingest), structure store + exact-lookup cache (PDB evidence
per hit — B5 → 5R4Z BRD + 5QIA/5QRT/5RB0/7H2R non-BRD; F8 → 5 entries; E9 → 4;
B8 → 5RW0; F6 → 7HU1; E6/E7/D6 → 0), bioactivity ledger rows, and the chemotype
match artefact. The acceptance fixture defines both the ranked-table shape and the
reference tiers.

**2026-11-03 planning amendment (orchestrator).** The first implementation attempt
halted correctly on normative-anchor contradictions. Full fixture + computed-evidence
analysis (preserved in the implementer's halt report) decoded the dossier's operative
tier semantics **8/8 consistently**, and decisions 1 and 8 are amended in place
accordingly; decisions 10–12 are added. The original decision-1 rule ("any
containment OR MMP hit promotes to B") was a planning error: it promoted E7/E9 to B
and F6 to B, contradicting the fixture (C, C, D) and this change's own spec scenario
(F6=D), and it gave MMP hits tier weight the dossier demonstrably does not give them.

**Skill adaptation** (recorded per run instructions): the prompt names `figure-style`
and `docs` skills for the dossier — neither exists in this host. The dossier ships as
a deterministic templated Markdown document; no figures are shipped.

## Goals / Non-Goals

**Goals**

- Deterministic tier assignment per in-house hit (decision 1, AMENDED) with
  ledger-row citations for every emitted claim (decision 3).
- Per-hit promiscuity context from non-bromodomain PDB appearances (decision 2).
- Strength/tier separation with the D6 best-measured-vs-best-supported tension
  (decision 4) fed by a sanctioned committed screen extract (decision 12).
- Next-experiment proposals for tier A/B hits (decision 5).
- Ranked CSV (fixture-shaped) + templated dossier, both committed (decision 6).
- The acceptance replay path (decision 7): full offline determinism from committed
  stores → replayed ledger → rendered reports.
- Compound-level ChEMBL census for the eight disclosed hits (decision 11) to ground
  the `chembl_id` / `chembl_activity_records` cells.

**Non-goals**

- No tier-defining role for raw MMP hits (context column only — amended decision 1).
- No new ledger rows; the assessor reads, never writes.
- No mutation of the archived chemotype-matching census (a dossier-scoped binder
  universe belongs to THIS change if needed — decision 8, class C).
- No orchestration/agency (change 12), no validation hold-outs (change 14).

## Key decisions

1. **Tier rules (exact, evaluator order) — AMENDED 2026-11-03.** For each query
   compound:
   - **A** iff ≥1 `structural_pose` ledger row exists on a seeded bromodomain domain.
     Non-bromodomain PDB rows NEVER support A.
   - **B** iff not A and the chemotype match artefact records, for a binder set S ∈
     {PDB-derived, ChEMBL-derived}: `containment(S) ≥ 1 AND nn_tanimoto(S) ≥
     T_PROXIMITY`. `T_PROXIMITY = 0.35`, calibrated against the fixture's separation
     zone (E7/E9 0.29 vs E6 0.35; no robustness claim across whole-record substitution,
     see decision 8 class C). Rationale: a substructure containment WITHOUT
     proximity is the trivial-scaffold class chemotype-matching exists to suppress —
     the dossier treats singleton non-proximate containment (E7/E9) and MMP-only
     relation (F6) as NOT tier-B evidence. NN Tanimoto remains REPORTED for every
     hit; it gates only in conjunction with containment, never alone.
   - **C** iff not A/B and ≥1 (specificity-suppressed) motif match (decision 10).
   - **D** otherwise.
   MMP hit details are rendered as CONTEXT in the report (they informed change-7
   recall design) but are NEVER tier inputs.
   Per-set ablation semantics (spec): on the PDB binder set alone, E6 (nnP 0.28 <
   0.35) and F8 (no PDB containment, mmpP only) demote to C; all other tiers
   unchanged (E7 stays C via decision-10 motif). Every tier assignment emits the
   resolving `evidence_refs` / `{provenance_kind, provenance_ref}` tuples.
   Round-1 clarification (D2/D4/D7): no values are pooled across sets. Nearest
   neighbours are ordered by Tanimoto descending then `binder_compound_id`; scoring and
   citation selection use that same order. Whole-record E7 (containment 14, NN 0.405405)
   and E9 (containment 13, NN 0.384615) would additionally qualify for B if that
   alternative universe were used, but those measurements are never tier inputs. The
   implemented active-universe tiers therefore remain E7=C and E9=C.
2. **Promiscuity context**: non-bromodomain exact-structure ledger rows render as a
   flag with the entry list (B5's four → "appears in ≥3 unrelated fragment
   campaigns" per fixture); the flag never raises the tier.
3. **Traceability (hard machine gate)**: every rendered claim carries refs; empty
   ref list = build error; post-render re-resolution against the replayed ledger
   (fail-hard). Dossier claims inherit the same chain. In particular, a tier-B
   qualification whose true highest-NN binder has no citations fails the build; it never
   downgrades to C and never substitutes a lower-NN binder for tier support. The
   next-experiment rule in decision 5 has the deliberately separate job of choosing the
   highest-NN analogue that carries refs for an actionable literature proposal.
4. **Strength/tier separation**: affinity = measured KD from the committed screen
   extract (decision 12); ligand efficiency = −RT·ln KD / heavy atoms (astex LE
   convention); separate CSV/dossier columns; tension statement emitted whenever
   argmax(measured affinity) ≠ argmin(tier rank) — D6 vs B5 in the reference set.
5. **Next-experiment rule (deterministic, evidence-derived)**: for tier A/B hits —
   growth vector = attachment vectors visible in matched binders' MMP variables
   extending the query (fallback: matched binder's elaboration face nearest the KAc
   pocket); nearest literature analogue = first deterministic-NN binder carrying
   evidence refs (cited), which may skip an uncited higher-NN analogue for this proposal
   only and never changes tier support; discriminating experiment = named from the
   evidence class
   (A-with-non-BRD: counter-screen/crystallisation distinguishing bromodomain-driven
   vs promiscuous binding; B-by-ChEMBL-only precedence: SPR/DSF direct binding on
   the cognate bromodomain). Subjects MUST resolve to cited rows.
6. **Deliverables and their shape**: `data/triage/hit_triage_report.csv` with exactly
   the fixture columns plus appended strength columns (measured_kd_uM,
   ligand_efficiency, best_measured_note); ranked by tier (A→D) then NN evidence.
   `data/triage/hit_triage_dossier.md` templated sections: acceptance triage table,
   per-tier-A/B hit narrative with citations, tension statement, promiscuity
   context, method note. Committed (8 disclosed hits; generic writer id-keyed). The report
   carries `allowed_sets` through both renderers: PDB-only output omits ChEMBL tier
   metrics, ChEMBL census context, and ChEMBL citations instead of indexing absent maps or
   presenting full-universe context as scoped evidence. Library version, match census
   provenance, and ChEMBL retrieval date/licence are read from validated artefacts, never
   literals in the template.
7. **Acceptance replay path**: `run_triage_report()` drives: registry hits (8
   disclosed by well id) → fresh store replay ledger → committed-cache structure
   lookups → chemotype match artefact → tierer → renderer. Deterministic;
   byte-stable CSV across runs.
8. **Anchors — AMENDED 2026-11-03 (three acceptance cell classes).**
   - CLASS 1 — NORMATIVE per-cell (halt-on-contradiction): hit identity; ALL tiers
     (B5=A citing 5R4Z; E6=B, F8=B; E7=C, D6=C, E9=C; B8=D, F6=D) under the amended
     decision-1 rule; descriptor columns (MW/HA/cLogP/TPSA/RotB/stereo);
     pdb_bromodomain_entries / pdb_entries_non_bromodomain; promiscuity flags;
     nn_tanimoto_PDB; is_substructure_of_PDB_BRD; chembl_id / activity-record count;
     D6 tension statement; citation-resolution gate; CSV
     byte-stability; the spec scenario (synthetic 5-non-BRD-entry fragment not A).
   - CLASS 2 — NORMATIVE-if-store-justifiable: the fixture's motif cells (E7: aryl
     sulfonamide; F8: N-methyl/NH amide + aryl sulfonamide; D6: thiadiazole-amide +
     urea; B5/E6/E9 after specificity suppression). A motif class may be added to
     the library ONLY with ≥1 justifying committed-store KAc-Asn-contact entry per
     the unchanged audit anchor (never invented). If a fixture motif class is NOT
     store-justifiable, that class becomes a documented deviation naming the absent
     justification (user-accepted), and the affected motif cell is compared
     display-name-normalised with the deviation stated.
   - CLASS 3 — the measured-universe deviation allowance covers ONLY two ChEMBL cells
      (`nn_tanimoto_ChEMBL`,
     `is_substructure_of_ChEMBL_BRD`): no other acceptance cell has this allowance; the
     `chembl_id`/record-count cells are NORMATIVE via the disclosed-hit
     compound-level census (decision 11: F8=CHEMBL67676/4; E7=CHEMBL4547512/6;
     others none/0). The binder-set-derived `nn_tanimoto_ChEMBL` and
     `is_substructure_of_ChEMBL_BRD` cells are measured against a dossier-scoped
     whole-record census (decision 8-note below); where the committed seeded-target
     universe cannot reproduce the fixture's whole-ChEMBL values, the per-cell
     values are REPORTED beside the fixture values with the measured deviation and
     scope honest-note — these cells NEVER flip a tier (decision 1 acts on the
     committed universe, and whole-record values are NEVER used as tier inputs or
      silently substituted for active values).
     *Census note:* the dossier binder universe is suspected whole-record (not
     pActivity-gated); the implementer measures whether a whole-record
     seeded-target census reproduces the fixture cells; if yes it is adopted for
     the report's ChEMBL binder counts (census artefact of THIS change, chemotype
     archive untouched); if no, drift is documented per cell.
9. **Egress**: the triage pipeline itself performs ZERO network I/O EXCEPT the
   explicit disclosed-hit ChEMBL census (decision 11) at production time; offline
   runs read the committed census cache. Confidentiality: deliverables committed for
   the disclosed 8 only; the generic writer stays id-keyed; the census queries only
   the PUBLIC fixture SMILES (never the registry).
10. **Motif reporting (new, 2026-11-03)**: report motifs with **most-specific
    suppression** — a matched motif fully subsumed by another matched motif on the
    same atoms (acetamide ⊂ acetamido-aryl; n-methyl-amide ⊂ its decorated
    instances) is folded into the more specific one for display, mirroring the
    fixture's vocabulary (B5 → "acetamido-aryl", not "acetamide; acetamido-aryl").
    Display names align to the fixture lexicon ("n-methyl-amide" → "N-methyl/NH
    amide (acetyl-lysine mimic)"; "thiadiazole-amide" → "thiazole/thiadiazole
    amide"); the mapping is a display rule, the library ids are unchanged.
11. **Disclosed-hit compound-level ChEMBL census (new, 2026-11-03)**: a small
    online-but-egress-safe census step (explicit entry point
    `census_disclosed_hits_chembl()`, network allowed ONLY there) resolving each
    disclosed hit's exact structure (fixture SMILES — public) to its ChEMBL
    molecule id and total activity-record count across ChEMBL (any target). Two
    independent molecule queries are mandatory: exact canonical SMILES and full standard
    InChIKey. Candidates are unified by molecule ID before local exact-standardised-parent
    verification. Cache schema 2 retains both URLs, per-query candidate sets and statuses,
    unified candidates, and matched query names; absence requires audited dual absence.
    HTTP/schema/JSON failures propagate and can never become absence. Results committed as
    `data/triage/disclosed_hit_chembl_lookup.json` with retrieval date + licence
    string; offline runs read only the cache. Normative live anchors at production:
    F8=CHEMBL67676/4 records; E7=CHEMBL4547512/6; the other six resolve to none/0 —
    a contradiction HALTS (never hand-edited), and if ChEMBL's live data changed
    since the fixture, the mismatch is reported verbatim.
12. **Sanctioned screen extract (new, 2026-11-03)**: the in-house measured values
    for the 8 disclosed hits ship as a small committed export
    `data/ingest/disclosed_hit_screen_extract.csv` (NMR hit confirmations + Plate 11
    D6 KD 1.138 ± 0.124 mM as recorded in the in-house dataset; LE 0.287 derived),
    user-sanctioned 2026-11-03 (option-A decision). Ingest reuses the change-4
    machinery; the strength columns read ONLY this committed file.

## Risks

- **Fixture-cell vs committed-universe drift (class C)** → measured-not-assumed
  (decision 8 census note); deviations reported with scope notes, never conformed.
- **Motif justification absence (class 2)** → hard audit stays; deviations documented
  rather than bending the normative audit rule.
- **Live ChEMBL drift (decision 11)** → cache-pinned offline; live re-census halts
  on contradiction.
- **Threshold over-fit** (`T_PROXIMITY`) → recorded calibration (0.29–0.35 zone) and
  per-set ablation anchor make the boundary's behaviour observable.
- **Replay cost** (~15 min) → replay once per run; acceptance reuses change-7
  machinery.
