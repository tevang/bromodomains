# Tasks

## 1. Feasibility measurements (report into Notes before building)

- [x] 1.1 Store scan for CLASS-2 motif justifications: enumerate retained
      structure-store records whose ligand carries (a) an aryl-sulfonamide /
      sulfonamide KAc-mimetic group and (b) a urea, with `contacts_kac_asn=true`;
      candidates become library-v2 justifications; absence becomes documented
      class-2 deviation (design decision 8)
- [x] 1.2 Binder-universe measurement (design 8 census note): build a dossier-scoped
      whole-record ChEMBL binder census (all seeded-target activity rows, not
      pActivity-gated) and report whether fixture class-C cells
      (`nn_tanimoto_ChEMBL`, `is_substructure_of_ChEMBL_BRD`) are reproduced;
      adopt or document per cell

## 2. Compound-level ChEMBL census (decision 11)

- [x] 2.1 Implement `census_disclosed_hits_chembl()` (explicit network entry point;
      fixture-SMILES-only egress): exact-structure → molecule id + total activity
      count + no-match audit; committed cache `data/triage/
      disclosed_hit_chembl_lookup.json` with retrieval date + licence
- [x] 2.2 Live run + normative anchor verification (F8=CHEMBL67676/4;
      E7=CHEMBL4547512/6; others none/0 — HALT on contradiction, report verbatim);
      offline tests replay the committed cache

## 3. Library v2 + motif reporting

- [x] 3.1 If 1.1 found justifications: add aryl-sulfonamide and/or urea motif
      entries (`MOTIF_LIBRARY_VERSION` bump, dossier-lexicon display names, audit
      green); re-run the match artefact if library content changes
- [x] 3.2 Implement most-specific suppression + display-name mapping (decision 10);
      tests: B5 → "acetamido-aryl" only; F8/D6 naming aligned

## 4. Screen extract input (decision 12)

- [x] 4.1 Commit `data/ingest/disclosed_hit_screen_extract.csv` (8 disclosed rows,
      incl. Plate 11 D6 KD 1.138 ± 0.124 mM) via the change-4 ingest path; LE
      derived (0.287)
- [x] 4.2 Tests: strength columns read only the committed extract; no other KD
      source on the path

## 5. Tierer (amended rule)

- [x] 5.1 Implement evaluator-order A→B→C→D with the nn-gated containment rule
      (T_PROXIMITY = 0.35; MMP context-only) and citation emission per tier
- [x] 5.2 Promiscuity context + strength columns + tension statement (decisions
      2/4/12)
- [x] 5.3 Tests: all tier boundaries (incl. E6 boundary nnC=0.35, E7 drifted-nn
      0.34 < T), synthetic 5-non-BRD scenario, sub-without-proximity scenario,
      empty-citation build error, NN reported-always

## 6. Next-experiment renderer

- [x] 6.1 Growth-vector / nearest-analogue / discriminating-experiment derivation
      (decision 5; subjects resolve to cited rows)
- [x] 6.2 Tests: B5, E6, F8 carry all three elements; C/D hits none

## 7. Deliverables

- [x] 7.1 CSV writer (fixture columns + strength columns; tier-ranked;
      byte-stable) and templated dossier (decision 6 sections)
- [x] 7.2 Full pipeline run; commit `data/triage/hit_triage_report.csv` +
      `data/triage/hit_triage_dossier.md`

## 8. Acceptance and anchors

- [x] 8.1 CLASS-1 per-cell acceptance test (decision 8): fixture agreement on hit
      identity, tiers, descriptors, PDB cells, promiscuity flags, nn_tanimoto_PDB,
      citation gate, byte-stability — HALT on mismatch
- [x] 8.2 CLASS-2 motif-cell comparison with display-name normalisation +
      documented deviations where store-justification absent; CLASS-3 chembl
      census cells asserted (F8/E7 ids + counts), binder-set drift cells
      reported-with-deviation-notes
- [x] 8.3 PDB-only ablation test: E6 and F8 demote to C, all else unchanged
- [x] 8.4 Final checks: `~/.local/bin/uv run pytest -q -m "not online"` green;
      `openspec validate add-hit-triage-report --strict --no-interactive` clean

## 9. Round-1 review corrections

- [x] 9.1 D1–D4: dual-query ChEMBL identity with auditable dual absence and transport
      failure propagation; cross-set negatives; deterministic NN/citation selection;
      fail-hard tier citations distinct from cited next-experiment analogue selection
- [x] 9.2 D5–D9 and G1: scope-safe PDB-only rendering; artefact-derived provenance;
      corrected whole-record counterfactual; fresh-row acceptance and committed-match
      motif assertions; exact two-column CLASS-3 specification allowance
- [x] 9.3 Regenerate the live census and deterministic CSV/dossier; verify anchors,
      ablation, byte-stability, hashes, UUID/credential hygiene, full offline suite,
      strict OpenSpec validation, and `git diff --check`
- [x] 9.4 R2 scope-disclosure and archive-path test guards: actual-scope wording;
      active → main → unambiguous-archive contract resolution with synthetic
      priority/fallback and missing/ambiguous failure coverage
