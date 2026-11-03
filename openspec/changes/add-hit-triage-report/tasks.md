# Tasks

## 1. Inputs and replay plumbing

- [ ] 1.1 Implement `run_triage_report()` orchestration per design decision 7:
      registry hit selection (the 8 disclosed by well id), fresh-replay of committed
      stores into ledger+registry (reuse chemotypes machinery), committed-cache
      structure lookups, chemotype match artefact load; zero network
- [ ] 1.2 Tests: pipeline assembles all four input classes for the 8 hits; no network
      call exists on the path (guard test)

## 2. Tierer

- [ ] 2.1 Implement the exact tier rules (design decision 1, evaluator order
      A→B→C→D) with citation emission per assignment
- [ ] 2.2 Implement the promiscuity context (decision 2) and the strength columns +
      tension statement (decision 4)
- [ ] 2.3 Tests: every tier rule incl. the synthetic 5-non-BRD-entry scenario
      (spec); B5 real flags; D6 tension; empty-citation build error; NN never gates

## 3. Next-experiment renderer

- [ ] 3.1 Implement growth-vector / nearest-analogue / discriminating-experiment
      derivation per design decision 5 (subjects resolve to cited rows)
- [ ] 3.2 Tests: B5, E6, F8 each carry all three elements with resolvable subjects;
      tier C/D hits none

## 4. Deliverables

- [ ] 4.1 Implement the CSV writer (exact fixture columns + appended strength
      columns; tier-ranked; byte-stable) and the templated dossier (sections per
      decision 6)
- [ ] 4.2 Run the full pipeline and commit `data/triage/hit_triage_report.csv` +
      `data/triage/hit_triage_dossier.md`

## 5. Acceptance and anchors

- [ ] 5.1 NORMATIVE acceptance test: produced CSV vs fixture agreement on ALL
      evidence columns for all 8 rows (hit identity, motifs, nn_tanimoto_*,
      is_substructure_of_*, chembl_id/chembl_activity_records,
      pdb_bromodomain/non_bromodomain entries, evidence_tier, promiscuity_flag)
      with per-cell mismatch reporting — HALT on mismatch, never conform
- [ ] 5.2 PDB-only ablation test (design 8b): E6 and F8 demote to C, all else
      unchanged; citation-resolution gate over every rendered row + dossier claim
- [ ] 5.3 Final checks: `~/.local/bin/uv run pytest -q -m "not online"` green;
      `openspec validate add-hit-triage-report --strict --no-interactive` clean
