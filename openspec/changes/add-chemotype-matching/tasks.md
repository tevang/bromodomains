# Tasks

## 1. Motif library curation

- [x] 1.1 Survey the COMMITTED structure store for retained ligand records with
      `contacts_kac_asn=true` on seeded domains and enumerate candidate justification
      entries (pdb_id, ccd, Asn position) for every spec-required motif class:
      acetamide, N-methyl amide, 3,5-dimethylisoxazole, methyl-triazole, 2-pyridone,
      quinolinone, benzimidazolone, dihydroquinazolinone, N-methyl pyrazole, thiazole
      amide, thiadiazole amide (design decision 1 — justification from our own mined
      data only)
- [x] 1.2 Author `data/chemotypes/motif_library_v1.json` (ids aligned with the dossier
      fixture vocabulary, RDKit-validated SMARTS, citation DOIs, observed_domains,
      justification entries; `MOTIF_LIBRARY_VERSION`) with a short header comment
      recording the NonadditivityAnalysis (Apache-2.0) conventions note
- [x] 1.3 Cover the fixture-vocabulary correspondence anchor: `acetamido-aryl` and
      `1-methyl-pyrazole` resolve to library ids (normative anchor d)

## 2. Library audit

- [x] 2.1 Implement the audit: for every motif, every justification entry resolves to a
      retained structure-store record, the motif SMARTS matches that record's ligand,
      and the record carries `contacts_kac_asn=true`; fail hard otherwise (offline,
      `__file__`-anchored store access)
- [x] 2.2 Tests: audit green on v1; negative test — a tampered entry (wrong pdb_id /
      non-matching SMARTS) fails the audit; minimum-coverage completeness test
      (normative anchor c); SMARTS parseability test

## 3. Prevalence census

- [x] 3.1 Implement the prevalence census (design decision 2) writing
      `data/chemotypes/motif_prevalence.json` (per-motif count+fraction per binder
      set, universe definitions, set sizes, fingerprint, date); stale-fingerprint
      refusal
- [x] 3.2 Tests: census reconciles against the committed stores (counts reproducible);
      soft ordering check reported not asserted; deterministic regeneration
      (byte-identical re-run)

## 4. Matching engine

- [x] 4.1 Implement substructure containment + MMP (rdMMPA single-cut) + Morgan-Tanimoto
      NN (top-k numbers, never a gate) against both binder sets, on
      chemistry-curation-standardised structures; hits cite binder compound ids +
      ledger row ids
- [x] 4.2 Implement the scaffold rule: generic Murcko scaffold computed but
      sub-300-Da scaffold identity recorded `{informative: false,
      reason: trivial_scaffold_sub_300Da}` and excluded from evidence-facing fields
- [x] 4.3 Tests: 201-Da pyridine-scaffold scenario (normative anchor b); containment
      true/false fixtures; MMP fixture; NN numbers present and non-gating;
      sub-300-Da suppression vs ≥300-Da informative contrast

## 5. Match artefacts and dossier interface

- [x] 5.1 Implement the match writer (`data/chemotypes/matches_<universe_id>.jsonl`,
      compound-id keyed, no query SMILES; design decision 5) and the
      `group = ungrouped` threading on every association (design decision 6)
- [x] 5.2 Run the pipeline over the registry queries (the disclosed 8 hits MUST be
      included as the acceptance-facing set) and commit the library, census, and match
      artefacts; verify per-hit fields exist for the dossier vocabulary: motifs,
      nn_tanimoto_PDB, nn_tanimoto_ChEMBL, is_substructure_of_PDB_BRD,
      is_substructure_of_ChEMBL_BRD (values themselves are change-8 acceptance)
- [x] 5.3 Tests: artefact schema + group placeholder test (spec scenario); determinism

## 6. Checks

- [x] 6.1 `~/.local/bin/uv run pytest -q -m "not online"` green;
      `openspec validate add-chemotype-matching --strict --no-interactive` clean
- [x] 6.2 Update tasks.md as items complete; document any reconciliations in Notes

### Notes / reconciliations (6.2)

- **Ledger-id locality (round 1) → resolved by F1 (2026-11-03).** Round 1 conceded
  that committed matches cited `data/ledger.sqlite` row ids, which are
  environment-local (uuid4 at first replay). Review finding F1 made this a
  blocking defect and it is FIXED: artefacts now cite stable content-key
  `evidence_refs` `{evidence_type, provenance_kind, provenance_ref, compound_id,
  target_domain_id}` that resolve to exactly one ledger row in ANY fresh replay
  (`resolve_evidence_refs`); the acceptance — full pipeline run twice into two
  fresh ledgers → byte-identical artefact, 80/80 refs resolving exactly-once in
  both replays — passes, and the ledger's append-only semantics are untouched.
  Nothing remains of this reconciliation.
- **13 skipped ligands → F8 (2026-11-03).** The 13 uncuratable PDB ligand records
  (of 2011 retained candidates) cover 4 distinct compounds; they stay in the
  binder set (census universe is store-derived, evidence-independent) but their
  hits are flagged `evidence_missing: true`, and every artefact row's
  `binder_coverage` block records the gap
  (`pdb: n_missing_evidence=4`, chembl `0`). Replay prints the skip counts
  (`structure_skipped_uncuratable=13`, `chembl_skipped_uncuratable=0`).
- **MMP cap reconciliation (F2/F5, 2026-11-03).** The round-1 absolute ≤13-HA
  binder-side cap is replaced by the documented restriction set (design decision
  4 amendment): context-majority + query-relative delta cap (default = query
  heavy count, parameterised). Fixture MMP recall improved from 1/8 rows to 4/8
  rows with hits (24 hits total; ≤24 considered pairs per (row, set) — bounded);
  dropped pairs are measurable per row via `n_pairs_considered`.
- **Review round 1 (2026-11-03)** addressed findings F1–F9; design.md carries
  the in-place amendments under decisions 1, 4, 5 and anchor 9(a).
