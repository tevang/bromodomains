# Tasks

## 1. Motif library curation

- [ ] 1.1 Survey the COMMITTED structure store for retained ligand records with
      `contacts_kac_asn=true` on seeded domains and enumerate candidate justification
      entries (pdb_id, ccd, Asn position) for every spec-required motif class:
      acetamide, N-methyl amide, 3,5-dimethylisoxazole, methyl-triazole, 2-pyridone,
      quinolinone, benzimidazolone, dihydroquinazolinone, N-methyl pyrazole, thiazole
      amide, thiadiazole amide (design decision 1 — justification from our own mined
      data only)
- [ ] 1.2 Author `data/chemotypes/motif_library_v1.json` (ids aligned with the dossier
      fixture vocabulary, RDKit-validated SMARTS, citation DOIs, observed_domains,
      justification entries; `MOTIF_LIBRARY_VERSION`) with a short header comment
      recording the NonadditivityAnalysis (Apache-2.0) conventions note
- [ ] 1.3 Cover the fixture-vocabulary correspondence anchor: `acetamido-aryl` and
      `1-methyl-pyrazole` resolve to library ids (normative anchor d)

## 2. Library audit

- [ ] 2.1 Implement the audit: for every motif, every justification entry resolves to a
      retained structure-store record, the motif SMARTS matches that record's ligand,
      and the record carries `contacts_kac_asn=true`; fail hard otherwise (offline,
      `__file__`-anchored store access)
- [ ] 2.2 Tests: audit green on v1; negative test — a tampered entry (wrong pdb_id /
      non-matching SMARTS) fails the audit; minimum-coverage completeness test
      (normative anchor c); SMARTS parseability test

## 3. Prevalence census

- [ ] 3.1 Implement the prevalence census (design decision 2) writing
      `data/chemotypes/motif_prevalence.json` (per-motif count+fraction per binder
      set, universe definitions, set sizes, fingerprint, date); stale-fingerprint
      refusal
- [ ] 3.2 Tests: census reconciles against the committed stores (counts reproducible);
      soft ordering check reported not asserted; deterministic regeneration
      (byte-identical re-run)

## 4. Matching engine

- [ ] 4.1 Implement substructure containment + MMP (rdMMPA single-cut) + Morgan-Tanimoto
      NN (top-k numbers, never a gate) against both binder sets, on
      chemistry-curation-standardised structures; hits cite binder compound ids +
      ledger row ids
- [ ] 4.2 Implement the scaffold rule: generic Murcko scaffold computed but
      sub-300-Da scaffold identity recorded `{informative: false,
      reason: trivial_scaffold_sub_300Da}` and excluded from evidence-facing fields
- [ ] 4.3 Tests: 201-Da pyridine-scaffold scenario (normative anchor b); containment
      true/false fixtures; MMP fixture; NN numbers present and non-gating;
      sub-300-Da suppression vs ≥300-Da informative contrast

## 5. Match artefacts and dossier interface

- [ ] 5.1 Implement the match writer (`data/chemotypes/matches_<universe_id>.jsonl`,
      compound-id keyed, no query SMILES; design decision 5) and the
      `group = ungrouped` threading on every association (design decision 6)
- [ ] 5.2 Run the pipeline over the registry queries (the disclosed 8 hits MUST be
      included as the acceptance-facing set) and commit the library, census, and match
      artefacts; verify per-hit fields exist for the dossier vocabulary: motifs,
      nn_tanimoto_PDB, nn_tanimoto_ChEMBL, is_substructure_of_PDB_BRD,
      is_substructure_of_ChEMBL_BRD (values themselves are change-8 acceptance)
- [ ] 5.3 Tests: artefact schema + group placeholder test (spec scenario); determinism

## 6. Checks

- [ ] 6.1 `~/.local/bin/uv run pytest -q -m "not online"` green;
      `openspec validate add-chemotype-matching --strict --no-interactive` clean
- [ ] 6.2 Update tasks.md as items complete; document any reconciliations in Notes
