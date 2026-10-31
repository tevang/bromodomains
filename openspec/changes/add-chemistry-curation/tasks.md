# Tasks

## 1. Dependencies and vendoring

- [ ] 1.1 Add `medchem` (Apache-2.0) to `pyproject.toml` dependencies and refresh `uv.lock`
      (`medchem` pulls `datamol`; `rdkit` already a dependency — pin via lockfile)
- [ ] 1.2 Vendor a pinned copy of `K-Dense-AI/drug-discovery-agent-skills` (MIT) under
      `third_party/` (record upstream repo + commit hash + retrieval date in
      `third_party/VENDORED.md`, include its LICENSE file); one-time online step, recorded
      in the final report; nothing at runtime reads it

## 2. Standardisation pipeline

- [ ] 2.1 Implement the pure standardisation function (per design decision 1: Cleanup,
      largest-fragment selection, uncharge, canonical tautomer) mapping input
      SMILES/molblocks to standardised parent RDKit mol + parent SMILES + InChIKey
- [ ] 2.2 Implement the stereochemistry accounting function (assigned/unassigned
      tetrahedral + double-bond centres, before vs after), pure and separately testable
- [ ] 2.3 Unit tests: salt-form vs free-base vs alternative tautomer inputs collapse to one
      parent + InChIKey; stereo counting correct on fixtures with known centres
      (incl. E/Z double bonds); invalid SMILES rejected with a clear error

## 3. Compound registry

- [ ] 3.1 Implement schema + `init_db(path)` for `data/compounds.sqlite` (WAL, migration
      0001): `compound` (compound_id PK, parent_smiles, mol_weight, stereo counts
      before/after), `alias` (append-only, UNIQUE source_form, in-house ⇒ plate+well
      required, library_or_catalogue required), `alert` (compound_id, catalogue,
      filter_name)
- [ ] 3.2 Implement `curate_structure(...)` — single public entry point: standardise →
      stereo guard (fail-closed, store nothing) → atomic transaction writing compound +
      alias(es) + alert flags → return compound_id; idempotent for re-submitted source
      forms
- [ ] 3.3 Implement alert annotation with medchem/RDKit FilterCatalog catalogues (PAINS
      A/B/C, BRENK, NIH, ChEMBL sets) recording catalogue + filter name per hit; document
      which mechanism supplied each catalogue
- [ ] 3.4 Tests for spec scenarios: hydrochloride + free base → one compound_id, both
      aliases retained; dropped assigned stereocentre fails with named error and writes
      nothing; in-house registration without plate/well rejected; <300 Da PAINS-A fragment
      stays registered with its PAINS-A flag; multi-catalogue matches both recorded

## 4. Integration

- [ ] 4.1 End-to-end test: curate vendor salt + PDB free base + in-house plate/well
      registration of the same fragment → one compound_id, three aliases, correct
      provenance; registry re-open preserves data
- [ ] 4.2 Run `~/.local/bin/uv run pytest -q -m "not online"` and `openspec validate
      add-chemistry-curation --strict --no-interactive`; both green
