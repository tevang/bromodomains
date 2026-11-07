# Tasks

## 1. Dependencies, data models, and coordinate compatibility

- [ ] 1.1 Add pinned `biopython` and `pyfamsa` runtime dependencies, refresh `uv.lock`, create
      `src/bromodomain_triage/homology/` and `data/homology/`, and verify an isolated import plus
      FAMSA smoke test succeeds without system MAFFT/MUSCLE binaries
- [ ] 1.2 Extend mmCIF polymer/ligand atom records with atom names and primary-altloc discipline
      without changing existing contact results; run the existing structure parser/contact suites
      and add named-atom/altloc regression tests
- [ ] 1.3 Implement versioned homology artefact schemas and deterministic atomic stores for family
      alignments, pockets, transfer records, and calibration status; verify validation, stable
      ordering, byte-identical rewrites, and failure on malformed/incomplete provenance

## 2. Family alignment, identity anchors, and reference pocket

- [ ] 2.1 Build and persist the 65-domain FAMSA alignment (59 human + six fungal) with input
      sequence digest and rule provenance; implement the separate Needleman–Wunsch whole-domain
      context rule from design decision 1 and verify raw anchors CaBdf1-BD1/BD2=41/108,
      orthologue BD1=83/112 and BD2=90/112, plus explicit coverage and source-reported-vs-computed
      distributions without parameter fitting
- [ ] 2.2 Implement experimental ALY-reference selection and fresh 5.0 Å heavy-atom pocket +
      evidence-annotated ZA/BC-loop extraction; verify with synthetic coordinates (including exact
      boundary and loop-only residues) and prove the existing 4.5 Å contact list is not reused as
      the new pocket
- [ ] 2.3 Implement per-domain reference-column projection with membership flags, UniProt/domain
      numbering, coverage, gaps, ambiguity diagnostics, and conservative structure fallback;
      verify conserved, substituted, unresolved, loop, and fallback mappings with mutation-sensitive
      tests over all required spec fields

## 3. Coordinate provenance and structural comparison

- [ ] 3.1 Implement experimental-model selection, public RCSB/AlphaFold2 retrieval adapters, and
      local Boltz/Chai-1 bundle ingestion with target-sequence/boundary validation, content hashes,
      model/version and prediction-quality provenance; verify default-deny-before-transport,
      explicit public-target-only egress, retrieval-vs-inference labelling, malformed model rejection,
      and deterministic coverage/resolution/PDB-chain ranking using injected transports
- [ ] 3.2 Implement backbone-led SVD superposition, common side-chain atom matching, RMSDs,
      coordinate coverages, and design-decision-6 structural scores; verify identical and rigidly
      transformed fixtures, the 35%-identity/closely-superposed scenario, missing/non-collinear/
      insufficient atoms, reflections/non-finite geometry, alternate atom-name coverage, and that
      missing structure never returns a sequence-only combined score

## 4. Transfer records, differences, and ledger integration

- [ ] 4.1 Implement full-precision `S_seq`, `S_struct`, `transfer_similarity`, and
      `transfer_distance = 1 - similarity`, immutable content-hashed records, and enumerable per-
      column residue differences; verify formula/boundary tests, source/claimed target numbering,
      conserved-versus-substitution/gap rows, and mutation-sensitive proof that whole-domain
      identity and same-UniProt/paralogue status add no term or discount
- [ ] 4.2 Implement batch-atomic/idempotent inferred-by-homology ledger writing with original
      measurements/provenance preserved, `.17g` transfer distance, transfer-content link and rule
      tokens, nullable uncalibrated confidence, and batch failure without partial rows; verify direct
      source rows are unchanged, direct queries exclude inferences, weak inferences persist, and
      current hit-triage CSV/dossier hashes and evidence tiers do not change

## 5. Two-organism calibration

- [ ] 5.1 Implement paired-library hit-call derivation from continuous observables and thresholds,
      2×2 outcome counts, agreement numerator/denominator, highest-similarity anchor selection, and
      the design-decision-9 lower-similarity confidence scale; verify active/inactive agreement,
      mismatched libraries/domains/compound identities, ties, zero denominator/anchor, monotonicity,
      cap behaviour, and unpaired/inconclusive/threshold-missing exclusions using only temporary
      synthetic observations
- [ ] 5.2 Persist an honest `calibration_status.json` with `status=awaiting_paired_screen` because
      no paired C. albicans/C. auris library exists in committed data; verify no test fixture is
      emitted as an observation and `confidence_value` stays null until a real calibration id and
      anchor are supplied

## 6. Public production artefacts and acceptance

- [ ] 6.1 Run the deterministic alignment/projection pipeline and commit the family FASTA,
      reference manifest, per-domain pocket projections, and whole-domain identity/anchor report;
      verify all 65 targets are accounted for, all gaps/ambiguities have reasons, the 38/74/80 raw-
      count anchors pass, and broader reported ranges remain visibly distinct from computed values
- [ ] 6.2 Refresh only public reference/target coordinates through explicit egress-enabled entry
      points, generate real cross-domain transfer record(s) from validated experimental and/or
      predicted models, and commit derived records plus provider provenance (never coordinate
      caches); halt on reference/sequence contradictions rather than fabricating metrics, and verify
      offline reload reproduces every score and difference row exactly
- [ ] 6.3 Add offline end-to-end tests from curated targets + synthetic/public fixtures through
      pocket projection, transfer, ledger inference, and calibration status; add narrowly scoped
      `@pytest.mark.online` checks for the selected public reference/model endpoints, and verify
      default `pytest -m "not online"` performs no network access

## 7. Final verification

- [ ] 7.1 Run the full offline suite with `~/.local/bin/uv run pytest -q -m "not online" -rs`,
      `openspec validate add-pocket-homology-transfer --strict --no-interactive`, and
      `git diff --check`; verify no generated cache, credentials, environment UUIDs, coordinate
      dumps, or unrequested report changes remain and report final test counts/artefact hashes
