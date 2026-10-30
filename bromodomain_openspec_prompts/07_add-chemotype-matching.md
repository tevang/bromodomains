Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-chemistry-curation`, `add-structure-evidence-mining`, `add-bioactivity-db-mining`.

Create the OpenSpec change `add-chemotype-matching` for capability `chemotype-matching`.

Scaffold and fingerprint matching do not work at fragment size: the eight disclosed hits reduce to
benzene, pyridine, pyrazole, thiazole and pyrimidine, and five of eight trivially match a scaffold
present among 1,268 PDB bromodomain ligands. Matching must therefore be pharmacophoric.

### Requirement: Acetyl-lysine mimetic motif library
The system SHALL maintain a curated, versioned library of acetyl-lysine mimetic motifs as SMARTS
with, for each motif, a literature citation, the bromodomains it has been observed against, and
the pocket contacts that justify it. The library SHALL cover at minimum: acetamide and N-methyl
amide, 3,5-dimethylisoxazole, methyl-triazole, 2-pyridone and quinolinone, benzimidazolone,
dihydroquinazolinone, N-methyl pyrazole, and thiazole/thiadiazole amide.

  #### Scenario: Motif entry is auditable
  - **WHEN** a motif is added
  - **THEN** it carries at least one PDB entry in which a ligand bearing it contacts the
    acetyl-lysine asparagine

### Requirement: Matching is reported with prevalence
The system SHALL report, for each query fragment, which motifs it carries and the prevalence of
each motif among known bromodomain binders (PDB-derived ligands from `add-structure-evidence-mining` and ChEMBL-derived records from `add-bioactivity-db-mining`), so that a match on a common motif is not mistaken for
a specific one.

### Requirement: Substructure and matched-pair analysis, not scaffold identity
The system SHALL match query fragments to known binders by substructure containment and matched
molecular pairs, SHALL compute nearest-neighbour similarity as a reported number rather than a
gate, and SHALL NOT treat Murcko scaffold identity as evidence for compounds below 300 Da.

  #### Scenario: Trivial scaffold is not evidence
  - **GIVEN** a 201 Da fragment whose Murcko scaffold is pyridine
  - **WHEN** matching runs
  - **THEN** the scaffold match is recorded as uninformative and does not raise the evidence tier

### Requirement: Chemotypes link to domain groups
The system SHALL associate each chemotype with target domain groups from `pocket-homology-transfer`
rather than with single proteins, and SHALL state the group when reporting precedent. Until `pocket-homology-transfer` exists, the system SHALL key associations on target_domain_id, mark them `group = ungrouped`, and SHALL NOT block on that capability.

Reuse `MolecularAI/NonadditivityAnalysis` (Apache-2.0) conventions for activity standardisation
before matched-pair analysis. The motif library itself does not exist anywhere public and is the
core asset of this capability — budget expert curation time, not just code.
