Prerequisite changes (assume already implemented and archived): `add-inhouse-screen-ingest`, `add-structure-evidence-mining`, `add-chemotype-matching`, `add-bioactivity-db-mining`.

Create the OpenSpec change `add-hit-triage-report` for capability `hit-triage-report`.

After this change the system must reproduce, unaided, the triage of our eight CaBdf1-BD2 hits.

### Requirement: Evidence tiering
The system SHALL assign each in-house hit exactly one tier:
A — direct structural evidence on a bromodomain;
B — substructure or near neighbour of a known bromodomain binder drawn from the PDB-derived ligands or the ChEMBL-derived records (tier B requires `add-bioactivity-db-mining`: on PDB evidence alone the two tier B hits in the reference set, Plate 4 E6 and Plate 5 F8, fall to tier C);
C — carries a recognised acetyl-lysine mimetic motif only;
D — no public bromodomain evidence found.
Each tier assignment SHALL cite the ledger rows that justify it.

  #### Scenario: Tier A is reached only through bromodomain evidence
  - **GIVEN** a fragment appearing in five PDB entries, none of them a bromodomain
  - **WHEN** tiering runs
  - **THEN** the fragment is not tier A, and the non-bromodomain appearances are reported as a
    promiscuity flag

  #### Scenario: Reference triage
  - **GIVEN** the eight disclosed CaBdf1-BD2 hits
  - **WHEN** tiering runs
  - **THEN** Plate 4 B5 is tier A citing 5R4Z, and Plate 2 B8 and Plate 4 F6 are tier D

### Requirement: Measured strength is reported alongside, never merged into, evidence tier
The system SHALL report measured affinity and ligand efficiency as separate columns from the
evidence tier, and SHALL surface explicitly when the best-measured hit and the best-supported hit
differ.

  #### Scenario: The known tension
  - **GIVEN** Plate 11 D6 with the only measured KD and no bromodomain precedent
  - **THEN** the report states that the best-measured and best-supported hits are different
    molecules

### Requirement: Every statement is traceable
The assessor SHALL NOT make a claim that does not resolve to ledger rows, and the report SHALL
render the supporting row identifiers for each claim.

### Requirement: Next experiment
For each tier A and B hit the report SHALL name the growth vector, the nearest literature
analogue, and one experiment that would discriminate between the competing explanations.

Deliverable formats: a ranked table (CSV) plus a written dossier. Load `figure-style` for any
figure that ships, and `docs` for the dossier. The expected output shape is the already-produced
`fragment_hit_evidence_dossier.csv`; use it as the acceptance fixture.
