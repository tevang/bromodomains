# hit-triage-report Specification (delta)

## Purpose

Reproduce, unaided, the evidence triage of in-house fragment hits from the assembled
ledger and committed stores, with full per-claim traceability.

## ADDED Requirements

### Requirement: Evidence tiering

The system SHALL assign each in-house hit exactly one tier:
A — direct structural evidence on a bromodomain;
B — substructure or near neighbour of a known bromodomain binder drawn from the
PDB-derived ligands or the ChEMBL-derived records (tier B requires
`add-bioactivity-db-mining`: on PDB evidence alone the two tier B hits in the
reference set, Plate 4 E6 and Plate 5 F8, fall to tier C);
C — carries a recognised acetyl-lysine mimetic motif only;
D — no public bromodomain evidence found.
Each tier assignment SHALL cite the ledger rows that justify it.

#### Scenario: Tier A is reached only through bromodomain evidence

- **GIVEN** a fragment appearing in five PDB entries, none of them a bromodomain
- **WHEN** tiering runs
- **THEN** the fragment is not tier A, and the non-bromodomain appearances are
  reported as a promiscuity flag

#### Scenario: Trivial substructure without proximity is not tier B

- **GIVEN** a fragment whose only binder-set relation is substructure containment
  with nearest-neighbour Tanimoto below the calibrated proximity bound (the
  trivial-scaffold class)
- **WHEN** tiering runs
- **THEN** the fragment is not tier B (and matched-pair context alone never makes
  it tier B)

#### Scenario: Reference triage

- **GIVEN** the eight disclosed CaBdf1-BD2 hits
- **WHEN** tiering runs
- **THEN** Plate 4 B5 is tier A citing 5R4Z, and Plate 2 B8 and Plate 4 F6 are tier D

### Requirement: Measured strength is reported alongside, never merged into, evidence tier

The system SHALL report measured affinity and ligand efficiency as separate columns
from the evidence tier, and SHALL surface explicitly when the best-measured hit and
the best-supported hit differ.

#### Scenario: The known tension

- **GIVEN** Plate 11 D6 with the only measured KD and no bromodomain precedent
- **WHEN** tiering runs
- **THEN** the report states that the best-measured and best-supported hits are
  different molecules

### Requirement: Every statement is traceable

The assessor SHALL NOT make a claim that does not resolve to ledger rows, and the
report SHALL render the supporting row identifiers for each claim.

#### Scenario: Unresolvable claims are impossible

- **GIVEN** any claim in the rendered report (tier assignment, binder precedent,
  motif statement, promiscuity statement)
- **WHEN** the report is generated
- **THEN** the claim carries the ledger row identifiers it resolves to — or it does
  not appear

### Requirement: Next experiment

For each tier A and B hit the report SHALL name the growth vector, the nearest
literature analogue, and one experiment that would discriminate between the competing
explanations.

#### Scenario: Tier A hit gets an actionable next step

- **GIVEN** Plate 4 B5 at tier A (bromodomain binder precedent and a growth face
  identified from the matched evidence)
- **WHEN** the report renders B5
- **THEN** it names a growth vector, the nearest literature analogue (cited), and one
  experiment discriminating the competing explanations for the observed effect

### Requirement: Ranked table and written dossier

The system SHALL emit a ranked table (CSV) plus a written dossier. The ranked table's
row content for the eight disclosed hits SHALL match the already-produced
`fragment_hit_evidence_dossier.csv` acceptance fixture on its evidence columns.

#### Scenario: Milestone-1 acceptance shape

- **GIVEN** the acceptance fixture `fragment_hit_evidence_dossier.csv`
- **WHEN** the full pipeline runs on the disclosed eight hits
- **THEN** the produced CSV agrees with the fixture on hit identity, motif assignment,
  binder-set counts, PDB bromodomain / non-bromodomain entries, and evidence tier
