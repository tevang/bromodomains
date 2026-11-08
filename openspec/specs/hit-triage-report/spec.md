# hit-triage-report Specification

## Purpose
Reproduce, unaided, the evidence triage of in-house fragment hits from the assembled
ledger and committed stores, with full per-claim traceability.

## Requirements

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

The assessor SHALL NOT make an unsupported claim. Every compound–target assertion, including tier
assignment, binder precedent, motif justification and recurrence, SHALL resolve to one or more current
canonical ledger rows, and the report SHALL render their stable content identifiers. Chemistry-derived
structural alerts and chemical-space availability are not compound–target assay assertions and SHALL
NOT be inserted into the ledger as artificial target evidence; instead each such claim SHALL resolve to
a validated derived record bound to the standardised parent, algorithm/catalogue or service/query version,
and complete source provenance. The report SHALL expose those derived-record identifiers and SHALL apply
a post-render resolver appropriate to each evidence class. Missing, ambiguous, stale, contradictory, or
incomplete evidence SHALL suppress the corresponding factual claim or replace it with the specified
explicit unavailable state; it SHALL NOT be hidden by retaining an uncited statement.

#### Scenario: Unresolvable claims are impossible

- **GIVEN** any claim in the rendered report (tier assignment, binder precedent, motif statement,
  promiscuity statement, structural alert, or vector availability)
- **WHEN** the report is generated
- **THEN** the compound–target claim carries the uniquely resolved current-ledger content keys it derives
  from, or the chemistry/service-derived claim carries its validated reproducible source record, or the
  claim does not appear
- **AND** an unavailable chemical-space service is rendered only as unavailable with a reason, never as
  a factual zero-count or purchasing-feasibility claim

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

The system SHALL emit a ranked table (CSV) plus a written dossier. For the eight
 disclosed hits, hit identity, motifs (after the specified display-name normalisation),
 descriptor columns, PDB binder metrics, PDB bromodomain/non-bromodomain entries and
 promiscuity, evidence tiers, and compound-level ChEMBL ID/activity-count cells SHALL
 match `fragment_hit_evidence_dossier.csv` per cell.
 Only `nn_tanimoto_ChEMBL` and `is_substructure_of_ChEMBL_BRD` are CLASS-3
 measured-universe cells that MAY differ from the fixture when the measured universe
 differs. Their fixture, active-universe, and whole-record deviations SHALL be rendered
 explicitly with scope notes, SHALL NOT be silently conformed, and SHALL NOT replace the
 committed active-universe tier inputs. No other produced-CSV cell is eligible for
 CLASS-3 deviation.

#### Scenario: Milestone-1 acceptance shape

- **GIVEN** the acceptance fixture `fragment_hit_evidence_dossier.csv`
- **WHEN** the full pipeline runs on the disclosed eight hits
- **THEN** hit identity, motifs, descriptors, PDB binder metrics/entries/promiscuity,
  tiers, and compound-level ChEMBL ID/activity-count cells match the fixture per cell;
  only `nn_tanimoto_ChEMBL` and `is_substructure_of_ChEMBL_BRD` MAY differ as CLASS-3
  measured-universe cells, with fixture-versus-active-versus-whole-record deviations
  explicitly rendered and scoped, never silently conformed, and never substituted for
  the committed active-universe tier inputs
