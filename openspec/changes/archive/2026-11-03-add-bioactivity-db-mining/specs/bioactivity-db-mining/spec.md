# bioactivity-db-mining Specification (delta)

## Purpose

Retrieve public bioactivity evidence for every curated bromodomain target from ChEMBL,
PubChem and BindingDB — acts and inactives alike, across all organisms — normalised to a
common pActivity scale with unresolvable records rejected, never guessed.

## ADDED Requirements

### Requirement: Target-scoped activity retrieval

The system SHALL retrieve activity records for every curated bromodomain target from
ChEMBL, PubChem and BindingDB, preserving assay metadata, assay type, and the reported
units.

#### Scenario: Retrieval spans all curated targets with assay metadata intact

- **GIVEN** the curated target table (all seeded bromodomain domains and their UniProt
  accessions)
- **WHEN** mining runs
- **THEN** each curated target is queried in each supported database, and every returned
  record preserves its assay type, assay metadata (assay description/accession), and the
  exact reported value, relation, and units

### Requirement: Inactives retained

The system SHALL retain records reporting no activity or activity below a stated
threshold, typed as direct_measurement inactives, and SHALL NOT silently restrict
retrieval to actives.

#### Scenario: Inactive reports are not filtered away

- **GIVEN** a curated target with both active and inactive activity reports in a source
  database (explicit inactive classifications or below-threshold relations)
- **WHEN** mining runs
- **THEN** the inactive reports are retained as direct_measurement inactive evidence, and
  no retrieval parameter restricts the pull to active records only

### Requirement: Organism coverage

The system SHALL cover bromodomain targets from any organism, not only human, and SHALL
record the source organism on every row.

#### Scenario: Non-human targets are queried and labelled

- **GIVEN** curated bromodomain targets from human and from Candida species
- **WHEN** mining runs
- **THEN** every mined row records the source organism of the target it was retrieved for

### Requirement: Unit and value normalisation

The system SHALL normalise reported values to a common scale (pActivity) and SHALL
reject records whose units cannot be resolved rather than guessing.

#### Scenario: Unresolvable unit

- **GIVEN** an activity reported as "active at 10" with no unit
- **WHEN** the record is processed
- **THEN** the record is rejected with a logged reason and does not enter the ledger

#### Scenario: Convertible units share one scale

- **GIVEN** one record reporting IC50 = 1 µM and another reporting Ki = 10 nM for the
  same target
- **WHEN** both are normalised
- **THEN** they are stored on the same pActivity scale (pActivity 6.0 and 8.0
  respectively), with the reported value, relation and units preserved alongside
