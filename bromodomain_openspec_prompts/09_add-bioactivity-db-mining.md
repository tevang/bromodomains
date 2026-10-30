Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-target-curation`, `add-chemistry-curation`.

Create the OpenSpec change `add-bioactivity-db-mining` for capability `bioactivity-db-mining`.

### Requirement: Target-scoped activity retrieval
The system SHALL retrieve activity records for every curated bromodomain target from ChEMBL,
PubChem and BindingDB, preserving assay metadata, assay type, and the reported units.

### Requirement: Inactives retained
The system SHALL retain records reporting no activity or activity below a stated threshold, typed
as direct_measurement inactives, and SHALL NOT silently restrict retrieval to actives.

### Requirement: Organism coverage
The system SHALL cover bromodomain targets from any organism, not only human, and SHALL record the
source organism on every row.

### Requirement: Unit and value normalisation
The system SHALL normalise reported values to a common scale (pActivity) and SHALL reject records
whose units cannot be resolved rather than guessing.

  #### Scenario: Unresolvable unit
  - **GIVEN** an activity reported as "active at 10" with no unit
  - **THEN** the record is rejected with a logged reason and does not enter the ledger

Use `mcp-chembl` (`target_search`, `compound_search`, bioactivities) and `mcp-chemistry`
(PubChem, BindingDB affinities). Record that ChEMBL data is CC-BY-SA in the source licence table.
Note from prior work: 33 ChEMBL targets map from the 43 reviewed human bromodomain proteins, and a
pChEMBL ≥ 6 filter yields ~9,866 compounds — expect the domain-attribution flag from Prompt 3 to
fire often on these.
