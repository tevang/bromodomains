Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-inhouse-screen-ingest`, `add-structure-evidence-mining`, `add-chemotype-matching`, `add-hit-triage-report`, `add-pocket-homology-transfer`.

Create the OpenSpec change `add-validation-harness` for capability `validation-harness`.

A demonstration is not a validation. The system must be tested on a question whose answer was
withheld.

### Requirement: Held-out evidence test
The harness SHALL support removing a named evidence row from the ledger and re-running the full
inference and assessment path to test whether the conclusion is still reached by other routes.

  #### Scenario: ATAD2 held out
  - **GIVEN** the 5R4Z structural row is withheld
  - **WHEN** triage re-runs on hit Plate 4 B5
  - **THEN** the report either reaches the ATAD2 association through other evidence, or states
    that it cannot — and the harness records which

### Requirement: Retrieval versus reasoning is reported
The harness SHALL report, for each conclusion, whether it survives held-out testing, so that
retrieval of a single decisive record is not mistaken for inference.

### Requirement: Transfer calibration is measured, not assumed
The harness SHALL report observed hit-call agreement between the C. albicans and C. auris
orthologue pairs and compare it against the transfer score the homology agent assigns them.

### Requirement: Regression fixtures
The harness SHALL pin the eight disclosed CaBdf1-BD2 hits with their expected tiers as a
regression fixture, and SHALL fail the build if tier assignments change without a recorded reason.

### Requirement: Negative controls
The harness SHALL include compounds with no bromodomain evidence and confirm they remain tier D,
and SHALL include known promiscuous fragments and confirm they are flagged rather than promoted.

Use `self-awareness` (`host.query`) for run introspection if the harness needs to query execution
metadata.
