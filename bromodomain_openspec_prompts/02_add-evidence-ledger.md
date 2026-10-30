Prerequisite changes (assume already implemented and archived): `bootstrap-openspec-project`.

Create the OpenSpec change `add-evidence-ledger` for capability `evidence-ledger`.

This is the contract every other agent reads and writes. Build it first; everything else can be
rebuilt around it.

Encode these requirements, each with scenarios:

### Requirement: Canonical evidence row
The ledger SHALL store one row per (compound, target domain, assay, outcome) assertion, with
fields: compound_id (InChIKey of the standardised parent), target_domain_id
(`<UniProt>:<start>-<end>`), target_sequence (the domain sequence itself), assay (method and
observable, e.g. 15N-HSQC CSP, STD, CPMG, TSA, ITC, crystallographic pose), outcome
(active | inactive | inconclusive), value and units, measured_on (the domain actually assayed,
which MAY differ from the domain the row asserts about), transfer_distance, evidence_type
(direct_measurement | library_implied_inactive | structural_pose | inferred_by_homology),
confidence with a recorded reason, provenance (DOI, PDB ID, ChEMBL activity ID, or internal plate
and well), and the writing agent plus run_id.

  #### Scenario: Inference is distinguishable from measurement
  - **GIVEN** a row asserting activity against human ATAD2 BD derived from a measurement on
    CaBdf1-BD2
  - **WHEN** the row is written
  - **THEN** evidence_type is `inferred_by_homology`, measured_on names the CaBdf1-BD2 domain,
    and transfer_distance is populated
  - **AND** a query filtered to evidence_type = direct_measurement excludes it

### Requirement: Continuous observables are preserved
The ledger SHALL store the continuous observable and the threshold in force at the time of the
call, and MUST NOT store a binary hit call as the only representation of an NMR screening result.

  #### Scenario: Threshold is re-applied after the fact
  - **GIVEN** fragments scored by chemical shift perturbation with a 0.04 ppm cutoff
  - **WHEN** an analyst re-queries at a 0.03 ppm cutoff
  - **THEN** the ledger returns the revised active set without re-ingesting the raw data

### Requirement: Inactives are first-class
The ledger SHALL represent "tested and did not bind" distinctly from "never tested", and SHALL
refuse to pool library_implied_inactive rows with direct_measurement inactives in any aggregate it
serves.

### Requirement: Append-only with supersession
The ledger SHALL NOT delete rows. A row contradicted by better evidence SHALL be marked superseded
with a pointer to the superseding row, so that later runs can see the conflict existed.

### Requirement: Provenance is mandatory
The ledger SHALL reject any row lacking provenance or a writing agent identity.

Implementation notes for `design.md`: follow SABLE's persistence shape (Postgres plus Alembic
migrations, run records, audit trail) rather than inventing one; a SQLite file is acceptable for
the first milestone, as AgenticMedChem does. Provide a thin Python API (`append`, `query`,
`supersede`) and a schema-validation function. No agent logic in this change.
