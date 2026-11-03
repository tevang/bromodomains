# evidence-ledger Specification

## Purpose
Append-only store of compound–target domain–assay–outcome assertions that every agent in the
bromodomain triage workflow reads from and writes to; agents communicate only through this
ledger, never by passing prose to each other.

## Requirements

### Requirement: Canonical evidence row

The ledger SHALL store one row per (compound, target domain, assay, outcome) assertion, with
fields: compound_id (InChIKey of the standardised parent), target_domain_id
(`<UniProt>:<start>-<end>`), target_sequence (the domain sequence itself), assay (method and
observable, e.g. 15N-HSQC CSP, STD, CPMG, TSA, ITC, crystallographic pose), outcome
(active | inactive | inconclusive), value and units, measured_on (the domain actually assayed,
which MAY differ from the domain the row asserts about), transfer_distance, evidence_type
(direct_measurement | library_implied_inactive | structural_pose | inferred_by_homology),
confidence with a recorded reason, provenance (DOI, PDB ID, ChEMBL activity ID, or internal
plate and well), and the writing agent plus run_id.

#### Scenario: Inference is distinguishable from measurement

- **GIVEN** a row asserting activity against human ATAD2 BD derived from a measurement on
  CaBdf1-BD2
- **WHEN** the row is written
- **THEN** evidence_type is `inferred_by_homology`, measured_on names the CaBdf1-BD2 domain,
  and transfer_distance is populated
- **AND** a query filtered to evidence_type = direct_measurement excludes it

### Requirement: Continuous observables are preserved

The ledger SHALL store the continuous observable and the threshold in force at the time of the
call, and MUST NOT store a binary hit call as the only representation of an NMR screening
result.

#### Scenario: Threshold is re-applied after the fact

- **GIVEN** fragments scored by chemical shift perturbation with a 0.04 ppm cutoff
- **WHEN** an analyst re-queries at a 0.03 ppm cutoff
- **THEN** the ledger returns the revised active set without re-ingesting the raw data

### Requirement: Inactives are first-class

The ledger SHALL represent "tested and did not bind" distinctly from "never tested", and SHALL
refuse to pool library_implied_inactive rows with direct_measurement inactives in any aggregate
it serves.

#### Scenario: Library-implied inactives do not dilute measured inactives

- **GIVEN** a compound with direct_measurement inactive rows from an in-house screen and
  library_implied_inactive rows from a vendor catalogue
- **WHEN** an aggregate or summary of inactive evidence is requested
- **THEN** the two evidence_type classes are returned as separate counts and are never pooled
  into a single "inactive" figure

### Requirement: Append-only with supersession

The ledger SHALL NOT delete rows. A row contradicted by better evidence SHALL be marked
superseded with a pointer to the superseding row, so that later runs can see the conflict
existed.

#### Scenario: Superseded rows remain visible as history

- **GIVEN** a row asserting fragment F is active against domain D, later contradicted by a
  higher-quality measurement of the same assertion
- **WHEN** the newer row is appended and supersedes the older row
- **THEN** the older row is still retrievable, is marked superseded, points to the newer row,
  and default queries exclude it from current-best evidence

### Requirement: Provenance is mandatory

The ledger SHALL reject any row lacking provenance or a writing agent identity.

The provenance vocabulary additionally admits `pubchem_aid` (bare numeric PubChem assay
ID, format `^[0-9]+$`) and `bindingdb_id` (BindingDB monomer ID `BDBM` prefix, format
`^BDBM[0-9]+([#:]\S+)?$` — the optional `#` discriminant carries the affinity type and/or
the publication reference such as `#doi:…`/`#pmid:…` so distinct reports of the same
compound stay distinct); both identifier formats are checked at write time.

#### Scenario: Rows without provenance are rejected

- **GIVEN** a row that has no provenance field (no DOI, PDB ID, ChEMBL activity ID,
  PubChem assay ID, BindingDB identifier, or internal plate and well) or no writing
  agent plus run_id
- **WHEN** the row is submitted for appending
- **THEN** the append fails with a validation error naming the missing fields and no row
  is stored
