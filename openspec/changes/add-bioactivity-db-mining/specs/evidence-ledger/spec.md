# evidence-ledger Specification (delta)

## Purpose

Extend the provenance-kind vocabulary so bioactivity mining can cite PubChem assay IDs
and BindingDB identifiers with the same rigour as existing provenance kinds.

## MODIFIED Requirements

### Requirement: Provenance is mandatory

The ledger SHALL reject any row lacking provenance or a writing agent identity.

#### Scenario: Rows without provenance are rejected

- **GIVEN** a row that has no provenance field (no DOI, PDB ID, ChEMBL activity ID,
  PubChem assay ID, BindingDB identifier, or internal plate and well) or no writing
  agent plus run_id
- **WHEN** the row is submitted for appending
- **THEN** the append fails with a validation error naming the missing fields and no row
  is stored
