# evidence-ledger Specification (delta)

## Purpose

Extend the provenance-kind vocabulary so bioactivity mining can cite PubChem assay IDs
and BindingDB identifiers with the same rigour as existing provenance kinds.

## MODIFIED Requirements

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
