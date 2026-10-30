Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-target-curation`, `add-chemistry-curation`.

Create the OpenSpec change `add-structure-evidence-mining` for capability
`structure-evidence-mining`.

This is the load-bearing source. The ATAD2 link that validates the whole workflow came from a
structural group deposition, not from a paper or from ChEMBL.

### Requirement: Domain-scoped ligand retrieval
The system SHALL retrieve PDB entries whose polymer entities carry Pfam PF00439, extract every
non-polymer ligand, and compute per-ligand contacts against the bromodomain chain.

### Requirement: Additive exclusion
The system SHALL exclude crystallisation additives, cryoprotectants, polyethylene glycols, buffer
components, ions and cofactors by a maintained list plus a heavy-atom floor, and SHALL record the
exclusion reason rather than dropping the ligand silently.

### Requirement: Pocket contact annotation
The system SHALL record, for each retained ligand, the contacting domain residues within 4.5 Å and
whether the ligand contacts the conserved acetyl-lysine asparagine (the Asn following a Tyr in the
BC loop).

  #### Scenario: Reference structure
  - **GIVEN** PDB entry 5R4Z
  - **WHEN** mining runs
  - **THEN** ligand GWA is retained with nine contacting residues and
    `contacts_kac_asn = true`

### Requirement: Fragment campaign coverage
The system SHALL include group depositions from crystallographic fragment-screening campaigns
(PanDDA-style, e.g. the 5Q/5R/5S/7G/7H/7I series) and SHALL record the campaign identity, because
these carry most of the fragment-sized structural evidence.

### Requirement: Exact-structure lookup across all targets
The system SHALL support a graph-exact structure query returning every PDB entry containing a
given compound, regardless of target class, and SHALL label each hit as bromodomain or
non-bromodomain.

  #### Scenario: The validating case
  - **GIVEN** the standardised structure of hit Plate 4 B5
  - **WHEN** an exact-structure query runs
  - **THEN** 5R4Z is returned and labelled bromodomain (ATAD2)
  - **AND** 5QIA, 5QRT, 5RB0 and 7H2R are returned and labelled non-bromodomain

Use `mcp-structures-interactions` (`pdb_get_structures`, `pdb_get_ligands`) for metadata, the RCSB
Search API for graph-exact chemical queries, and gemmi or RDKit for contact computation on
downloaded mmCIF. `rcsb/rcsb-mcp` (MIT) is the equivalent outside Claude Science.
