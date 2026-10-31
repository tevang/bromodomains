# structure-evidence-mining Specification (delta)

## Purpose

Mine PDB structural evidence for bromodomain-ligand binding: retrieve domain-scoped ligand
complexes, exclude crystallisation addends with recorded reasons, annotate pocket contacts
(including the conserved acetyl-lysine asparagine), cover fragment-screening campaigns,
and answer graph-exact compound lookups across all of the PDB.

## ADDED Requirements

### Requirement: Domain-scoped ligand retrieval

The system SHALL retrieve PDB entries whose polymer entities carry Pfam PF00439, extract
every non-polymer ligand, and compute per-ligand contacts against the bromodomain chain.

#### Scenario: Bromodomain entries yield ligand-contact records

- **GIVEN** the set of public PDB entries containing a PF00439 bromodomain polymer
- **WHEN** mining runs
- **THEN** every entry's non-polymer ligands are enumerated and, for ligands retained after
  exclusion, a record exists containing the entry identifier, the ligand identity, the
  bromodomain chain, and the per-ligand contacting residues of the domain

### Requirement: Additive exclusion

The system SHALL exclude crystallisation additives, cryoprotectants, polyethylene glycols,
buffer components, ions and cofactors by a maintained list plus a heavy-atom floor, and
SHALL record the exclusion reason rather than dropping the ligand silently.

#### Scenario: Excluded additive leaves an audit trail

- **GIVEN** a bromodomain complex crystallised with a buffer component and an ion as
  non-polymer entities
- **WHEN** mining processes the entry
- **THEN** those ligands are marked excluded with a recorded reason (list membership or
  heavy-atom floor, as applicable), and they never appear among the retained ligands

### Requirement: Pocket contact annotation

The system SHALL record, for each retained ligand, the contacting domain residues within
4.5 Å and whether the ligand contacts the conserved acetyl-lysine asparagine (the Asn
following a Tyr in the BC loop).

#### Scenario: Reference structure

- **GIVEN** PDB entry 5R4Z
- **WHEN** mining runs
- **THEN** ligand GWA is retained with nine contacting residues and
  `contacts_kac_asn = true`

### Requirement: Fragment campaign coverage

The system SHALL include group depositions from crystallographic fragment-screening
campaigns (PanDDA-style, e.g. the 5Q/5R/5S/7G/7H/7I series) and SHALL record the campaign
identity, because these carry most of the fragment-sized structural evidence.

#### Scenario: Campaign identity is recorded on fragment depositions

- **GIVEN** a group deposition entry from a crystallographic fragment-screening campaign
  in the PF00439 retrieval set
- **WHEN** its ligands are mined
- **THEN** each resulting ligand record carries a campaign identity field that identifies
  the fragment campaign the entry belongs to

### Requirement: Exact-structure lookup across all targets

The system SHALL support a graph-exact structure query returning every PDB entry
containing a given compound, regardless of target class, and SHALL label each hit as
bromodomain or non-bromodomain.

#### Scenario: The validating case

- **GIVEN** the standardised structure of hit Plate 4 B5
- **WHEN** an exact-structure query runs
- **THEN** 5R4Z is returned and labelled bromodomain (ATAD2)
- **AND** 5QIA, 5QRT, 5RB0 and 7H2R are returned and labelled non-bromodomain
