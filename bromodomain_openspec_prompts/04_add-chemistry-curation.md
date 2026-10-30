Prerequisite changes (assume already implemented and archived): `bootstrap-openspec-project`, `add-evidence-ledger`.

Create the OpenSpec change `add-chemistry-curation` for capability `chemistry-curation`.

### Requirement: Single standardisation point
The system SHALL standardise every incoming structure once — salt stripping, charge
neutralisation, tautomer canonicalisation, largest-fragment selection — and SHALL assign the
InChIKey of the standardised parent as compound_id.

  #### Scenario: Same compound from two sources
  - **GIVEN** the same fragment arriving from a vendor catalogue as a hydrochloride and from the
    PDB as the free base
  - **WHEN** both are curated
  - **THEN** they resolve to one compound_id, and both source forms are retained as aliases

### Requirement: Stereochemistry is never silently lost
The system SHALL record the count of assigned and unassigned stereocentres before and after
standardisation and SHALL fail the record if assigned stereocentres are dropped.

### Requirement: Library provenance
The system SHALL record which library or catalogue each compound came from, including the plate
and well for in-house compounds, because library membership is what makes a non-hit interpretable
as an inactive.

### Requirement: Alert annotation is advisory at fragment size
The system SHALL annotate structural alerts (PAINS A/B/C, BRENK, NIH, ChEMBL sets) and SHALL
record them as flags with the catalogue name, and SHALL NOT remove compounds on the basis of a
PAINS match alone at molecular weight below 300 Da.

Use `datamol-io/medchem` (Apache-2.0) and RDKit `FilterCatalog` rather than writing matchers.
Install `K-Dense-AI/drug-discovery-agent-skills` (MIT) for the rdkit/datamol/medchem skill layer;
this Claude Science installation ships no cheminformatics skill of its own.
