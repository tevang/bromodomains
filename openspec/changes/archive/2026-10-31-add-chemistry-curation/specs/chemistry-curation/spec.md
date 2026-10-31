# chemistry-curation Specification (delta)

## Purpose

Single standardisation point for every incoming chemical structure, assigning the InChIKey of
the standardised parent as compound identity; retains source forms and library provenance,
protects stereochemistry, and records structural alerts as advisory flags.

## ADDED Requirements

### Requirement: Single standardisation point

The system SHALL standardise every incoming structure once — salt stripping, charge
neutralisation, tautomer canonicalisation, largest-fragment selection — and SHALL assign the
InChIKey of the standardised parent as compound_id.

#### Scenario: Same compound from two sources

- **GIVEN** the same fragment arriving from a vendor catalogue as a hydrochloride and from
  the PDB as the free base
- **WHEN** both are curated
- **THEN** they resolve to one compound_id, and both source forms are retained as aliases

#### Scenario: Downstream code never re-standardises

- **GIVEN** a compound already present in the registry
- **WHEN** any capability registers the same parent structure via a different source form
  (salt, tautomer, or protonation variant)
- **THEN** the existing compound_id is returned and no new compound record is created

### Requirement: Stereochemistry is never silently lost

The system SHALL record the count of assigned and unassigned stereocentres before and after
standardisation and SHALL fail the record if assigned stereocentres are dropped.

#### Scenario: Dropped stereocentre fails the registration

- **GIVEN** an input structure with one assigned stereocentre whose assignment does not
  survive standardisation
- **WHEN** the structure is curated
- **THEN** the registration fails with an error naming the input and the before/after counts,
  and no registry entry is created

#### Scenario: Preserved stereochemistry is recorded

- **GIVEN** an input structure with assigned and unassigned stereocentres that all survive
  standardisation
- **WHEN** the structure is curated
- **THEN** the registry stores the before and after counts for assigned and unassigned
  stereocentres alongside the compound

### Requirement: Library provenance

The system SHALL record which library or catalogue each compound came from, including the
plate and well for in-house compounds, because library membership is what makes a non-hit
interpretable as an inactive.

#### Scenario: In-house registration requires plate and well

- **GIVEN** an in-house compound submitted without plate or well information
- **WHEN** it is registered
- **THEN** registration fails with a validation error naming the missing provenance fields

#### Scenario: Provenance makes a non-hit interpretable

- **GIVEN** a fragment registered as a member of the in-house DSI-poised library, plate P7,
  well E6
- **WHEN** a screening campaign later reports no binding for that compound
- **THEN** the registry still exposes library, plate, and well for that compound_id, so the
  non-hit can be read as a tested inactive rather than an untested compound

### Requirement: Alert annotation is advisory at fragment size

The system SHALL annotate structural alerts (PAINS A/B/C, BRENK, NIH, ChEMBL sets) and SHALL
record them as flags with the catalogue name, and SHALL NOT remove compounds on the basis of
a PAINS match alone at molecular weight below 300 Da.

#### Scenario: Fragment-sized PAINS match stays in the library

- **GIVEN** a fragment of molecular weight below 300 Da that matches a PAINS-A alert
- **WHEN** it is curated
- **THEN** it remains registered, and the registry records an alert flag naming the PAINS-A
  catalogue and the matched filter

#### Scenario: Alerts are recorded per catalogue

- **GIVEN** a compound matching alerts from two different catalogues
- **WHEN** the alerts are annotated
- **THEN** both flags are stored, each carrying its catalogue name and matched filter name
