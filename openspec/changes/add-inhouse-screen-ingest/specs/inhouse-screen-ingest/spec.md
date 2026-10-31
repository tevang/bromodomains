# inhouse-screen-ingest Specification (delta)

## Purpose

Batch ingest of complete in-house NMR fragment-screening campaigns — hits and non-hits
alike, mixture- and deconvolution-aware — into the append-only evidence ledger, with
in-house compounds marked confidential and protected from external egress.

## ADDED Requirements

### Requirement: Full library ingest including non-hits

The system SHALL ingest the complete screened library, not only the hits, and SHALL write
every screened compound-domain pair as a ledger row.

#### Scenario: Negatives are available for query

- **GIVEN** a 900-compound library screened against CaBdf1-BD2 with 8 reported hits
- **WHEN** ingest completes
- **THEN** the ledger holds ~900 rows for that domain, roughly 892 with outcome `inactive`
  and evidence_type `direct_measurement`
- **AND** none of them is typed `library_implied_inactive`, which is reserved for
  literature

### Requirement: Observable and threshold recorded

The system SHALL record the per-fragment weighted chemical shift perturbation in ppm, the
cutoff applied, the experiment type, mixture membership, and whether the result is pre- or
post-deconvolution.

#### Scenario: Mixture hit not yet deconvoluted

- **GIVEN** a mixture of four fragments showing perturbation above cutoff
- **WHEN** the mixture is ingested before deconvolution
- **THEN** four rows are written with outcome `inconclusive` and a shared mixture_id, and
  none is recorded as active

### Requirement: Affinity and ligand efficiency

The system SHALL store measured KD with its uncertainty where available and SHALL compute
ligand efficiency as |ΔG| / heavy-atom count from the measured KD.

#### Scenario: Known reference value

- **GIVEN** fragment 11D6 with KD 1.138 ± 0.124 mM and 14 heavy atoms
- **WHEN** ligand efficiency is computed at 298.15 K
- **THEN** the value is 0.287 ± 0.005 kcal/mol per heavy atom

### Requirement: Confidential by default

Compounds ingested from in-house screens SHALL be marked confidential, and any capability
that would transmit them to an external service SHALL refuse unless
`allow_external_egress` is true.

#### Scenario: Egress refusal for a confidential hit

- **GIVEN** a compound ingested from the in-house DSI-poised screen
- **WHEN** some capability attempts to send that compound (or a structure derived from it)
  to an external service without setting `allow_external_egress`
- **THEN** the transmission is refused with an error identifying the confidential compound,
  and no data leaves the project

#### Scenario: Public compounds are not blocked

- **GIVEN** a compound present only in public catalogues (no in-house provenance)
- **WHEN** a capability queries an external service about it
- **THEN** no confidentiality refusal occurs
