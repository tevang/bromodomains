Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-target-curation`, `add-chemistry-curation`.

Create the OpenSpec change `add-inhouse-screen-ingest` for capability `inhouse-screen-ingest`.

This is the highest-value, lowest-ambiguity source in the project. The screen covers roughly 900
DSI-poised fragments (Enamine) against four bromodomains: CaBdf1-BD1 and BD2 from Candida albicans
and from Candida auris. MiniFrag screening of human BAZ2B, CBP, PCAF and ATAD2 is at an early
stage. Screening is done as mixtures of four, deconvoluted on a mixture hit, read mostly by
15N-HSQC with TSA as an orthogonal method.

### Requirement: Full library ingest including non-hits
The system SHALL ingest the complete screened library, not only the hits, and SHALL write every
screened compound-domain pair as a ledger row.

  #### Scenario: Negatives are available for query
  - **GIVEN** a 900-compound library screened against CaBdf1-BD2 with 8 reported hits
  - **WHEN** ingest completes
  - **THEN** the ledger holds ~900 rows for that domain, roughly 892 with outcome `inactive` and
    evidence_type `direct_measurement`
  - **AND** none of them is typed `library_implied_inactive`, which is reserved for literature

### Requirement: Observable and threshold recorded
The system SHALL record the per-fragment weighted chemical shift perturbation in ppm, the cutoff
applied, the experiment type, mixture membership, and whether the result is pre- or
post-deconvolution.

  #### Scenario: Mixture hit not yet deconvoluted
  - **GIVEN** a mixture of four fragments showing perturbation above cutoff
  - **WHEN** the mixture is ingested before deconvolution
  - **THEN** four rows are written with outcome `inconclusive` and a shared mixture_id, and none
    is recorded as active

### Requirement: Affinity and ligand efficiency
The system SHALL store measured KD with its uncertainty where available and SHALL compute ligand
efficiency as |ΔG| / heavy-atom count from the measured KD.

  #### Scenario: Known reference value
  - **GIVEN** fragment 11D6 with KD 1.138 ± 0.124 mM and 14 heavy atoms
  - **WHEN** ligand efficiency is computed at 298.15 K
  - **THEN** the value is 0.287 ± 0.005 kcal/mol per heavy atom

### Requirement: Confidential by default
Compounds ingested from in-house screens SHALL be marked confidential, and any capability that
would transmit them to an external service SHALL refuse unless `allow_external_egress` is true.

Use `pdf-explore` to parse screening reports and plate tables.
