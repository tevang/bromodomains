Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-chemistry-curation`, `add-structure-evidence-mining`.

Create the OpenSpec change `add-promiscuity-assessment` for capability `promiscuity-assessment`.

### Requirement: Cross-campaign recurrence is quantified as a liability
The system SHALL count, for each compound, the number of distinct unrelated target classes in
which it has been observed bound, and SHALL present that count as a promiscuity liability rather
than as supporting evidence.

  #### Scenario: Frequent fragment binder
  - **GIVEN** a fragment observed in five PDB entries spanning a viral non-structural protein, a
    tubulin-tyrosine ligase, a GEF, an E3 ligase and a nucleoprotein
  - **THEN** the compound carries a promiscuity flag naming those classes

### Requirement: Aggregation and reactivity screening
The system SHALL apply aggregation-risk and reactive-group filters and SHALL report them with the
catalogue name and the matching substructure.

### Requirement: Availability of the growth vector
The system SHALL report, for each proposed growth vector, how many purchasable analogues exist,
and SHALL distinguish catalogue availability from make-on-demand space.

  #### Scenario: Vector with no analogues
  - **GIVEN** a growth vector whose enumerated analogues have no purchasable matches
  - **THEN** the vector is reported as synthesis-required, with that stated in the dossier

Use `mcp-zinc` (ZINC22 / CartBlanche22 supplier resolution and similarity search) for availability.
Use `datamol-io/medchem` for the alert catalogues. Keep confidential structures local: ZINC
similarity queries on unpublished hits require `allow_external_egress`.
