## MODIFIED Requirements

### Requirement: Every statement is traceable

The assessor SHALL NOT make an unsupported claim. Every compound–target assertion, including tier
assignment, binder precedent, motif justification and recurrence, SHALL resolve to one or more current
canonical ledger rows, and the report SHALL render their stable content identifiers. Chemistry-derived
structural alerts and chemical-space availability are not compound–target assay assertions and SHALL
NOT be inserted into the ledger as artificial target evidence; instead each such claim SHALL resolve to
a validated derived record bound to the standardised parent, algorithm/catalogue or service/query version,
and complete source provenance. The report SHALL expose those derived-record identifiers and SHALL apply
a post-render resolver appropriate to each evidence class. Missing, ambiguous, stale, contradictory, or
incomplete evidence SHALL suppress the corresponding factual claim or replace it with the specified
explicit unavailable state; it SHALL NOT be hidden by retaining an uncited statement.

#### Scenario: Unresolvable claims are impossible

- **GIVEN** any claim in the rendered report (tier assignment, binder precedent, motif statement,
  promiscuity statement, structural alert, or vector availability)
- **WHEN** the report is generated
- **THEN** the compound–target claim carries the uniquely resolved current-ledger content keys it derives
  from, or the chemistry/service-derived claim carries its validated reproducible source record, or the
  claim does not appear
- **AND** an unavailable chemical-space service is rendered only as unavailable with a reason, never as
  a factual zero-count or purchasing-feasibility claim
