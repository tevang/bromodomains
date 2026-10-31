# target-curation Specification (delta)

## Purpose

UniProt-anchored curation of bromodomain targets with explicit domain boundaries and
sequences; one row per domain occurrence — the identity service every other capability
consults before writing target-bearing rows to the ledger.

## ADDED Requirements

### Requirement: Domain-level target keys

The system SHALL resolve every target mention to a UniProt accession and to explicit
bromodomain boundaries from InterPro IPR001487 / Pfam PF00439, and SHALL emit one
target_domain_id per domain occurrence rather than one per protein.

#### Scenario: Two-domain protein

- **GIVEN** UniProt Q5A4W8 (CaBdf1, *Candida albicans*)
- **WHEN** target curation runs
- **THEN** two target_domain_ids are emitted, 206-317 and 383-494, each carrying its own
  domain sequence

### Requirement: Construct versus domain

The system SHALL record the assayed construct boundaries separately from the annotated domain
boundaries when a source reports them, and SHALL flag rows where the construct does not span
the annotated domain.

#### Scenario: Truncated construct is flagged

- **GIVEN** a source reporting an assay performed on a construct spanning residues 220-400
  for a target whose annotated bromodomain is 206-317
- **WHEN** the construct is curated against the target table
- **THEN** the construct record is stored with its own boundaries and is flagged
  `construct_does_not_span_domain`, because residues 206-219 of the annotated domain are
  missing from the construct

### Requirement: Multi-domain attribution is flagged

The system SHALL flag any bioactivity record whose target is a multi-domain protein and whose
assay does not identify which domain was measured, and SHALL set its confidence accordingly.

#### Scenario: Ambiguous ChEMBL endpoint

- **GIVEN** a ChEMBL activity against a protein that contains a bromodomain and other domains
- **WHEN** the assay description does not name the measured domain
- **THEN** the record enters the ledger with a `domain_attribution_unverified` flag
