Prerequisite changes (assume already implemented and archived): `bootstrap-openspec-project`, `add-evidence-ledger`.

Create the OpenSpec change `add-target-curation` for capability `target-curation`.

Resolving targets correctly is the one mistake that cannot be fixed downstream.

### Requirement: Domain-level target keys
The system SHALL resolve every target mention to a UniProt accession and to explicit bromodomain
boundaries from InterPro IPR001487 / Pfam PF00439, and SHALL emit one target_domain_id per domain
occurrence rather than one per protein.

  #### Scenario: Two-domain protein
  - **GIVEN** UniProt Q5A4W8 (CaBdf1, Candida albicans)
  - **WHEN** target curation runs
  - **THEN** two target_domain_ids are emitted, 206-317 and 383-494, each carrying its own
    domain sequence

### Requirement: Construct versus domain
The system SHALL record the assayed construct boundaries separately from the annotated domain
boundaries when a source reports them, and SHALL flag rows where the construct does not span the
annotated domain.

### Requirement: Multi-domain attribution is flagged
The system SHALL flag any bioactivity record whose target is a multi-domain protein and whose
assay does not identify which domain was measured, and SHALL set its confidence accordingly.

  #### Scenario: Ambiguous ChEMBL endpoint
  - **GIVEN** a ChEMBL activity against a protein that contains a bromodomain and other domains
  - **WHEN** the assay description does not name the measured domain
  - **THEN** the record enters the ledger with a `domain_attribution_unverified` flag

Use the Claude Science connectors `mcp-protein-annotation` (`get_domain_architecture`,
`get_interpro_entry`) and `mcp-genes-ontologies` (`get_uniprot_entries`). Seed the target table
with the 43 reviewed human bromodomain proteins (59 domains), CaBdf1 (Q5A4W8), the C. auris
orthologue (A0AAW0VEM6) and S. cerevisiae Bdf1 (P35817).
