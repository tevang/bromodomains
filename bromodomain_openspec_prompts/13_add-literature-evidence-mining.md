Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-target-curation`, `add-chemistry-curation`, `add-agent-orchestration`.

Create the OpenSpec change `add-literature-evidence-mining` for capability
`literature-evidence-mining`.

Build this last and scope it narrowly. The strongest published system for this exact task,
BioMiner, reports a biotriplet extraction F1 of 0.32 on its own benchmark. Treat that as the
ceiling and design for human review, not autonomy.

### Requirement: Extraction is delegated to a validated engine
The system SHALL use an existing extraction engine (BioMiner, `jiaxianyan/BioMiner`, MIT; or an
OCSR ensemble in the manner of MARCUS, `Kohulan/MARCUS`, MIT) rather than a bespoke extractor, and
SHALL record the engine and version on every extracted record.

### Requirement: No unverified structure enters the ledger
Every extracted structure SHALL be cross-referenced against a chemical database (PubChem, ChEMBL)
or validated by a second OCSR engine before it is written, and SHALL otherwise be held in a review
queue.

  #### Scenario: OCSR disagreement
  - **GIVEN** two OCSR engines returning different SMILES for one depiction
  - **THEN** neither is written to the ledger and the depiction enters the review queue

### Requirement: Library-implied inactives are typed and conditioned
The system MAY infer inactives from "screened library minus reported hits" only when the library
is explicitly identified and the assay's detection limit is recorded, SHALL type such rows
`library_implied_inactive`, and SHALL attach the detection limit to each.

  #### Scenario: Unidentified library
  - **GIVEN** a paper reporting hits from an unnamed in-house library
  - **THEN** no inactives are inferred

### Requirement: Human-in-the-loop review gate
Extracted records SHALL require human confirmation before reaching confidence levels that the
assessor will cite as primary evidence.

### Requirement: Citation integrity
The system SHALL NOT emit a citation it has not retrieved, and SHALL check retraction status.

Load the `literature-review` skill — it is the house discipline for grounding claims, avoiding
fabricated citations, handling retractions and calibrating confidence — plus `mcp-pubmed`,
`mcp-literature` (OpenAlex, arXiv), `mcp-biorxiv` and `pdf-explore`. For patents, note that no
patent-chemistry connector is installed in this Claude Science catalogue;
`Augmented-Nature/SureChEMBL-MCP-Server` is the available option and requires attribution, and
`dahuilangda/BioChemInsight` (MIT) handles patent structure-activity extraction specifically.
