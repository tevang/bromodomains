## Purpose

Acquire publicly available chemical reaction records for the synthesis of compounds identified as binding any bromodomain in any organism, under explicit source, licence and provenance contracts, and curate them into a reaction dataset for retrosynthesis planning and mechanistic-model input generation. Every curated ligand carries the specific bromodomain domain identities and source organisms it is known to bind. Reported chemistry and generated chemistry are never pooled, and reaction links use either full standardized structural identity or an explicitly qualified connectivity candidate.

## ADDED Requirements

### Requirement: The ligand universe is derived from the ledger and frozen per run

The system SHALL derive the in-scope ligand universe from the append-only evidence ledger and from curated target domains, admitting a compound only where the ledger records measured binding to a curated bromodomain target domain or a structurally resolved complex with one. The universe SHALL be materialised as a versioned, content-addressed snapshot before any corpus query, and every curated reaction SHALL reference that snapshot. The system SHALL NOT widen the universe by fingerprint similarity, substructure expansion, name matching, vendor analogue lists or curator assertion, and SHALL NOT re-derive the universe for any downstream step of the same run. Measured evidence SHALL identify the specific assayed domain or construct mapped to one curated domain and pass the run's recorded evidence filter. Rows flagged `domain_attribution_unverified` and nonspecific assay evidence SHALL be excluded even when the ledger row carries a domain identifier.

Production acquisition SHALL materialize the public evidence ledger and curated target registry from the committed ChEMBL, PubChem and BindingDB manifests and shards, retained domain-resolved structure evidence, and the curated target registry. The run SHALL verify available input manifests, pin all input paths and digests, and record the materialization configuration, inclusion and exclusion counts, and mappings from supporting ledger row identifiers to upstream source records so a reviewer can replay the universe and annotations.

#### Scenario: Assay domain assignment is unverified

- **GIVEN** a public bioactivity row attached to a curated bromodomain identifier with unverified attribution or a nonspecific assay
- **WHEN** the production universe is materialized
- **THEN** the row is excluded as binding evidence and counted with its exclusion reason
- **AND** eligible measurements and retained domain-resolved structures retain their ledger row and upstream record provenance

#### Scenario: Similar compound is not a ligand

- **GIVEN** a compound absent from the ledger whose Morgan fingerprint similarity to a known bromodomain binder is 0.95
- **WHEN** the ligand universe is derived
- **THEN** the compound is not admitted
- **AND** any reaction producing only that compound is not curated as bromodomain chemistry

#### Scenario: Universe snapshot is frozen

- **GIVEN** a run whose ligand-universe snapshot has been materialised
- **WHEN** new binding evidence is appended to the ledger mid-run
- **THEN** the run continues against its frozen snapshot and records the snapshot digest on every output row
- **AND** incorporating the new evidence requires a new run with a new snapshot version

#### Scenario: Confidential hits are excluded from queries

- **GIVEN** in-house unpublished fragment-screen hits present in the ledger
- **WHEN** the ligand universe for corpus querying is derived with `allow_external_egress` at its default
- **THEN** no confidential or unclassified structure, and no connectivity derived from one, is included in any outbound query
- **AND** the exclusion is recorded as an explicit count rather than leaving the hits silently absent

### Requirement: Reaction sources are admitted only under a versioned licensed manifest

The system SHALL admit a reaction corpus only with a manifest recording distribution identity, release or immutable revision, retrieval time and source URI, content digest, and the applicable **data licence or terms**. Supported public sources SHALL include the USPTO text-mined reaction set, the Open Reaction Database, revision-pinned cleaned redistributions of either, Europe PMC open-access experimental sections, and SureChEMBL-indexed patent families. The record-level licence and required attribution or citation SHALL travel with every curated row and every export. A corpus whose digest does not match its manifest SHALL fail closed. The production run SHALL identify the original Lowe USPTO and Open Reaction Database distributions by immutable release or revision, record the hashes and coverage of the specific archives or shards processed, and report any unavailable, failed, unprocessed or omitted distribution, archive or shard as a distinct coverage outcome. A run SHALL distinguish a complete scan of the named inputs, partial coverage and a successful scan with no eligible matches. Shard excerpts or fixture runs SHALL be identified as such.

#### Scenario: Digest mismatch halts ingestion

- **GIVEN** a downloaded corpus archive whose content digest differs from its manifest
- **WHEN** ingestion is attempted
- **THEN** no reaction from that archive is curated
- **AND** the run records a `source_integrity_failed` state naming the expected and observed digests

#### Scenario: Attribution survives export

- **GIVEN** curated reactions drawn from a CC-BY-SA corpus and from a public-domain corpus
- **WHEN** the dataset is exported
- **THEN** each row carries its own licence token and required citation
- **AND** the export manifest lists every distinct source licence with its attribution text

### Requirement: Non-public corpora are refused explicitly

The system SHALL refuse any reaction corpus that is not publicly redistributable, including Reaxys, SciFinder and other CAS products, Pistachio, and any subscription or vendor corpus whose terms forbid redistribution or automated extraction. Refusal SHALL produce a recorded `source_refused` outcome naming the source and the reason. The system SHALL NOT substitute a partial scrape, a cached excerpt, a third-party mirror of a refused corpus, or model-generated chemistry in place of a refused source, and SHALL NOT represent a refused source as containing no bromodomain reactions.

#### Scenario: Subscription corpus requested

- **GIVEN** a run configuration naming a subscription reaction database
- **WHEN** source admission is evaluated
- **THEN** no query is issued and no record is curated from it
- **AND** the run records `source_refused` with the licence reason, distinct from an empty result

### Requirement: Reaction links distinguish full identity from connectivity candidates

Every reaction participant SHALL be standardized exactly once, on entry, through the existing chemistry-curation path, and SHALL NOT be re-standardized downstream. A reaction SHALL be admitted only when a product or a reconstructed-route intermediate matches a ligand-universe member by full standardized InChIKey, or by InChIKey first block where salt, stereochemistry or isotope differences are the only difference. The system SHALL record which comparison matched, both compared identifiers, and the standardization hashes before and after. An InChIKey first-block match SHALL be recorded as an `inchikey_block` candidate linked to the ledger ligand. It SHALL NOT create a binding assertion about the reaction product or intermediate. Fingerprint similarity, maximum common substructure, scaffold identity and name or synonym matching SHALL NOT admit a reaction.

#### Scenario: Stereoisomer of a ligand

- **GIVEN** a reaction whose product differs from a ledger ligand only in a stereocentre
- **WHEN** identity matching runs
- **THEN** the reaction is admitted on a recorded `inchikey_block` match with both full InChIKeys preserved
- **AND** the candidate leaves exact binding evidence on the original ledger ligand

#### Scenario: Scaffold match does not admit

- **GIVEN** a reaction product sharing a ligand's Bemis–Murcko scaffold but differing in two substituents
- **WHEN** identity matching runs
- **THEN** the reaction is not admitted
- **AND** no partial-credit or similarity-tiered admission path exists

### Requirement: Routes are reconstructed to a bounded, recorded depth

The system SHALL reconstruct multi-step routes by expanding recursively from each matched product to its precursors within the admitted corpora, to an explicitly configured maximum depth, and SHALL record for every step a stable route identifier, its position in the route, and its parent product. Expansion SHALL terminate deterministically, SHALL detect and break cycles, and SHALL record depth-limited and unresolved branches as explicit states rather than silently truncating a route. A step reachable only through a non-admitted source SHALL be recorded as a gap. Each link SHALL identify the source records and its basis: documented route order from primary evidence, or corpus-derived precursor/product linkage. Joined corpus steps alone SHALL NOT be labeled a documented route.

#### Scenario: Upstream records come from independent sources

- **GIVEN** an admitted reaction producing a precursor for a matched reaction from another source
- **WHEN** route expansion joins them
- **THEN** the link records the two source records and a corpus-derived basis
- **AND** documented route order requires explicit primary-source evidence

#### Scenario: Cyclic precursor relation

- **GIVEN** corpus records in which compound X is a precursor of Y and Y of X
- **WHEN** route expansion runs
- **THEN** expansion terminates, the cycle is recorded, and no step is emitted twice within one route
- **AND** the route carries a `cycle_detected` note

#### Scenario: Missing upstream step

- **GIVEN** a matched product whose immediate precursor has no admitted reaction forming it
- **WHEN** the route is assembled
- **THEN** the route records an explicit `precursor_unresolved` terminus
- **AND** no reagents, conditions or intermediate structures are invented to close the gap

### Requirement: Every ligand carries its bromodomain identities and source organisms

Every curated ligand SHALL carry one annotation row per supported ligand–domain binding, each recording the **UniProt accession, the bromodomain boundaries, the domain sequence**, the protein name, the **NCBI taxon identifier and scientific organism name taken from UniProt**, the evidence type, and the ledger row identifiers supporting it. A protein-level identifier alone SHALL NOT satisfy the target identity, because the two bromodomains of one protein can be less similar to each other than to a bromodomain in another organism. Multiple domains, multiple proteins and multiple organisms for one ligand SHALL be represented as multiple rows and SHALL NOT be collapsed into a single protein, domain or organism field. Organism SHALL NOT be inferred from free-text assay descriptions. The run SHALL pin the UniProt evidence used for taxonomy by accession, source URI, version or retrieval date, and content digest. An unresolved taxon identifier or name SHALL remain explicitly unknown with a resolution status.

#### Scenario: Ligand binds both domains of one protein

- **GIVEN** a ligand with ledger evidence against BD1 and BD2 of the same protein
- **WHEN** its annotation is written
- **THEN** two rows are emitted with distinct domain boundaries and sequences under the same accession
- **AND** neither row is represented as protein-level binding

#### Scenario: Ligand binds bromodomains in more than one organism

- **GIVEN** a ligand with evidence against a human bromodomain and a fungal bromodomain
- **WHEN** its annotation is written
- **THEN** each row carries its own UniProt accession, domain boundaries and NCBI taxon identifier
- **AND** the export does not present the ligand as single-organism

#### Scenario: Assay text names no organism

- **GIVEN** a ledger row whose assay description does not state an organism
- **WHEN** the organism field is populated
- **THEN** it is taken from the curated target domain's UniProt record
- **AND** an accession that cannot be resolved to a taxon yields an explicit unresolved state, not a guessed organism

### Requirement: Reported and generated chemistry are distinct and never pooled

The system SHALL type every reaction record as a reported compound-specific experimental step, a text-mined corpus record, or a generated elementary step, and SHALL keep the types distinct in storage, aggregation and export. A generated elementary step SHALL record the generator identity and version, its template or rule, and the overall reaction it was expanded from. Reagents, solvent, conditions, stoichiometry and yield SHALL be populated only where the source reports them, and SHALL be explicitly absent otherwise. Reported steps SHALL preserve the source evidence kind, including scheme-only evidence as distinct from an experimental procedure. Any count, statistic or training split that mixes the types SHALL be rejected. Benchmark compatibility records SHALL be distinguishable from curated records and excluded from curated counts, model inputs and splits.

#### Scenario: Archival benchmark includes a series-level reaction

- **GIVEN** the ten legacy Hewings and PFI-1 steps including B3alt
- **WHEN** the benchmark compatibility artifact and curated dataset are regenerated
- **THEN** compatibility preserves all ten archival records, with B3alt marked as the benchmark's PFI-1 instantiation of a reported series-level alternative
- **AND** B3alt has no curated PFI-1 record without independent compound-specific primary evidence
- **AND** the curated B1 step retains its scheme evidence with absent procedure and yield
- **AND** the A6 link from the product encoded with unspecified stereochemistry to the stereospecific 3SVG ligand retains first-block-only provenance

#### Scenario: Yield is not reported

- **GIVEN** a text-mined record with no yield in its source
- **WHEN** the record is curated
- **THEN** the yield field is explicitly absent
- **AND** no default, imputed or series-typical yield is written

#### Scenario: Pooled count is rejected

- **GIVEN** a request for one reaction count over reported procedures and generated elementary steps together
- **WHEN** the count is produced
- **THEN** the counts are reported per record type
- **AND** a single pooled figure is refused

### Requirement: The dataset is append-only, replayable and leakage-controlled

The reaction store SHALL be append-only with atomic durable writes, deterministic logical record identifiers, and a manifest recording schema version, per-type record counts, per-source licence, retrieval dates and content digests verified against the shards. Replaying an identical acquisition SHALL be idempotent. Every record SHALL carry its source corpus, publication or patent identifier, year, matched ligand identity and ligand-universe snapshot digest, with explicitly unknown source metadata where absent. For a requested evaluation split, the system SHALL identify each named training distribution by pinned inputs and check both original source-record identity and versioned canonical overall-reaction identity. It SHALL record the overlap basis and matched training records. When incomplete training inputs or unresolvable reaction identity prevent a conclusion, it SHALL report unresolved overlap, and exclude those candidates as well as confirmed overlaps from a split claimed disjoint.

#### Scenario: Replay adds nothing

- **GIVEN** a completed acquisition run
- **WHEN** the identical run is replayed against unchanged pinned sources
- **THEN** no duplicate record is appended and the manifest digests are unchanged

#### Scenario: Evaluation route also in the training corpus

- **GIVEN** a bromodomain route whose steps also appear in the USPTO corpus used to train a model
- **WHEN** an evaluation split is requested
- **THEN** the overlap is reported per record with its corpus, identifier and match basis
- **AND** a duplicate under a different source identifier is detected through canonical overall-reaction identity
- **AND** the evaluation split excludes records with confirmed overlap or unresolved status

### Requirement: Export formats are explicit and model-ready without claiming model results

The system SHALL export the curated dataset as a per-step tabular file carrying reactant and product SMILES, record type, reagents, solvent, conditions, reported yield, route identifier and position, compound identifiers, source location and licence; a route-grouped structured file; and the ligand annotation table of domain identities and organisms. Where an export targets a mechanistic model input format, the system SHALL state the format and the generator used and SHALL NOT assert any trained-model performance, coverage or benchmark result as part of dataset curation.

#### Scenario: Mechanistic input export

- **GIVEN** curated overall reactions exported for mechanistic elementary-step generation
- **WHEN** the export is written
- **THEN** it records the target format, the generator identity and version, and the records that failed generation with their reasons
- **AND** it makes no claim about model accuracy on the exported set
