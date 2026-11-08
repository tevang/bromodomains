# promiscuity-assessment Specification

## Purpose

Quantify observed cross-target recurrence as a liability, expose aggregation and reactive-group
alerts with their actual substructure matches, and report growth-vector purchasing feasibility
without confusing unavailable chemical-space data with an empty result.

## Requirements

### Requirement: Observed-binding evidence retains target and class identity

The system SHALL represent each non-bromodomain exact-lookup occurrence as a provenance-complete
public observation containing the standardised compound identity, PDB and CCD identities, a selected
polymer entity, UniProt accession, explicit target boundaries and exact observed target sequence,
versioned target-class assignment, and retrieval/source provenance. The selected target identity
SHALL be derived from a recorded PDB-to-UniProt sequence alignment rather than guessed from the entry
title or the length of the deposited construct. A compound/CCD mismatch, ambiguous selected target,
missing alignment, multiple incompatible alignments, or inconsistent target sequence SHALL make the
observation invalid and prevent it from contributing to recurrence. Valid observations SHALL be
replayed into the append-only ledger as direct structural observations, and SHALL NOT become direct
bromodomain evidence merely because they use structural evidence.

#### Scenario: Public observation has auditable target identity

- **GIVEN** the exact lookup records a compound in a non-bromodomain PDB entry
- **WHEN** the public metadata identify the ligand CCD, selected polymer entity and one contiguous
  SIFTS/UniProt-aligned interval
- **THEN** the observation carries the corresponding compound ID, target domain ID and exact aligned
  sequence and is replayed as a structural observation with its PDB provenance
- **AND** removal or contradiction of the CCD or sequence mapping prevents recurrence aggregation

### Requirement: Cross-campaign recurrence is quantified as a liability

The system SHALL count, for each compound, the number of distinct unrelated target classes in which
valid observations show it bound, using a versioned class mapping that collapses aliases and repeated
observations of the same class. Target-class count SHALL be distinct from PDB-entry count and campaign
count, although those counts MAY be retained as separately labelled context. The system SHALL present
the class count and class names as a promiscuity liability, flag recurrence at three or more distinct
unrelated classes, and SHALL NOT use recurrence to raise an evidence tier or otherwise treat it as
support for selective bromodomain binding.

#### Scenario: Frequent fragment binder

- **GIVEN** a fragment observed in five PDB entries spanning a viral non-structural protein, a
  tubulin-tyrosine ligase, a GEF, an E3 ligase and a nucleoprotein
- **THEN** its distinct unrelated observed-bound target-class count is five
- **AND** it carries a promiscuity liability naming those five classes with links to the contributing
  structural observations rather than treating the five appearances as tier-A support

#### Scenario: Repeated observations of one class do not inflate recurrence

- **GIVEN** several valid PDB observations of one compound assigned to the same versioned target class
- **WHEN** recurrence is assessed
- **THEN** the entry count records every observation but the distinct unrelated class count remains one
- **AND** the three-class liability flag is not set

### Requirement: Aggregation and reactivity screening reports actual matches

The system SHALL apply maintained `datamol-io/medchem` catalogues selected for PAINS/frequent-hitter/
aggregation-risk and reactive/unstable-group screening to the standardised parent structure. Every
match SHALL be retained and reported with its risk category, catalogue name, catalogue/filter entry,
matched atom indices, and the canonical SMILES of the matched substructure. Multiple matches SHALL NOT
be collapsed into catalogue names alone, and the output SHALL record the medchem and catalogue/fingerprint
versions needed to reproduce it. These alerts SHALL be advisory liabilities and SHALL NOT be promoted
to experimental proof of aggregation, reactivity, selectivity, or binding.

#### Scenario: A matched alert retains its substructure

- **GIVEN** a standardised compound matching a maintained reactive-group or aggregation-risk catalogue
- **WHEN** the alert screen runs
- **THEN** the result names the risk category, catalogue and filter entry and contains the exact matched
  atom indices and a non-empty canonical matched-substructure SMILES
- **AND** the dossier distinguishes that structural warning from an observed experimental outcome

### Requirement: Growth-vector analogue availability is enumerated and separated by space

For each proposed growth vector the system SHALL define a reproducible analogue-enumeration query using
ZINC22/CartBlanche22 similarity search and supplier resolution through the `mcp-zinc` service boundary.
The query record SHALL bind the vector identity, public similarity seed identity, exact query parameters
(including similarity rule and limits), requested availability spaces, response completeness, and
retrieval provenance. A purchasable analogue SHALL be a distinct standardised parent other than the seed,
with at least one resolved current supplier offer. The system SHALL report separate counts for physical
catalogue availability and make-on-demand space, the distinct union and any overlap, and the supplier
identifiers supporting those counts. Duplicate candidate records or multiple suppliers for one compound
SHALL NOT inflate compound counts, and analogues with unresolved structure or supplier state SHALL NOT
be silently discarded from an otherwise complete result.

#### Scenario: Catalogue and make-on-demand results remain distinct

- **GIVEN** a fully returned vector analogue set containing two distinct supplier-resolved catalogue
  compounds, three distinct supplier-resolved make-on-demand compounds, and one compound present in both
- **WHEN** availability is assessed
- **THEN** the report presents two catalogue and three make-on-demand compounds plus a four-compound
  distinct union and explains the one-compound overlap rather than adding the two space counts blindly

### Requirement: Empty availability is distinct from unavailable information

The system SHALL mark a growth vector `synthesis-required` only when a complete analogue enumeration
and terminal supplier resolution covering both catalogue and make-on-demand spaces establishes zero
purchasable analogues. A zero catalogue result accompanied by make-on-demand analogues is not
`synthesis-required`. Missing `mcp-zinc` configuration, service failure, refused egress, malformed data,
unknown availability categories, incomplete pagination, and unresolved supplier requests SHALL produce
an explicit unavailable or incomplete state with a reason and SHALL yield no numeric zero or unique-total
claim. No other chemical database or a cached service failure SHALL be substituted for a verified empty
ZINC22/CartBlanche22 result.

#### Scenario: Vector with no analogues

- **GIVEN** a growth vector whose completely enumerated analogues and terminally resolved supplier results
  contain no purchasable matches in either requested space
- **THEN** the vector is reported as `synthesis-required`, with that stated in the dossier, and the empty
  result retains its completed query and response provenance

#### Scenario: ZINC is not configured

- **GIVEN** no advertised `mcp-zinc` resource and no complete cached response for a proposed vector
- **WHEN** the default offline dossier is generated
- **THEN** that vector reports `availability-unavailable: mcp-zinc not configured`, reports catalogue and
  make-on-demand counts as unknown, and is not labelled `synthesis-required`

### Requirement: Offline replay and confidential-structure egress are fail closed

The default assessment SHALL read only committed, validated recurrence and availability artifacts and
SHALL NOT access the network. Similarity-search refresh SHALL route every query structure through the
existing confidentiality guard before the first service call, including all-or-nothing validation of a
batch. ZINC similarity queries on unpublished hits or their connectivity skeletons SHALL require
`allow_external_egress=true`; public-seed and supplier refreshes SHALL record their endpoint/service,
request fingerprint, egress decision and retrieval time. Offline replay SHALL distinguish a cache miss
from a recorded failure and from a complete response, and committed artifacts SHALL NOT contain
confidential source structures or query/response payloads. Tampered fingerprints, inconsistent counts,
unsupported catalogues or availability states, and replay/query mismatches SHALL fail validation rather
than being rendered.

#### Scenario: A confidential similarity query is refused before transport

- **GIVEN** a registered unpublished hit, a ZINC client double, and default `allow_external_egress=false`
- **WHEN** a live similarity refresh is requested
- **THEN** the confidentiality guard refuses the request and the client double records no invocation
- **AND** no unavailable, zero, or synthesis-required availability result is created for the refused query
