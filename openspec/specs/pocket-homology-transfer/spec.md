# pocket-homology-transfer Specification

## Purpose

Transfers bromodomain evidence between explicitly identified target domains by comparing their
acetyl-lysine pockets in sequence and structure, preserving distance, residue differences,
calibration provenance, and the distinction between measurements and weak inferences.

## Requirements

### Requirement: Pocket-residue transfer unit

The system SHALL define the transfer unit as the aligned reference residues within 5 Å of a
bound acetyl-lysine, together with the reference ZA- and BC-loop residues, projected onto each
curated target domain through a versioned bromodomain-family alignment whose reference set
includes the 59 curated human bromodomain boundaries. Every projected pocket SHALL carry its
reference-structure identity, alignment provenance, target-residue mapping, loop membership,
and mapping coverage; unmapped or ambiguous positions SHALL remain explicit.

#### Scenario: Reference pocket is projected rather than replaced by the whole domain

- **GIVEN** an aligned experimental reference structure with a bound acetyl-lysine and annotated
  ZA and BC loops
- **WHEN** a target-domain pocket is constructed
- **THEN** its residue set is the projection of the union of reference residues within 5 Å of
  that acetyl-lysine and the reference ZA/BC-loop residues
- **AND** projected residues retain their reference-alignment columns and target domain numbering
- **AND** positions that cannot be projected unambiguously are reported rather than silently
  omitted or renumbered by protein-level proximity

### Requirement: Structural similarity alongside sequence similarity

For a target pair, the system SHALL report pocket sequence identity, pocket backbone and
side-chain superposition quality, coordinate coverage, and a combined transfer similarity over
experimental or provenance-recorded predicted structures. The combined similarity SHALL use
both sequence and structural components, and the corresponding transfer distance SHALL be
reported separately from whole-domain identity.

#### Scenario: Sequence and structure disagree

- **GIVEN** two domains at 35% pocket sequence identity but closely superposable pockets with
  adequate coordinate coverage
- **WHEN** the transfer score is computed
- **THEN** sequence identity and structural superposition metrics are reported separately
- **AND** the combined score reflects the structural agreement rather than repeating the 35%
  sequence identity
- **AND** the transfer distance is the documented complement of that combined similarity

#### Scenario: Structural inputs are unavailable

- **GIVEN** a target pair without sufficient experimental or predicted coordinates for a valid
  pocket superposition
- **WHEN** a combined transfer score is requested
- **THEN** the unavailable inputs are identified and no sequence-only value is represented as a
  combined sequence-and-structure score

### Requirement: Whole-domain identity and protein relatedness are contextual only

The system SHALL report whole-domain identity for context but SHALL NOT use whole-domain
identity, shared UniProt accession, or paralogue status as a substitute for, or a bonus to, the
pocket transfer score.

#### Scenario: Within-protein transfer receives no privileged distance

- **GIVEN** a measurement on CaBdf1-BD2 and a query about CaBdf1-BD1, whose prompt-reported
  whole-domain identity is 38%
- **WHEN** transfer is computed
- **THEN** the distance is derived from the BD1/BD2 pocket sequence and structural components
  through the same scoring rule used for cross-protein transfers
- **AND** the shared CaBdf1 protein identity contributes no discount to that distance
- **AND** the reported 38% context is labelled by source and kept separate from the computed
  whole-domain identity, its alignment convention, and its raw match/denominator counts

### Requirement: Transfer is a distance, not a gate

Every inferred assertion SHALL retain its transfer distance, component scores, source and claimed
target domains, differing-residue count, confidence basis, and provenance. The system SHALL keep
weak inferences visibly weak rather than silently discarding them, converting them into direct
measurements, or promoting their evidence tier.

#### Scenario: Weak inference remains visible and distinguishable

- **GIVEN** a valid source measurement and a claimed domain with a high transfer distance
- **WHEN** the inferred assertion is stored or queried
- **THEN** the assertion remains retrievable with `evidence_type=inferred_by_homology`, the source
  domain in `measured_on`, and its unrounded distance and component metrics
- **AND** direct-measurement queries exclude it and no distance threshold silently deletes it

### Requirement: Differing residues are enumerable

The system SHALL provide the residue-level differences between the assayed and claimed domain for
any transfer, including reference-alignment column, source and target residue identities and
numbers, loop or 5 Å-pocket membership, and any gap or unresolved mapping.

#### Scenario: A mixed-conservation transfer has an auditable difference list

- **GIVEN** a transfer whose aligned pocket contains conserved residues, substitutions, and an
  unmapped target position
- **WHEN** its residue differences are requested
- **THEN** every substitution and unmapped position is listed with both domain identifiers and
  the applicable alignment and pocket annotations
- **AND** conserved positions are not misreported as differences

### Requirement: Prediction and coordinate provenance

Structural comparisons SHALL use experimental coordinates when available for the relevant domain
and SHALL otherwise use predicted coordinates whose provider, model/version, source sequence,
and retrieval or generation provenance are recorded. Third-party prediction of public target
sequences SHALL require an explicit `allow_external_egress=true`; it SHALL default to false and
SHALL never accept confidential structures or sequences as an implicit bypass.

#### Scenario: Missing experimental structure uses an audited prediction

- **GIVEN** a public curated target sequence with no usable experimental pocket coordinates
- **WHEN** an authorized predicted-structure provider supplies coordinates
- **THEN** the prediction is labelled as predicted and its provider, model/version, sequence
  identity, and provenance travel with every structural comparison that uses it

#### Scenario: External prediction is denied by default

- **GIVEN** a target requiring a third-party structure-prediction request and no explicit egress
  authorization
- **WHEN** prediction is requested
- **THEN** the request is denied before network access and no coordinate or confidence result is
  fabricated

### Requirement: Calibration against the two-organism screen

The system SHALL expose a deterministic calibration routine for the same fragment library screened
against the C. albicans and C. auris orthologues. It SHALL derive hit calls from each organism's
preserved continuous observables and stated thresholds, record observed hit-call agreement at the
computed pocket-transfer similarity, and use an observed high-similarity anchor to scale
confidence for lower-similarity transfers. The prompt-reported 74% BD1 and 80% BD2 context SHALL
remain labelled by source beside, rather than substituted for, independently computed identities.
Synthetic examples SHALL be labelled as tests, not observed calibration data.

#### Scenario: Calibration anchors the scale

- **GIVEN** the same library screened against both orthologues with continuous measurements,
  explicit hit-call thresholds, and a valid high-similarity pocket comparison
- **WHEN** calibration runs
- **THEN** observed agreement and its denominator are recorded at that measured similarity as the
  high-confidence anchor
- **AND** transfer confidence at lower similarities is scaled against that anchor by the documented
  monotonic rule with its calibration identifier attached

#### Scenario: Unpaired or missing measurements are not invented

- **GIVEN** a calibration library containing compounds absent from one organism's screen or lacking
  a definitive thresholded measurement
- **WHEN** calibration runs
- **THEN** those compounds are counted separately and excluded from the agreement denominator
- **AND** they are neither treated as inactive nor replaced with synthetic agreement values
