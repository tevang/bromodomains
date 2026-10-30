Prerequisite changes (assume already implemented and archived): `add-evidence-ledger`, `add-target-curation`, `add-structure-evidence-mining`.

Create the OpenSpec change `add-pocket-homology-transfer` for capability
`pocket-homology-transfer`.

Whole-domain identity is the wrong unit. Measured: fungal Bdf1 bromodomains sit at 32–36% median
identity to the 59 human bromodomains with a best match of 44–55%, while the two domains of
CaBdf1 are only 38% identical to each other. A rule built on domain identity will either block
everything or wave through 45% matches that mean little.

### Requirement: Pocket-residue similarity
The system SHALL define the transfer unit as the acetyl-lysine pocket — the residues within 5 Å of
the bound acetyl-lysine in an aligned reference structure, projected onto each domain through a
family alignment, together with the ZA and BC loops — and SHALL score similarity over that residue
set.

### Requirement: Structural similarity alongside sequence similarity
The system SHALL compute structural similarity between target domains (pocket backbone and
side-chain superposition over experimental or predicted structures) in addition to sequence
identity, and SHALL combine both into the transfer score, since sequence identity alone
understates conservation of a fold as structurally constrained as the bromodomain.

  #### Scenario: Sequence and structure disagree
  - **GIVEN** two domains at 35% pocket sequence identity but closely superposable pockets
  - **WHEN** the transfer score is computed
  - **THEN** both components are reported separately and the combined score reflects the
    structural agreement

### Requirement: Whole-domain identity is a prior, not the score
The system SHALL report whole-domain identity for context but SHALL NOT use it as the transfer
score.

### Requirement: Transfer is a distance, not a gate
Every inferred row SHALL carry the distance it travelled; the system SHALL retain weak inferences
as visibly weak rows rather than discarding or promoting them.

### Requirement: Paralogue transfer is not privileged
The system SHALL NOT assign a shorter transfer distance to a second domain of the same protein
merely because the protein is the same.

  #### Scenario: Within-protein transfer
  - **GIVEN** a measurement on CaBdf1-BD2 and a query about CaBdf1-BD1
  - **THEN** the transfer distance reflects the measured 38% identity, not protein identity

### Requirement: Differing residues are enumerable
For any transfer the system SHALL be able to list which pocket residues differ between the assayed
domain and the claimed domain.

### Requirement: Calibration against the two-organism screen
The system SHALL expose a calibration routine that measures hit-call agreement between the
C. albicans and C. auris orthologues (74% and 80% pocket-containing domain identity) and uses it
to anchor the transfer scale.

  #### Scenario: Calibration anchors the scale
  - **GIVEN** the same library screened against both orthologues
  - **WHEN** calibration runs
  - **THEN** observed agreement at that identity is recorded as the high-confidence anchor, and
    transfer confidence at lower identities is scaled against it

For structures use `mcp-structures-interactions`; for predicted structures where no experimental
one exists, `boltz`, `chai1` or `alphafold2`. Use the 59 human bromodomain boundaries from
Prompt 3 as the alignment reference set.
