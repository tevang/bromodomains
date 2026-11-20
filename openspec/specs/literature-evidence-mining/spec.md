# literature-evidence-mining Specification

## Purpose

Acquire publication-derived compound–target domain bioactivity through validated external extraction engines while keeping structures, citations, target attribution, and human interpretation under explicit review gates. Only verified, human-confirmed evidence may enter the append-only ledger, and literature is excluded from the established default triage source universe.

## Requirements

### Requirement: Retrieved sources establish the extraction and citation boundary

The system SHALL admit a literature source only with a stable publication identifier, retrieved bibliographic metadata, an immutable snapshot of the exact content supplied to extraction, retrieval time and source URI, applicable content licence or terms, and a content digest. Locally supplied licensed full text SHALL be bound to separately retrieved metadata before admission. The system SHALL extract only from that admitted snapshot and SHALL NOT silently substitute another version, an abstract for full text, or an unretrieved publication.

#### Scenario: Only the retrieved version is mined

- **GIVEN** two versions of a publication with different full-text content
- **WHEN** one version is admitted for extraction
- **THEN** its identifier, retrieval provenance, terms and content hash are recorded
- **AND** every resulting candidate resolves to that exact content snapshot rather than the other version or an abstract-only substitute

### Requirement: Extraction is delegated to a validated engine

The system SHALL obtain bioactivity and depicted-structure candidates from a separately installed, validated BioMiner engine or an MARCUS-style OCSR ensemble, not from a bespoke extractor. An engine invocation SHALL be tied to a versioned manifest containing the engine distribution, semantic version where supplied, immutable source revision, code licence, invocation and output schema. Every extracted candidate SHALL carry the engine name and version, engine-run identity, source-content digest, source location and raw-output digest. An absent engine, failed validation or unavailable connector SHALL produce an explicit `unavailable` or `failed` acquisition outcome rather than completed-empty output or fabricated candidates.

#### Scenario: Engine is unavailable

- **GIVEN** a literature run whose configured validated engine is not installed or whose revision handshake fails
- **WHEN** acquisition is requested
- **THEN** no extraction claim or ledger write occurs
- **AND** the run records the distinguishing unavailable or failed state without treating the paper as containing no evidence

### Requirement: No unverified structure enters the ledger

Every extracted structure SHALL be standardized once through the existing chemistry path and SHALL have exact-structure verification before any ledger write. Verification SHALL be either an exact standardized-parent InChIKey match to a retrieved PubChem or ChEMBL record, including database identifier and retrieval provenance, or agreement with a second independent OCSR engine on the same depiction after canonical comparison. Database name similarity, fuzzy matching, nearest analogues, structure-free textual assertions and human confidence alone SHALL NOT satisfy this gate. Unverified or mismatched structures SHALL remain in the review queue.

#### Scenario: OCSR disagreement

- **GIVEN** two OCSR engines returning different standardized SMILES for one depiction
- **WHEN** structure verification is evaluated
- **THEN** neither structure is written to the ledger
- **AND** the depiction and both engine/versioned outputs enter the review queue with an `ocsr_disagreement` reason, even if one output also has a database match

#### Scenario: Exact database identity verifies a structure

- **GIVEN** an extracted structure whose standardized parent InChIKey exactly equals a retrieved PubChem or ChEMBL record
- **WHEN** its verification result is recorded with database identifier, retrieval provenance and before/after standardization hashes
- **THEN** the structure may proceed to human review

### Requirement: Target attribution and measurement fields are source-bound

A literature candidate SHALL resolve to an exact curated target domain identity and sequence before ledger publication. Target mentions MAY be resolved through the existing target-seed resolution, but ambiguous proteins, multiple possible bromodomains, tandem-domain readouts and unresolvable domain boundaries SHALL remain review-only or carry the established unverified-attribution flag and confidence cap where the existing writer permits them. The candidate SHALL preserve reported assay method, observable, relation, value and units, together with the outcome threshold in force; an outcome without sufficient source support SHALL be `inconclusive` rather than an invented active or inactive call.

#### Scenario: Protein name does not identify a bromodomain

- **GIVEN** an extraction naming a protein with two curated bromodomains but no domain-defining source context
- **WHEN** target attribution is evaluated
- **THEN** no unrestricted full-confidence single-domain row is published
- **AND** the candidate either remains in review or follows the established flagged protein-level multi-domain attribution behavior

### Requirement: Human confirmation is durable and content-bound

Every extracted candidate, including a structure-verified candidate, SHALL require recorded human confirmation before ledger publication or eligibility as primary assessor evidence. A confirmation SHALL identify the curator, decision time and rationale and SHALL bind the exact candidate content, source snapshot and locations, target identity, assay/outcome/threshold fields, structure-verification evidence, engine/version and citation/retraction check. Modified candidates, changed source content, changed engine output and changed verification results SHALL invalidate the prior decision and require new review. Rejection SHALL remain review history and SHALL NOT trigger a ledger write. Replaying the identical candidate and identical decision SHALL be idempotent.

#### Scenario: Extraction output changes after approval

- **GIVEN** a candidate approved by a curator and a later extraction that changes its value, structure or target domain
- **WHEN** publication is requested for the later candidate
- **THEN** the earlier approval does not authorize publication
- **AND** the changed candidate returns to human review with no new primary-confidence evidence

### Requirement: The default review budget is five papers per ISO week

The default system-wide review budget SHALL admit at most five distinct papers into the human-review workflow per ISO week. Admission order and repeated-paper identity SHALL be deterministic, repeated admission of the same paper SHALL NOT consume additional budget, and papers above the budget SHALL be deferred with `review_budget_exceeded` rather than dropped or auto-approved. A different non-negative budget SHALL require explicit versioned configuration recorded before engine invocation. Queue and decision history SHALL survive restart without duplicating admissions or approvals.

#### Scenario: Sixth paper in one week

- **GIVEN** five distinct papers already admitted under the default budget in the same ISO week
- **WHEN** a sixth distinct paper is selected
- **THEN** it is not sent to the extraction engine or represented as reviewed
- **AND** it receives a durable `review_budget_exceeded` deferral for later admission

### Requirement: Library-implied inactives are typed and conditioned

The system MAY create `library_implied_inactive` candidates only from a versioned, explicitly identified screened library with a complete immutable membership snapshot, an assay detection limit with numeric value, units and comparator, and source-supported complete accounting of the screened hit set. Every such candidate SHALL carry the library identity/version and membership evidence, source assay identity and detection limit. Each published row SHALL use evidence type `library_implied_inactive`, attach the detection limit, and remain separate from direct-measurement inactives. Unscreened compounds, an unnamed or partially identified library, unknown detection limit and incomplete hit accounting SHALL NOT generate inferred inactives.

#### Scenario: Unidentified library

- **GIVEN** a paper reporting hits from an unnamed in-house library
- **WHEN** library-minus-reported-hits inference is requested
- **THEN** no inactive candidates or ledger rows are generated

#### Scenario: Detection limit is preserved per implied inactive

- **GIVEN** a fully identified and versioned screened library, a valid detection limit, verified library structures and complete reviewed hit accounting
- **WHEN** human-confirmed implied-inactive candidates are published
- **THEN** every row is typed `library_implied_inactive` and carries that assay's detection limit and library identity/version

### Requirement: Citation integrity includes a retrieved retraction check

The system SHALL NOT emit, attach or infer a bibliographic citation that has not been retrieved. Primary-eligible literature evidence SHALL have a completed retraction or withdrawal check tied to the admitted publication identifier and content version, with checking source and retrieval time. A retracted or withdrawn publication, an unknown or failed check, or inconsistent citation identifiers SHALL prevent ledger publication and primary-evidence eligibility. A successful result SHALL be reported as `no_retraction_flag_found`, not as a permanent guarantee that retraction cannot occur.

#### Scenario: Retraction service cannot be reached

- **GIVEN** an otherwise verified and human-confirmed candidate whose retraction check is unavailable
- **WHEN** publication is attempted
- **THEN** no literature row or primary citation is emitted
- **AND** the candidate retains an explicit `retraction_check_unavailable` review state

### Requirement: Literature publication is coordinator-only and egress-safe

Extraction workers SHALL return candidate-only batches without ledger-write capability. Only the coordinator SHALL apply citation, structure, target, chemistry, review and retraction gates and serialize accepted writes through the existing ledger API. Publication SHALL be atomic per accepted batch, traceable to queue decisions and stable content identifiers, and idempotent on replay. Live metadata, chemical cross-reference, engine and source retrieval calls SHALL use declared public-source allowlists and retain `allow_external_egress=false` by default. A confidential document, unpublished structure or prohibited payload SHALL refuse the entire affected external batch before its first transport; cached public verification failures SHALL remain unavailable rather than being bypassed.

#### Scenario: Unreviewed extraction worker cannot publish

- **GIVEN** an extraction worker returning apparently valid candidates without human decisions
- **WHEN** the worker attempts a direct ledger append or the coordinator evaluates its batch
- **THEN** the direct append is refused and the coordinator publishes no rows

#### Scenario: Confidential literature input cannot trigger external validation

- **GIVEN** an unpublished document or confidential structure and default external-egress settings
- **WHEN** an operation would send its content or derived connectivity to a public engine or chemical database
- **THEN** the affected batch is refused before transport and no safe-payload-only substitution is made

### Requirement: Existing scientific outputs and unsupported scopes remain honest

Literature acquisition SHALL be an explicit additional scope and SHALL NOT enter the established assessor source universe in this change. Given unchanged committed inputs and no literature scope, the default offline workflow SHALL preserve the legacy eight-hit output cells, tiers, rankings, evidence claims, ablations and report artifacts. Patent chemistry SHALL be reported as unsupported unless a separately specified capability supplies its engine, retrieval, attribution and licensing contract. Any unavailable advertised connector, parser or model SHALL remain distinguishable from zero extracted evidence.

#### Scenario: Canonical replay without literature scope

- **GIVEN** the committed eight-hit fixture, stores, targets and motif library
- **WHEN** the default offline triage replay runs without literature inputs
- **THEN** its legacy CSV and dossier remain unchanged and no unavailable literature service is described as having completed an empty search

#### Scenario: Patent input is outside this capability

- **GIVEN** a patent document but no configured patent-chemistry capability
- **WHEN** literature acquisition is requested
- **THEN** the input receives an explicit unsupported outcome and no chemical or bioactivity claims are invented
