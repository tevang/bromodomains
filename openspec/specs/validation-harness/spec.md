# validation-harness Specification

## Purpose

Validate the complete evidence-to-report workflow against withheld evidence and real regression controls, distinguishing independent support, single-record retrieval, unavailable measurements, and execution failure.

## Requirements

### Requirement: Held-out evidence executes the complete workflow in isolation

The harness SHALL select exactly one named current evidence row by its stable evidence content identity, copy the baseline run state into an isolated run root, and withhold that row only from the copy. It SHALL keep committed evidence and outputs byte-identical. Before assessment, the holdout universe SHALL exclude the selected row from every run-local source or citation input that would otherwise reintroduce or assert it, and SHALL regenerate chemotype, homology, recurrence, assessment, rendered-report, and citation-resolution outputs through the same canonical workflow used for the baseline. Reusing stale derived assertions or substituting a parallel assessor SHALL NOT constitute a holdout test.

The report SHALL bind baseline and holdout results to stable selected-row content, input and snapshot identities, and an explicit execution status. Missing, ambiguous, superseded, or reintroduced selected evidence SHALL fail validation. An execution or citation failure SHALL be recorded as such and SHALL NOT be interpreted as scientific non-survival.

#### Scenario: ATAD2 structural evidence is held out

- **GIVEN** a completed real offline baseline and exactly one current `structural_pose` row with PDB provenance `5R4Z/GWA/A`, compound `ZDALGCTWWSVNDR-UHFFFAOYSA-N`, and target domain `Q6PL18:980-1094`
- **WHEN** that row and its run-local dependent source/citation closure are withheld and the full workflow reruns for Plate 4 B5
- **THEN** the validation outputs prove the selected row is absent from the holdout inference snapshot and present unchanged in the committed inputs
- **AND** the regenerated holdout report either reaches the ATAD2 association through other resolved evidence or reports that it cannot, and the harness records the observed outcome without requiring a predetermined direction

#### Scenario: A stale shortcut cannot pass as a holdout

- **GIVEN** committed chemotype or exact-lookup artifacts that still contain the selected evidence assertion
- **WHEN** the holdout is prepared and executed
- **THEN** those assertions are excluded from the run-local inputs and all downstream inference and report artifacts are regenerated against the holdout snapshot
- **AND** any residual selected-row citation or reacquisition causes an explicit validation failure rather than a survival classification

#### Scenario: The holdout workflow itself fails

- **GIVEN** an isolated holdout whose inference, assessment, rendering, or citation resolution cannot complete
- **WHEN** the harness records the run
- **THEN** it emits or raises a structured execution failure containing the failed stage and safe diagnostic reason
- **AND** it does not claim that ATAD2 or any other conclusion failed to survive

### Requirement: Retrieval versus reasoning is reported per conclusion

The harness SHALL enumerate the baseline and holdout report's stable per-hit tier and evidence-backed target-association conclusions and compare them using stable hit, claim, subject-compound, evidence-compound, target-domain, and evidence-provenance identities rather than environment-local row IDs or prose. Exact-subject and analogue routes SHALL remain distinguishable.

For every baseline conclusion, the comparison SHALL report whether it was independently reproduced, lost with the selected evidence, mixed/insufficiently determined, or not assessable because of execution failure. A conclusion that remains supported by other resolved evidence SHALL identify those surviving routes. A baseline conclusion supported only by the selected row and absent afterward SHALL be labelled single-record retrieval; withdrawal of a multi-route or threshold-dependent conclusion SHALL NOT be mislabelled as proof of successful reasoning or as a validation failure by itself. The ATAD2 result SHALL aggregate the Plate 4 B5 target-domain `Q6PL18:980-1094` conclusion records while retaining their individual route details.

#### Scenario: 5R4Z is the only support for a conclusion

- **GIVEN** a baseline conclusion whose resolved support contains only the selected 5R4Z row for that route
- **WHEN** a successful holdout no longer reaches that conclusion
- **THEN** the comparison records `single_record_retrieval`, names the lost baseline route, and does not describe the result as independent inference

#### Scenario: Other evidence reproduces a conclusion

- **GIVEN** a completed baseline and holdout comparison
- **WHEN** the same conclusion remains in the holdout with resolved evidence other than 5R4Z
- **THEN** the comparison records independent reproduction and lists the surviving stable evidence routes
- **AND** if those routes support the Plate 4 B5 ATAD2 association, the aggregate ATAD2 result records survival without requiring tier A specifically

### Requirement: Transfer calibration uses observed pairs and exposes unavailability

For every committed Candida albicans/Candida auris orthologue transfer or paired-screen candidate, the harness SHALL report the number of definitive paired compounds, agreement numerator and denominator, observed hit-call agreement, transfer similarity, calibrated confidence when available, and the corresponding domain/library identities. Excluded unpaired, inconclusive, threshold-missing, and scope-mismatched observations SHALL remain separately counted and SHALL NOT enter the agreement denominator. Agreement SHALL be measured by the established paired-screen routine from real observations; it SHALL NOT be set equal to, inferred from, or replaced by a transfer score.

When no real paired observations or no applicable transfer record exist, the affected fields SHALL be null with explicit unavailable reasons and the committed `awaiting_paired_screen` state SHALL remain unchanged. Missing calibration or missing transfer data SHALL be distinguishable from zero observations, zero agreement, and a failed workflow, and SHALL NOT by itself fail an otherwise valid offline regression run.

#### Scenario: Committed data have no Candida paired screen

- **GIVEN** the committed calibration status is `awaiting_paired_screen` and no real Candida albicans/Candida auris paired library observations are available
- **WHEN** transfer validation runs
- **THEN** the report retains `awaiting_paired_screen`, reports no measured agreement or numeric comparison, and gives the same explicit unavailable reason for the affected pair comparison
- **AND** it neither creates synthetic observations nor modifies the committed calibration or transfer records

#### Scenario: Real paired observations and a transfer score exist

- **GIVEN** real paired definitive observations and an applicable homology transfer record for one Candida orthologue pair
- **WHEN** calibration validation runs
- **THEN** the report shows measured agreement with its numerator and denominator beside that pair's transfer similarity and any observed-calibration-derived confidence
- **AND** the denominator, exclusions, and domain/library scope can be audited independently

### Requirement: Eight-hit tiers are pinned and drift requires a reason

The harness SHALL execute the real baseline and assert exactly the eight disclosed CaBdf1-BD2 hits in their canonical ranking with tiers Plate 4 B5 A, Plate 4 E6 B, Plate 5 F8 B, Plate 1 E7 C, Plate 11 D6 C, Plate 5 E9 C, Plate 2 B8 D, and Plate 4 F6 D. The pinned expectation SHALL live in a schema-versioned regression fixture distinct from the code under test and SHALL include rule/input identity.

Each comparison SHALL record expected and observed tiers and rank. Any changed hit set, assignment, or ranking SHALL fail validation unless a structured drift record identifies the hit, old and new values, and a nonempty scientific or input-change reason. Missing, duplicate, empty, stale, or inapplicable drift reasons SHALL fail closed. A held-out tier change SHALL be reported separately from an unauthorized baseline regression.

#### Scenario: Real baseline reproduces the pinned report

- **GIVEN** the current committed offline inputs and eight-hit tier fixture
- **WHEN** baseline validation runs
- **THEN** all eight hits, ranks, and tiers match and the regression section passes without using holdout outcomes to redefine the baseline

#### Scenario: A tier changes without an approved reason

- **GIVEN** a real or injected comparison in which a hit's baseline tier or rank differs from its pin
- **WHEN** regression validation evaluates that difference
- **THEN** the hit is reported with expected and observed values and validation fails with `unexplained_tier_drift` unless an exactly applicable structured reason is present

### Requirement: Real negative controls constrain evidence tiers

The validation baseline SHALL include the real disclosed controls, not merely synthetic objects. Plate 2 B8 and Plate 4 F6 SHALL remain tier D with no positive public bromodomain evidence promoted from their non-bromodomain exact-lookup context. Plate 5 F8 SHALL expose its observed promiscuity liability and full recurrence citations, while its tier evidence and qualifying binder sets SHALL demonstrate that recurrence is not a promotion route; its real PDB-only ablation SHALL be compared to ensure recurrence does not preserve tier B.

A negative-control mismatch, absent liability flag, recurrence citation in tier support, or recurrence-only A/B promotion SHALL fail validation with the affected hit and observed tier/flag. Confidential query structures SHALL NOT be added to the validation report or sent to an external service.

#### Scenario: No-bromodomain-evidence controls remain D

- **GIVEN** real Plate 2 B8 and Plate 4 F6 baseline assessments with non-bromodomain context but no qualifying positive public bromodomain evidence
- **WHEN** negative controls run
- **THEN** both remain tier D and their non-bromodomain observations are not counted as direct bromodomain pose or qualifying binder support

#### Scenario: Promiscuity is a liability rather than a promotion

- **GIVEN** the real Plate 5 F8 report and its PDB-only ablation
- **WHEN** negative controls run
- **THEN** F8 has a nonempty promiscuity flag, its baseline tier remains the pinned B supported by independent ChEMBL routes, recurrence references are absent from its tier support, and the PDB-only result is C rather than A or B

### Requirement: Validation is deterministic, offline, and artifact-bound

The harness SHALL run without external network access and with external egress denied by default. It SHALL write validation outputs only beneath its designated output/run roots, preserve confidential query-side structure restrictions, emit canonical schema-validated machine-readable results and a human-readable summary, and bind every gate to the actual baseline, holdout, calibration, regression, ablation, and negative-control artifacts examined. A passing summary SHALL NOT be produced from static expected values when a required real execution did not complete.

The overall validation result SHALL separate gate success from scientific holdout direction and unavailable calibration. Repeating the same unchanged validation input set SHALL reproduce the scientific comparison and gate decisions; environment-local run UUIDs, timestamps, and absolute paths SHALL NOT be used as conclusion or evidence identities.

#### Scenario: Validation runs offline without changing committed deliverables

- **GIVEN** default external-egress denial and hashes of committed evidence/configuration inputs and eight-hit deliverables
- **WHEN** the complete validation command runs twice on unchanged inputs
- **THEN** no external transport is permitted, all committed hashes remain unchanged, each run produces internally bound artifacts, and the normalized scientific/gate content is identical

#### Scenario: A required real stage is missing

- **GIVEN** a proposed result document whose baseline, holdout, ablation, calibration input, or negative-control lineage is absent or contradicts its recorded hashes
- **WHEN** the result is validated or the summary is rendered
- **THEN** validation fails closed with the missing or contradictory lineage identified instead of reporting a demonstration as a successful validation
