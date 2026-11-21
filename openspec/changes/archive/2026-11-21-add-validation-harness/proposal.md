## Why

The eight-hit report demonstrates reproducible behavior on visible evidence, but it does not test whether conclusions survive when a decisive record is unavailable. A real held-out replay is now needed to distinguish independent inference from single-record retrieval, while preserving measured calibration, regression, and negative-control discipline.

## What Changes

- Add an offline validation runner and CLI that execute the canonical full acquisition, inference, assessment, rendering, and citation-resolution path for a baseline and an isolated 5R4Z/GWA/A holdout universe.
- Censor only run-local copies of the selected ledger row and its dependent source/citation closure; regenerate derived inference artifacts instead of reusing committed matches or mutating committed evidence.
- Emit a schema-versioned machine-readable validation report and a human-readable summary comparing baseline and holdout conclusions, including whether the Plate 4 B5 ATAD2 association survives through other evidence. Do not predeclare the scientific outcome.
- Report observed Candida albicans/Candida auris paired hit-call agreement beside homology transfer similarity and calibrated confidence when real data exist; retain an explicit `awaiting_paired_screen` unavailable state otherwise.
- Pin all eight disclosed-hit tiers and fail validation on unexplained drift, with structured reasons required for any approved change.
- Assert the real no-bromodomain-evidence negative controls remain D and the promiscuous Plate 5 F8 control is flagged without recurrence contributing to tier promotion.
- Preserve the existing eight-hit deliverables, source provenance, citation gating, confidential structures, default-deny egress, and explicit unavailable-service behavior.

## Capabilities

### New Capabilities

- `validation-harness`: Executes genuine held-out evidence replays, reports per-conclusion survival and calibration, and gates eight-hit regressions and negative controls.

### Modified Capabilities

None. This change wraps the established canonical orchestration and assessment behavior and does not alter the default triage scientific contract.

## Impact

- Add a validation package, run/report contracts, CLI entry point, focused unit tests, and real offline acceptance coverage.
- Reuse `orchestration.runner`, existing inference workers, triage assessment/rendering, homology calibration readers, and the committed evidence stores; add no external service or dependency.
- Produce validation-specific output documents outside the committed eight-hit report paths. Committed ledgers, registries, structure stores, lookup caches, motif/census inputs, homology calibration, and report artifacts remain unchanged.
- Offline CI will include the real baseline/holdout replay; transient execution errors and invalid artifacts fail closed and are never relabelled as scientific non-survival.
