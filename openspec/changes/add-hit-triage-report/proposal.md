# Change: add-hit-triage-report

## Why

This is the first end-to-end acceptance of the assembled original intent: after this
change the system must reproduce, unaided, the triage of the eight disclosed CaBdf1-BD2
fragment hits — evidence tier per hit with cited ledger rows, measured strength kept
separate, and a next experiment for every tier A/B hit — rendered as the ranked CSV
that mirrors the already-produced `fragment_hit_evidence_dossier.csv` acceptance
fixture plus a written dossier.

## What Changes

- Introduce the `hit-triage-report` capability:
  - **exactly one evidence tier per in-house hit** — A (direct structural evidence on
    a bromodomain), B (substructure or matched-pair relative of a known bromodomain
    binder from the PDB-derived or ChEMBL-derived sets), C (recognised KAc-mimetic
    motif only), D (no public bromodomain evidence) — each assignment citing the
    ledger rows that justify it; non-bromodomain PDB appearances surface as a
    promiscuity signal and never support tier A;
  - **measured strength reported alongside, never merged into, the evidence tier** —
    affinity and ligand efficiency as separate columns, with an explicit statement
    when the best-measured and best-supported hits differ;
  - **every statement traceable** — no claim that does not resolve to ledger rows, and
    the report renders the supporting row references for each claim;
  - **next experiment** for each tier A and B hit: growth vector, nearest literature
    analogue, and one discriminating experiment between the competing explanations;
  - **deliverables**: a ranked table (CSV, fixture-shaped) and a written dossier
    (templated, deterministic — the prompt's `figure-style`/`docs` skill names are
    unavailable in this host; adaptation recorded in design.md).
- No modifications to existing capabilities: the report READS the registry, the
  committed stores, the chemotype match artefact (with its citation refs resolved
  against a replayed ledger), and appends nothing to the ledger.

## Capabilities

### New Capabilities

- `hit-triage-report`: deterministic tiering of in-house hits with ledger-row citation,
  strength/tier separation, per-hit promiscuity context, next-experiment proposals,
  and the ranked CSV + written dossier deliverables.

### Modified Capabilities

(none — no requirement changes to existing capabilities)

## Impact

- New package area `src/bromodomain_triage/triage/`, committed deliverables
  (`data/triage/hit_triage_report.csv`, `data/triage/hit_triage_dossier.md`), tests.
- **Milestone-1 acceptance**: the 8 disclosed hits are tiered exactly as the dossier
  fixture asserts (Plate 4 B5 = A citing 5R4Z; Plate 4 E6 and Plate 5 F8 = B — which
  requires the ChEMBL-derived binder set, demoting to C on PDB evidence alone;
  Plate 2 B8 and Plate 4 F6 = D; the remaining three = C), and Plate 11 D6's
  best-measured/best-supported tension is stated explicitly.
- Consumed later by `add-agent-orchestration` (assessor) and validated by
  `add-validation-harness` (held-out 5R4Z re-run).
