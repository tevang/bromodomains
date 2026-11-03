# Change: add-chemotype-matching

## Why

Scaffold and fingerprint matching do not work at fragment size: the eight disclosed hits
reduce to benzene, pyridine, pyrazole, thiazole and pyrimidine, and five of eight
trivially match a scaffold present among the PDB bromodomain ligands. Matching must
therefore be pharmacophoric — which motifs a fragment carries, how common each motif is
among known bromodomain binders, and whether the fragment is a substructure or
matched-pair relative of a measured binder. Tier-B/C triage (hit-triage-report)
consumes exactly these signals.

## What Changes

- Introduce the `chemotype-matching` capability:
  - a curated, versioned **acetyl-lysine mimetic motif library** (SMARTS, literature
    citation per motif, bromodomains observed against, justifying PDB pocket contacts);
    every motif entry is auditable against the committed structure store;
  - matching **reported with prevalence** — per query fragment, the motifs it carries
    and each motif's prevalence among PDB-derived ligands (structure-evidence-mining
    store) and ChEMBL-derived binders (bioactivity-db-mining store), so a common-motif
    match is not mistaken for a specific one;
  - **substructure containment and matched-pair analysis, not scaffold identity**:
    nearest-neighbour similarity is a reported number, never a gate; Murcko scaffold
    identity is recorded as uninformative for compounds below 300 Da and is never
    exported as evidence;
  - chemotype associations keyed on `target_domain_id` with `group = ungrouped` until
    `pocket-homology-transfer` exists — no blocking.
- Match artefacts are derived, deterministically recomputed, and cite ledger row ids —
  they are not themselves ledger rows (the ledger vocabulary is not modified).
- Conventions adaptation (recorded in design.md): matched-pair analysis below follows
  the `MolecularAI/NonadditivityAnalysis` (Apache-2.0) conventions for activity
  standardisation, re-implemented on our normalised pActivity rows — no code import.
- Egress: matching runs fully offline over committed stores and the local registry;
  confidential hit structures never leave the machine (default-deny respected).

## Capabilities

### New Capabilities

- `chemotype-matching`: versioned KAc-mimetic motif library with auditable justification,
  prevalence-aware motif reporting, and substructure/MMP/NN matching against the two
  committed binder sets, with scaffold identity suppressed below 300 Da.

### Modified Capabilities

(none — no requirement changes to existing capabilities)

## Impact

- New package area `src/bromodomain_triage/chemotypes/`, the curated library asset
  `data/chemotypes/motif_library_v1.json`, committed prevalence + match artefacts
  (compound-id keyed; no confidential structures in git), tests.
- Consumed by `add-hit-triage-report` (Milestone-1 acceptance): it expects motifs,
  per-binder-set nearest-neighbour Tanimoto numbers, and substructure-containment
  counts keyed to ledger rows.
- RDKit only; no new dependencies expected.
