# Change: add-bioactivity-db-mining

## Why

Public bioactivity databases are where the tier-B evidence for hit triage lives (substructure
or near-neighbour of known bromodomain binders — chemotype-matching and hit-triage-report
depend on it). Without retrieval scoped to every curated bromodomain target — including
non-human ones — that tier cannot be assigned, and the two tier-B hits in the reference
set would silently fall to tier C.

## What Changes

- Introduce the `bioactivity-db-mining` capability: retrieve activity records for every
  curated bromodomain target from ChEMBL, PubChem and BindingDB, preserving assay
  metadata, assay type, and the reported units.
- Inactive records are retained: reports of no activity or activity below a stated
  threshold are kept typed `direct_measurement` inactives; retrieval is never restricted
  to actives.
- Any organism is covered (not only human); the source organism is recorded on every row.
- Values are normalised to a common pActivity scale; records whose units cannot be
  resolved are REJECTED with a logged reason — never guessed.
- Provenance vocabulary extension (MODIFIED `evidence-ledger`): PubChem assay IDs and
  BindingDB identifiers become accepted provenance kinds alongside DOI, PDB ID, ChEMBL
  activity ID, internal plate/well.
- Adaptations recorded in design.md: the prompt's `mcp-chembl` / `mcp-chemistry`
  connectors do not exist in this host; the equivalent public APIs (ChEMBL web services,
  PubChem PUG-REST, BindingDB public API) are called directly — network confined to
  explicit miner entry points, never the offline check. Source data licences (ChEMBL
  CC-BY-SA; BindingDB/PubChem terms) are recorded per the project licence convention.

## Capabilities

### New Capabilities

- `bioactivity-db-mining`: target-scoped, organism-aware retrieval + normalisation of
  public bioactivity records into the evidence ledger, with inactives retained,
  unresolvable units rejected with reasons, and committed per-source mined stores.

### Modified Capabilities

- `evidence-ledger` — requirement "Provenance is mandatory": the provenance vocabulary
  gains PubChem assay ID and BindingDB identifier kinds (identifier formats recorded).

## Impact

- New package area: `src/bromodomain_triage/bioactivity/` plus committed mined stores
  under `data/bioactivity/` (text-only) and tests; uncommitted mining reports as before.
- Ledger schema migration (provenance-kind CHECK widened) shipped with this change.
- Consumed by chemotype-matching (tier-B binder sets) and hit-triage-report; expected
  scale ~33 ChEMBL-mapped human targets and ~10k compounds at pChEMBL ≥ 6 (prompt note),
  so the protein-level `domain_attribution` flag must fire machine-readably, often.
