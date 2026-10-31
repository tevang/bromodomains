# Change: add-chemistry-curation

## Why

Every downstream capability keys on `compound_id`, the InChIKey of the standardised parent.
If the same fragment enters as a hydrochloride from a vendor and as a free base from the PDB
and resolves to two different ids, every later cross-source comparison silently breaks.
Structures are standardised once, on entry, and never re-standardised downstream (project
conventions).

## What Changes

- Introduce the `chemistry-curation` capability: a single standardisation point (salt
  stripping, charge neutralisation, tautomer canonicalisation, largest-fragment selection)
  that assigns the InChIKey of the standardised parent as `compound_id`.
- Source forms are never discarded: every submitted structure is retained as an alias of the
  resolved compound, with its source form text.
- Stereochemistry is never silently lost: assigned and unassigned stereocentre counts are
  recorded before and after standardisation, and a registration that drops assigned
  stereocentres fails outright.
- Library provenance is mandatory: which library or catalogue each compound came from,
  including plate and well for in-house compounds — library membership is what makes a
  non-hit interpretable as an inactive.
- Structural-alert annotation (PAINS A/B/C, BRENK, NIH, ChEMBL sets) is recorded as advisory
  flags with the catalogue name; compounds are never removed on a PAINS match alone at
  molecular weight below 300 Da.
- Tooling: `datamol-io/medchem` (Apache-2.0) + RDKit `FilterCatalog` for alert matching (no
  hand-written matchers). Adaptation recorded in design.md: the prompt's K-Dense skill layer
  cannot be installed in this host; per the run's standing answer, a pinned MIT-licensed copy
  is vendored as reference material while runtime behaviour comes from the pinned Python
  packages.

## Capabilities

### New Capabilities

- `chemistry-curation`: single-point structure standardisation, compound identity (InChIKey
  of standardised parent), alias/provenance registry, stereochemistry-loss protection, and
  advisory structural-alert annotation.

### Modified Capabilities

None. (The evidence ledger already keys on `compound_id` as an opaque InChIKey string; no
ledger requirement changes.)

## Impact

- New package area: `src/bromodomain_triage/chemistry/` plus a compound registry store
  (`data/compounds.sqlite`, gitignored like the ledger) and tests.
- New dependency: `medchem` (Apache-2.0; pulls `datamol` + RDKit), pinned via uv lockfile.
- Consumed by inhouse-screen-ingest, structure-evidence-mining, bioactivity-db-mining, and
  literature-evidence-mining before any ledger rows are written.
