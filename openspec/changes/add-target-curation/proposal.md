# Change: add-target-curation

## Why

Resolving targets correctly is the one mistake that cannot be fixed downstream. A protein is
not a target identity in this workflow: every agent must key on UniProt accession PLUS
bromodomain boundaries PLUS domain sequence, because the two bromodomains of one protein can be
less similar to each other than to a bromodomain in another organism (project conventions).

## What Changes

- Introduce the `target-curation` capability: resolve every target mention to a UniProt
  accession and to explicit bromodomain boundaries from InterPro IPR001487 / Pfam PF00439,
  emitting one `target_domain_id` (`<UniProt>:<start>-<end>`) per domain occurrence.
- Record assayed construct boundaries separately from annotated domain boundaries when a source
  reports them, and flag records where the construct does not span the annotated domain.
- Flag bioactivity records whose target is a multi-domain protein when the assay does not
  identify which domain was measured (`domain_attribution_unverified`), with confidence set
  accordingly at write time.
- Seed the curated target table with the 43 reviewed human bromodomain proteins (59 domains),
  CaBdf1 (Q5A4W8, *C. albicans*), the *C. auris* orthologue (A0AAW0VEM6), and
  *S. cerevisiae* Bdf1 (P35817).
- Adaptation recorded in design.md: the prompt names Claude Science connectors
  (`mcp-protein-annotation`, `mcp-genes-ontologies`) which do not exist in this host; the
  equivalent UniProt REST and InterPro/Pfam APIs are used directly instead.

## Capabilities

### New Capabilities

- `target-curation`: UniProt/InterPro-anchored curation of bromodomain targets (one row per
  domain occurrence) — the identity service every other capability consults before writing
  target-bearing rows to the ledger.

### Modified Capabilities

None. (Ledger-integration mechanics are design-level: flags ride in fields the canonical
evidence-ledger schema already permits.)

## Impact

- New package area: `src/bromodomain_triage/targets/` plus curated seed data under
  `data/targets/` (public reference data only) and tests.
- Consumed by every capability that writes target-bearing rows: inhouse-screen-ingest,
  structure-evidence-mining, bioactivity-db-mining, literature-evidence-mining.
