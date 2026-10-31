# Change: add-structure-evidence-mining

## Why

Structural evidence is the load-bearing source: the ATAD2 link that validates the whole
workflow came from a crystallographic fragment-screening group deposition, not from a paper
or from ChEMBL. Without mining PDB entries whose bromodomains carry fragments, the
highest-tier evidence (direct structural pose) can never reach the ledger.

## What Changes

- Introduce the `structure-evidence-mining` capability: retrieve PDB entries whose polymer
  entities carry Pfam PF00439, extract every non-polymer ligand, and compute per-ligand
  contacts against the bromodomain chain.
- Crystallisation additives, cryoprotectants, PEGs, buffer components, ions and cofactors
  are excluded by a maintained list plus a heavy-atom floor — with the exclusion reason
  recorded, never dropped silently.
- For each retained ligand: contacting domain residues within 4.5 Å (mapped to UniProt
  numbering), and whether the ligand contacts the conserved acetyl-lysine asparagine (the
  Asn following a Tyr in the BC loop).
- Fragment-campaign coverage: group depositions from crystallographic fragment screens
  (PanDDA-style, e.g. the 5Q/5R/5S/7G/7H/7I series) are mined with the campaign identity
  recorded — these carry most of the fragment-sized structural evidence.
- Exact-structure lookup across ALL targets: a graph-exact chemical query returning every
  PDB entry containing a given compound, each labelled bromodomain or non-bromodomain.
- Adaptations recorded in design.md: the prompt's `mcp-structures-interactions`
  (`pdb_get_structures`, `pdb_get_ligands`) and `rcsb/rcsb-mcp` do not exist in this host;
  the equivalent public RCSB APIs (Search API graph-exact queries, Data API metadata,
  mmCIF downloads) are called directly, with `gemmi` for contact computation — all network
  access confined to explicit miner entry points, never the offline check.

## Capabilities

### New Capabilities

- `structure-evidence-mining`: bromodomain-scoped PDB ligand mining with pocket-contact
  annotation (incl. the conserved KAc asparagine), campaign awareness, array-of-record
  storage with exclusion audit, and graph-exact cross-target compound lookup — feeding
  structural_pose evidence into the ledger.

### Modified Capabilities

None. (Ledger, chemistry, and target integration use existing canonical fields and APIs.)

## Impact

- New package area: `src/bromodomain_triage/structures/` plus committed mined datasets
  under `data/structures/` (small, text-only; coordinates never committed) and tests.
- New dependency: `gemmi` (mmCIF parsing/contact geometry), pinned via uv lockfile.
- Supplies the tier-A evidence for hit-triage-report (Milestone-1 anchor: 5R4Z for the
  Plate 4 B5 hit) and the structural half of chemotype-matching inputs.
