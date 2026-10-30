# Bromodomain fragment-evidence workflow — project conventions

A multi-agent workflow that assembles published and in-house evidence about bromodomain ligands
and uses it to triage in-house NMR fragment-screening hits.

## Conventions

- Python 3.12. RDKit is the cheminformatics substrate. Structures are standardised once, on entry,
  and never re-standardised downstream.
- Every assertion about a compound and a protein is a row in one append-only evidence ledger.
  Agents communicate only through that ledger, never by passing prose to each other.
- A protein target is identified by UniProt accession PLUS domain boundaries PLUS the domain
  sequence. Protein-level identifiers alone are never sufficient, because the two bromodomains of
  one protein can be less similar to each other than to a bromodomain in another organism
  (measured: CaBdf1 BD1 vs BD2 is 38% identical).
- Measurements and inferences are distinct record types and are never pooled.
- Confidential structures (our unpublished fragment hits) must not be sent to third-party web
  APIs. Any capability that calls an external prediction service must be gated behind an explicit
  `allow_external_egress` flag that defaults to false.
- Data licences are tracked per source, separately from code licences: ChEMBL data is CC-BY-SA,
  SureChEMBL requires attribution, vendor catalogues carry their own terms.

## Capability list

Initial capabilities (created empty by bootstrap-openspec-project; each is filled by its own
change, in build order):

- evidence-ledger — append-only compound/target-domain evidence store; the only inter-agent channel.
- target-curation — UniProt-anchored target domains with boundaries and sequences.
- chemistry-curation — standardised structures (RDKit substrate), curated once on entry.
- inhouse-screen-ingest — ingest of in-house NMR fragment-screen results.
- structure-evidence-mining — PDB complex evidence for ligand–bromodomain binding.
- bioactivity-db-mining — ChEMBL/BindingDB bioactivity records for hits and analogues.
- chemotype-matching — acetyl-lysine motif and chemotype recurrence matching.
- hit-triage-report — evidence-tiered triage report for in-house hits.
- pocket-homology-transfer — cross-structure pocket evidence transfer (homology-aware).
- promiscuity-assessment — cross-target/cross-assay promiscuity scoring of hits.
- agent-orchestration — ledger-mediated orchestration of the capability agents.
- literature-evidence-mining — publication-derived bioactivity extraction (human-reviewed).
- validation-harness — acceptance fixtures and regression checks for the whole workflow.
