Initialise an OpenSpec project for a multi-agent workflow that assembles published and in-house
evidence about bromodomain ligands and uses it to triage our own NMR fragment-screening hits.

Run `openspec init`, then write `openspec/project.md` capturing these conventions:

- Python 3.12. RDKit is the cheminformatics substrate. Structures are standardised once, on entry,
  and never re-standardised downstream.
- Every assertion about a compound and a protein is a row in one append-only evidence ledger.
  Agents communicate only through that ledger, never by passing prose to each other.
- A protein target is identified by UniProt accession PLUS domain boundaries PLUS the domain
  sequence. Protein-level identifiers alone are never sufficient, because the two bromodomains of
  one protein can be less similar to each other than to a bromodomain in another organism
  (measured: CaBdf1 BD1 vs BD2 is 38% identical).
- Measurements and inferences are distinct record types and are never pooled.
- Confidential structures (our unpublished fragment hits) must not be sent to third-party web APIs.
  Any capability that calls an external prediction service must be gated behind an explicit
  `allow_external_egress` flag that defaults to false.
- Data licences are tracked per source, separately from code licences: ChEMBL data is CC-BY-SA,
  SureChEMBL requires attribution, vendor catalogues carry their own terms.

Create the initial capability list as empty specs so later changes have somewhere to land:
evidence-ledger, target-curation, chemistry-curation, inhouse-screen-ingest,
structure-evidence-mining, bioactivity-db-mining, chemotype-matching, pocket-homology-transfer,
promiscuity-assessment, hit-triage-report, literature-evidence-mining, agent-orchestration,
validation-harness.

Do not implement any capability in this change. Validate with
`openspec validate --specs --strict --no-interactive`.
