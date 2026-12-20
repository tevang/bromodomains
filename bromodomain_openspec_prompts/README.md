# Bromodomain fragment-evidence workflow — OpenSpec build prompts

Fourteen self-contained prompts, one per file, for spec-driven development of a multi-agent workflow that assembles published and in-house evidence about bromodomain ligands and uses it to triage in-house NMR fragment-screening hits. Each prompt is one OpenSpec change proposal. Generated 30 October 2026.

## How to use

1. Read `00_context_reuse_and_skills.md` once. It lists the open-source projects to adopt rather than rebuild, the Claude Science skills to load, and the six findings from your own data that the build must respect.
2. Run the prompts in the **build order below**, not in file-number order. Each file begins with a *Prerequisite changes* line naming the changes it assumes are already done.
3. Paste one file's contents into your OpenSpec-driven agent, review and archive the change, then move to the next.
4. `fixtures/fragment_hit_evidence_dossier.csv` is the acceptance fixture for Prompt 08. `fixtures/reusable_projects_landscape.csv` is the verified project table behind the context file.

The OpenSpec conventions the prompts assume (change IDs, delta-spec headings, `#### Scenario:` blocks, `openspec validate <id> --strict --no-interactive`) are stated in the context file. Check them against your installed version with `openspec --help`; they were not tested against a running OpenSpec install.

## Files

| # | File | Change ID | Capability | Prerequisites (prompt #) | Claude Science skills to load |
|---|---|---|---|---|---|
| 01 | `01_bootstrap-openspec-project.md` | `bootstrap-openspec-project` | (all, created empty) | - | - |
| 02 | `02_add-evidence-ledger.md` | `add-evidence-ledger` | evidence-ledger | 1 | - (reuse pattern: SABLE) |
| 03 | `03_add-target-curation.md` | `add-target-curation` | target-curation | 1, 2 | mcp-protein-annotation, mcp-genes-ontologies |
| 04 | `04_add-chemistry-curation.md` | `add-chemistry-curation` | chemistry-curation | 1, 2 | - (needs K-Dense rdkit/datamol/medchem; none installed here) |
| 05 | `05_add-inhouse-screen-ingest.md` | `add-inhouse-screen-ingest` | inhouse-screen-ingest | 2, 3, 4 | pdf-explore |
| 06 | `06_add-structure-evidence-mining.md` | `add-structure-evidence-mining` | structure-evidence-mining | 2, 3, 4 | mcp-structures-interactions |
| 07 | `07_add-chemotype-matching.md` | `add-chemotype-matching` | chemotype-matching | 2, 4, 6, 9 | - (reuse: NonadditivityAnalysis conventions) |
| 08 | `08_add-hit-triage-report.md` | `add-hit-triage-report` | hit-triage-report | 5, 6, 7, 9 | figure-style, docs |
| 09 | `09_add-bioactivity-db-mining.md` | `add-bioactivity-db-mining` | bioactivity-db-mining | 2, 3, 4 | mcp-chembl, mcp-chemistry |
| 10 | `10_add-pocket-homology-transfer.md` | `add-pocket-homology-transfer` | pocket-homology-transfer | 2, 3, 6 | mcp-structures-interactions; boltz, chai1 or alphafold2 for missing structures |
| 11 | `11_add-promiscuity-assessment.md` | `add-promiscuity-assessment` | promiscuity-assessment | 2, 4, 6 | mcp-zinc |
| 12 | `12_add-agent-orchestration.md` | `add-agent-orchestration` | agent-orchestration | 3, 4, 5, 6, 7, 8, 9, 10, 11 | customize, skill-creator |
| 13 | `13_add-literature-evidence-mining.md` | `add-literature-evidence-mining` | literature-evidence-mining | 2, 3, 4, 12 | literature-review, mcp-pubmed, mcp-literature, mcp-biorxiv, pdf-explore |
| 14 | `14_add-validation-harness.md` | `add-validation-harness` | validation-harness | 2, 5, 6, 7, 8, 10 | self-awareness |
| 15 | `15_execute-synthesis-reaction-mining.md` | `2026-12-20-add-synthesis-reaction-mining` | synthesis-reaction-mining | 2, 3, 4, 9, 13 | - |

**Prompt 15 is an execution prompt, not a proposal prompt.** Prompts 01–14 ask an agent to *create*
an OpenSpec change; prompt 15's change already exists in `openspec/changes/` with a full proposal,
design, delta spec and 28-task list, and already passes `openspec validate --strict`. It was added
on 20 December 2026 after an audit found that the repository's 10 hand-exported reaction records
cover 2 ligands against a bromodomain-ligand universe of 10^3–10^4 compounds, and that no archived
change covers reaction or retrosynthesis data at all. The prompt carries that audit, the rationale
and the execution rules; it is written to be handed to any implementing agent, including Codex.

Skills are loaded by name with the `skill` tool, for example `skill({skill: "literature-review"})`; they have no filesystem path of their own. "-" means no installed skill applies. This installation has no RDKit, medchem, ADMET, retrosynthesis, fragment-network or patent-chemistry skill, so Prompt 04 relies on the K-Dense bundles named in the context file.

## Build order

1. Prompt 01 — `bootstrap-openspec-project`
2. Prompt 02 — `add-evidence-ledger`
3. Prompt 03 — `add-target-curation`
4. Prompt 04 — `add-chemistry-curation`
5. Prompt 05 — `add-inhouse-screen-ingest`
6. Prompt 06 — `add-structure-evidence-mining`
7. Prompt 09 — `add-bioactivity-db-mining`
8. Prompt 07 — `add-chemotype-matching`
9. Prompt 08 — `add-hit-triage-report`  **← Milestone 1 complete after this**
10. Prompt 10 — `add-pocket-homology-transfer`
11. Prompt 11 — `add-promiscuity-assessment`
12. Prompt 12 — `add-agent-orchestration`
13. Prompt 13 — `add-literature-evidence-mining`
14. Prompt 14 — `add-validation-harness`  **← the original fourteen end here**
15. Prompt 15 — execute `2026-12-20-add-synthesis-reaction-mining` (added later; implements an
    already-written change rather than proposing one)

Milestone 1 is the first point at which the system should reproduce the eight-hit triage: Plate 4 B5 at tier A citing 5R4Z, Plate 4 E6 and Plate 5 F8 at tier B, Plate 1 E7, Plate 11 D6 and Plate 5 E9 at tier C, Plate 2 B8 and Plate 4 F6 at tier D. No literature mining is involved. Prompts 10–14 refine and harden it.

## Corrections made while exporting

Three differences from the earlier combined document, found while splitting it into files:

1. **Build order changed: Prompt 09 now precedes 07 and 08.** The earlier order put Milestone 1 before database mining. Re-running the tiering rule on PDB evidence alone shows that Plate 4 E6 and Plate 5 F8 only reach tier B through ChEMBL records (20 ChEMBL substructure matches for E6; ChEMBL nearest-neighbour Tanimoto 0.51 for F8). Without Prompt 09 they fall to tier C, and Milestone 1 would reproduce tiers A and D only. Prompt 07's motif-prevalence figures also draw on ChEMBL.
2. **Prompt 07** gained a fallback: until `pocket-homology-transfer` (Prompt 10) exists, chemotype associations are keyed on `target_domain_id` and marked `group = ungrouped`. The original text required domain groups that would not yet exist.
3. **Prompt 08** now states that tier B depends on `add-bioactivity-db-mining`.

Every file also gained a *Prerequisite changes* line at the top. No other prompt text was altered.

## Decisions to settle before Prompt 12

- **Conflict arbitration policy** when sources disagree about the same compound and target: source hierarchy, recency, assay type, or retain both. This is a scientific decision, not an engineering one.
- **Where the pocket reference alignment comes from**: one reference structure, a curated family alignment, or a structure-based alignment over all available bromodomain structures.
- **Human review budget for Prompt 13.** The best published extraction system reports a biotriplet F1 of 0.32, so the review queue, not the code, limits throughput. Decide how many papers per week a curator can process before scoping the literature agent.
- **Vendor or depend.** BioMiner and the K-Dense bundles are MIT-licensed; a pinned vendored copy is safer for reproducibility than tracking upstream.

## Known limits

- The reference triage in Prompt 08 was produced with eleven hand-written acetyl-lysine motif patterns and with matching run against a snapshot of PDB and ChEMBL 37 as of 30 October 2026. The motif library is the core asset of Prompt 07 and does not yet exist in curated form.
- Star counts, licences and last-push dates in the context file reflect the 30 October 2026 check and will drift.
