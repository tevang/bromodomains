# Context, reusable projects and Claude Science skills

Background for the prompts in this folder. Not itself a prompt: read it once, or give it to the agent as reference. Verified against the GitHub and arXiv APIs on 30 October 2026.

Conventions assumed (OpenSpec, Fission-AI): `openspec/specs/<capability>/spec.md` is the source of truth; each change lives in `openspec/changes/<change-id>/` with `proposal.md`, optional `design.md`, `tasks.md`, and delta specs at `specs/<capability>/spec.md`. Change IDs are verb-led kebab-case. Delta files use `## ADDED Requirements` / `## MODIFIED Requirements` / `## REMOVED Requirements`, each `### Requirement:` written with SHALL/MUST and carrying at least one `#### Scenario:` block (four hashes) with bolded **GIVEN** / **WHEN** / **THEN** lines. Validate with `openspec validate <change-id> --strict --no-interactive`.

---

## Part 0 — What already exists, and what you should not rebuild

Everything in this section was verified against the GitHub API and the arXiv API on 30 October 2026. Star counts and last-push dates are from that check. The full table with licences and reuse notes is in `reusable_projects_landscape.csv`.

**Adopt rather than rebuild:**

| Need | Take | Why |
|---|---|---|
| Literature → bioactivity triplets | **BioMiner** (`jiaxianyan/BioMiner`, MIT, 99★) | A multi-modal agentic system built for exactly this task, with open-weight OCSR (MolGlyph) and a 32B extraction model (BioMiner-Instruct), a benchmark (BioVista), and a human-in-the-loop UI. Its reported biotriplet extraction F1 is **0.32** (up from 0.22). That number is the single most important planning input in this document: automated literature extraction is not a solved problem, so the literature agent must be built last, scoped narrowly, and reviewed by a human. |
| Agent-team decomposition for medchem papers and patents | **AgenticMedChem** (`xche-YDS/AgenticMedChem`, MIT, 44★) | Already splits the job into MolAgent, BioAgent, SynAgent, TargetAgent, SARAgent, ReviewerAgent and a MarkushGenusAgent for claim-1 generic formulae. The ReviewerAgent's verify-against-source pattern is the part worth copying. |
| Supervisor / sub-agent topology and agent evaluation | **langdmta-lab** (`MolecularAI/langdmta-lab`, Apache-2.0) | The open release of AstraZeneca's LLM multi-agent drug-discovery system: a supervisor delegating to Design, Synthesis, Analyzer and Utility sub-agents, each exposed as its own MCP server, with LangFuse tracing and an evaluation pipeline. |
| Run persistence, checkpoints, audit records, tool registry | **SABLE** (`molecularmodelinglab/SABLE`, Apache-2.0; arXiv 2608.11483, "A Modular Agentic Framework for Synthetically Constrained Multi-Objective Hit-to-Lead Optimization") | Node/edge graph, FastAPI + Celery workers, Postgres with Alembic migrations, persistent runs with audit records, and a declarative tool registry (`config/tools.yml`, `config/properties.yml`). This is the infrastructure shape the evidence ledger needs. |
| OCSR ensembling with human review | **MARCUS** (`Kohulan/MARCUS`, MIT) and **BioChemInsight** (`dahuilangda/BioChemInsight`, MIT) | MARCUS routes structures through DECIMER + MolNexTR + MolScribe and keeps a curator in the loop; BioChemInsight adds patent handling and activity unit normalisation. |
| Generic cheminformatics tool layer | **K-Dense bundles** (`K-Dense-AI/drug-discovery-agent-skills`, MIT; `K-Dense-AI/scientific-agent-skills`, MIT, 55k★) | RDKit, datamol, medchem, ADMET, docking, chemical-space and patent-landscape skills. Install as the substrate under your own agents. |
| Fragment rules and alert catalogues | **`datamol-io/medchem`** (Apache-2.0) | Rule-of-Three, PAINS/BRENK/NIBR/Lilly sets, complexity metrics, as deterministic code. |
| Activity standardisation and matched pairs | **`MolecularAI/NonadditivityAnalysis`** (Apache-2.0) | Conventions for standardising activity data before matched-pair analysis. |
| Fragment placement, if a design step is added later | **`matteoferla/Fragmenstein`** (MIT, 211★) | Use the `Wictor` (RDKit) or `OpenVictor` (OpenMM) path. Note: `oxpig/Fragmenstein` is a stale mirror last pushed 2024-02-22, and `oxpig/fragment_network_merges` has not been touched since 2022 — reference, not dependency. |

**Design references with no usable code for this problem:** Mozi (arXiv 2603.03655, governed control plane, role-based tool isolation — no public repo found), CLADD (arXiv 2502.17506), MADD (`sb-ai-lab/MADD`), Prompt-to-Pill (`ChatMED/Prompt-to-Pill`).

**Nothing public implements fragment-hit evidence triage.** The gap identified in the earlier survey holds up: the reusable material is extraction, orchestration and cheminformatics plumbing. The pocket-level homology transfer, the acetyl-lysine motif library and the evidence tiering are yours to build.

### Claude Science skills to load

This installation carries 77 skill documents: 41 authored skills and 36 generated `mcp-*` connector references. They are addressed **by name** through the `skill` tool — `skill({skill: "literature-review"})` loads that skill's `SKILL.md`; there is no filesystem path to hand to an external tool. Where a prompt below says *load `X`*, it means that call. The paths, in catalogue terms, are `<skill-name>/SKILL.md`.

Relevant to this workflow:

- **Data acquisition:** `mcp-chembl` (compound/target search, bioactivities, mechanisms, ADMET), `mcp-chemistry` (PubChem, ChEBI, Rhea, **BindingDB affinities**), `mcp-zinc` (ZINC22 purchasable space, supplier resolution, similarity search), `mcp-structures-interactions` (PDB structures, `pdb_get_ligands`, AlphaFold), `mcp-protein-annotation` (**InterPro/Pfam domains**, `get_domain_architecture`), `mcp-genes-ontologies` (`get_uniprot_entries`), `mcp-websearch`
- **Literature:** `mcp-pubmed` (search, abstracts, PMC full text, copyright status), `mcp-literature` (OpenAlex, arXiv), `mcp-biorxiv`, and the authored **`literature-review`** skill, which is the house discipline for grounding claims in retrieved sources, avoiding fabricated citations, handling retractions and calibrating confidence — load it in every literature prompt
- **Documents:** `pdf-explore` (persistent parsed text, per-page scan/extract — for screening reports and papers)
- **Structure and compute:** `diffdock`, `boltz` (co-folding with affinity prediction), `chai1`, `alphafold2`, `esmfold2`, `openfold3`, `remote-compute-ssh`, `remote-compute-modal`, `compute-env-setup`
- **Authoring and introspection:** **`customize`** (the `host.agents.*` / `host.skills.*` SDK — required to create any agent profile or skill), `skill-creator` (authoring and evals), `self-awareness` (`host.query` over run metadata)
- **Reporting:** `figure-style`, `figure-composer`, `paper-narrative`, `docs`
- **Review aid:** `mcp-ketcher-chemistry` (sketcher backing `.ket`/`.mol`/`.sdf` artifacts, for eyeballing extracted structures)

**Absent from this installation and therefore to be supplied by the K-Dense bundles or your own code:** any RDKit, medchem/PAINS, ADMET, retrosynthesis, fragment-network or patent-chemistry (SureChEMBL) skill. RDKit itself is available as a library in a conda environment, not as a skill.

### Findings this build must respect

From the analysis already run on your four screened proteins and eight disclosed CaBdf1-BD2 hits:

1. **Plate 4 B5** (`COCC(=O)NC1=CC=CC(NC(C)=O)=C1`, 222 Da) is graph-identical to PDB component **GWA** bound to the **ATAD2** bromodomain in **5R4Z**, with nine domain contacts including the conserved acetyl-lysine asparagine. The workflow's first validation target is finding this unaided.
2. **Fungal-to-human transfer is weak**: median identity of CaBdf1/Bdf1 bromodomains to the 59 human bromodomains is 32–36%, best match 44–55%, only 51 of 354 pairs at or above 40%. CaBdf1 BD1 vs BD2 is 38% — no closer than to human. *C. albicans* vs *C. auris* orthologues are 74% (BD1) and 80% (BD2).
3. **Cross-campaign recurrence is a promiscuity signal, not evidence**: Plate 5 F8 appears in five PDB entries and Plate 5 E9 in four, none of them a bromodomain.
4. **Scaffold matching is uninformative at fragment size**: the eight hits' Murcko scaffolds are benzene, pyridine, pyrazole, thiazole and pyrimidine.
5. **Hit calling is threshold-dependent**: the CSP cutoff is tuned to keep roughly ten hits per protein, so "hit" is a property of the run.
6. **Your best-measured hit is not your best-supported one**: Plate 11 D6, KD 1.138 ± 0.124 mM, 14 heavy atoms, ligand efficiency 0.287 kcal/mol per heavy atom, has no bromodomain precedent found.
