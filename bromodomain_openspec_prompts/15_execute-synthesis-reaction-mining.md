# Prompt 15 — execute `add-synthesis-reaction-mining`

**This prompt is different in kind from prompts 01–14.** Those asked an agent to *create* an
OpenSpec change proposal. This one asks you to *implement* a change that already exists, is already
written in full, and already passes `openspec validate --strict`. Do not rewrite the proposal, the
design or the delta spec. Implement them.

Change id: `2026-12-20-add-synthesis-reaction-mining`
Capability: `synthesis-reaction-mining`
Change directory: `openspec/changes/2026-12-20-add-synthesis-reaction-mining/`

---

## Part 1 — Why this change exists

The user asked a specific question: the repository's `public_chemical_reaction_data/` folder holds
**10 overall reaction records covering 2 ligands**, and they wanted to know whether those represent
all the publicly available chemical reaction data usable for training and validating Arrow Flow
Matching (AFM) on the synthesis of bromodomain ligands.

An audit of every OpenSpec change, its artifacts and the generated results in the repository was
run to answer it. **The answer is no, by a wide margin.** The audit findings, each independently
reproducible from the repository, are:

| Check | Result |
| --- | --- |
| Archived OpenSpec changes covering reaction or retrosynthesis data | **none of 14** |
| `retrosynth`, `USPTO`, `reaction record`, `reaction smiles`, `synthetic route` in `openspec/specs/` | **zero occurrences** |
| `literature-evidence-mining` scope | compound–target bioactivity; patent chemistry explicitly excluded |
| `bioactivity-db-mining` scope | measured activity and assay metadata; no synthetic chemistry |
| Reaction records anywhere under `data/` | **none** |
| Distinct bromodomain-active compound structures in the committed stores | **97,614** (ChEMBL), 22,695 (PubChem), 20,431 (BindingDB) |
| Bioactivity records / UniProt accessions covered | 286,369 records / 42 accessions |
| Ligands with any reaction record | **2** |

Three conclusions follow:

1. **The gap is structural, not incidental.** The 10 records were hand-exported from the local
   AFM/FlowER benchmarking bundle. They have no capability, no provenance contract, no licence
   record, no manifest and no regression test. Nothing in the spec-driven workflow produced them
   and nothing in it would reproduce them. The repository's own
   `public_chemical_reaction_data/README.md` states the finding plainly: *"Published synthesis-route
   collection has no archived OpenSpec change."*
2. **The ligand universe is four orders of magnitude larger than the covered set.** Even after
   filtering 97,614 distinct ChEMBL structures down to confirmed binders above a potency cut, the
   set of compounds identified as binding a bromodomain is in the 10^3–10^4 range. Two is a
   benchmark sample.
3. **Public reaction corpora already contain much of this chemistry and have never been queried.**
   The USPTO text-mined reaction set (~1.8 M reactions, public domain) and the Open Reaction
   Database (CC-BY-SA 4.0) both predate this repository. The published BET/BRD probe series — JQ1,
   I-BET762, I-BET151, OTX-015, ABBV-075, bromosporine, PFI-3, PFI-4, BAZ2-ICR, GSK2801, LP99 and
   the rest of the SGC probe set — carry full experimental sections, and their patent families are
   indexed in SureChEMBL.

There is also a methodological reason this cannot be left as it is. AFM and FlowER are trained on
mechanistic elementary steps generated from **overall reaction records**. If AFM is trained on
USPTO and then evaluated on bromodomain routes that were themselves mined from USPTO, the
evaluation is contaminated and the resulting number is meaningless. Ten records can neither train
nor honestly validate anything, and the provenance needed to build a clean held-out split cannot
be reconstructed after the fact — it has to be recorded at curation time. That is the central
reason this change is specified now rather than improvised later.

## Part 2 — What the change is for

`synthesis-reaction-mining` acquires, filters and curates publicly available chemical reaction
records whose products or route intermediates are compounds identified as binding **any
bromodomain, in any organism**, and emits a dataset usable for retrosynthesis planning and for
AFM/FlowER input generation. For every curated ligand it records **which bromodomain protein or
proteins it binds and the organisms those proteins come from**.

It is deliberately *not*: a model, a trainer, a benchmark, a retrosynthesis engine, or an
atom-mapping algorithm. It is a corpus with known provenance, known licences, known coverage and
known gaps.

### The six design decisions, and why they are not negotiable

Read `design.md` for the full reasoning. In summary:

1. **Reaction records are not ledger rows.** The ledger is the only inter-agent channel for
   assertions about *a compound and a protein*. A reaction asserts something about *a compound and
   another compound*; forcing it into the ledger would corrupt that invariant. The reaction store
   is its own append-only store. It **reads** the ledger to fix which compounds are in scope and to
   annotate them, and writes nothing back. The annotation table is a projection of ledger rows
   carrying their identifiers, never a new source of binding claims.
2. **Exact identity only.** Similarity, scaffold, MCS and name matching all admit chemistry that is
   not the ligand's chemistry — precisely the failure mode that poisons a retrosynthesis training
   set. The single concession is the InChIKey first block, which tolerates salt, stereo and isotope
   differences; the matched comparison is always recorded, so a stereo-tolerant match can never be
   mistaken for an exact one. Finding 4 of the house findings is the empirical backing: at fragment
   size the hits' Murcko scaffolds are benzene, pyridine, pyrazole, thiazole and pyrimidine, so
   scaffold-level matching carries no information here.
3. **Match on products, then expand upstream.** Matching only final products discards the
   intermediates that make a route a route. Matching every participant admits unrelated reactions
   that merely use a ligand as a reagent. So: match products, then recurse to precursors to a
   bounded depth, recording each step's position. Unresolved precursors are recorded gaps, never
   inferred.
4. **Reported and generated chemistry never pool.** The project already separates measurement from
   inference. The mechanistic-dataset generator that turns overall reactions into atom-mapped
   elementary steps is an inference engine; the 27 template-generated steps in the current bundle
   are not experimental records. Keeping the types apart is what later lets anyone state honestly
   what a model was tested on.
5. **Leakage control is a curation-time obligation.** Source corpus, publication or patent
   identifier, year, matched ligand identity and universe-snapshot digest go on every record, so
   overlap with a training corpus can be computed and excluded rather than discovered afterwards.
6. **Egress stays default-deny.** Only ledger-public ligand structures may appear in an outbound
   query, to allowlisted public hosts, with the excluded confidential count recorded explicitly so
   that an empty exclusion cannot be confused with a silent leak.

### Sources: admitted and refused

Admitted, each under a versioned manifest recording distribution identity, immutable revision,
retrieval provenance, content digest and **data licence**:

- **USPTO text-mined reactions (Lowe)** — ~1.8 M reactions from US grants and applications, public
  domain. Highest volume; most likely to hold patented BET/BRD chemistry. Weak on reported yields,
  noisy on reactant/reagent role assignment.
- **Open Reaction Database** — CC-BY-SA 4.0, requires citation. Smaller and much cleaner; its
  schema preserves reagents, solvents and conditions properly.
- **Revision-pinned cleaned redistributions** of either, admitted by immutable revision only, never
  by "latest".
- **Europe PMC open-access experimental sections**, routed through the *existing*
  `literature-evidence-mining` retrieval, snapshotting, retraction-check and five-papers-per-ISO-week
  curator budget. Do not build a second literature stack.
- **SureChEMBL patent families**, as a ligand-to-patent index with attribution; procedures are then
  read from public patent full text.

Refused by standing policy, recorded as `source_refused` with the reason: **Reaxys, SciFinder and
other CAS products, Pistachio**, and any subscription or vendor corpus whose terms forbid
redistribution or automated extraction. A refused source is never approximated by a mirror, a
partial scrape or generated chemistry, and is never reported as "no bromodomain reactions found".

Note the apparent tension and why it is not one: `literature-evidence-mining` excludes patent
chemistry **for bioactivity claims**. This change admits patent **reactions**, a different claim
type. State the boundary in code comments and docs so the two specs do not read as contradictory.

### Scale expectation — a bound, not a promise

The admitted corpora hold on the order of 10^6 reactions; the ligand universe after a binding
filter is on the order of 10^3–10^4 compounds. Exact-identity product matching against USPTO and
ORD is expected to return a four-figure to low five-figure number of steps. The open-access
experimental-section route is capped by the existing curator budget and will contribute tens of
high-quality routes per quarter, not thousands. **Do not tune the matcher to hit a number.** If the
yield is lower than this estimate, report the real figure and the reason; a smaller honest corpus is
the deliverable, and the estimate is mine, not a requirement.

## Part 3 — How to execute it

### Before you start

```bash
openspec validate 2026-12-20-add-synthesis-reaction-mining --strict --no-interactive   # must pass
openspec validate --specs --strict --no-interactive                                     # 13 pass
uv run pytest -q -m "not online"                                                        # green base
```

Read, in this order: `openspec/project.md`, the change's `proposal.md`, `design.md`,
`specs/synthesis-reaction-mining/spec.md`, `tasks.md`. Then
`public_chemical_reaction_data/Flow_Matching_Input_Formats_and_Run_Guide.md` sections 2.3–2.4 for
the exact AFM/FlowER input formats the export in task 7.2 must target, and
`public_chemical_reaction_data/published_routes/bromodomain_ground_truth_routes.csv` for the column
vocabulary the 10 legacy records already use — the new per-step export should be a superset of it,
so task 7.3 can reproduce the legacy file as derived output.

### Working rules

- Work in a branch or worktree off green `main`. Never implement on `main`.
- Implement `tasks.md` in order: 28 tasks in 7 sections. Section order is dependency order —
  manifests and licences before adapters, universe before matching, matching before routes, store
  before exports.
- Tick a task box only when the verification *named in that task* passes. Task lines are written as
  "implement X; verify Y" — Y is the acceptance condition, and it is usually the harder half.
  Several tasks require a spy asserting a call was **not** made (1.3, 1.4, 3.5); an assertion that
  no request was issued is required, a comment is not.
- Put code in `src/bromodomain_triage/reactions/`, mirroring the existing capability packages.
  `src/bromodomain_triage/bioactivity/` is the closest structural precedent: look at its store,
  manifest and per-target shard layout, and mirror it for `data/reactions/`.
- Reuse, do not reimplement: chemistry standardisation from `chemistry/`, target identity and
  UniProt resolution from `targets/`, ledger reads from `ledger/`, literature retrieval and the
  curator budget from `literature/`.
- Add offline fixtures as small committed corpus excerpts. Mark live-corpus, SureChEMBL, patent
  full-text and Europe PMC tests `@pytest.mark.online`.
- `uv run pytest -q -m "not online"` before every commit. The existing eight-hit triage replay must
  stay unchanged — if it moves, you have broken something.
- Add a console script `bromodomain-triage-reactions` to `pyproject.toml` alongside the existing
  three.

### The delta spec is the contract

If implementation shows a requirement is wrong or unimplementable, amend the spec **in this change**
and re-validate. Do not implement around it silently and do not leave the spec describing behaviour
the code does not have.

### Hard refusals

- Never fabricate a reagent, solvent, condition, yield, citation, organism, taxon or model score
  the source does not report. Absent fields stay explicitly absent — not defaulted, not imputed,
  not filled from a series average.
- Never weaken exact identity to similarity, scaffold, substructure or name matching to raise a
  record count.
- Never report a refused, unavailable or failed source as an empty result.
- Never pool record types the spec keeps distinct.
- Never invent intermediates, reagents or conditions to close a route gap.
- Organism comes from the curated domain's UniProt record. Never from free-text assay descriptions,
  never guessed from a protein name.

### What you must not do

Do not merge, do not push, do not archive, and do not mark the change complete — human approval
gates all three, per `README.md`'s delivery gates, and that holds even when every test passes and
every box is ticked. Do not edit
`public_chemical_reaction_data/published_routes/` by hand; task 7.3 regenerates it as derived
output and the regenerated file must reproduce the legacy figures rather than be edited to match.

### Definition of done

All 28 boxes ticked with their verifications passing; `openspec validate --strict` green for the
change and for `--specs`; `uv run pytest -q -m "not online"` green; `data/reactions/` manifest
present with per-type counts, per-source licences and shard digests that verify; the 10 legacy
records re-ingested as `reported` records and `published_routes/` regenerated from the store; and a
written statement of actual coverage and actual known gaps — including which of the named probe
compounds got routes and which did not, and why.

Report the real numbers. A corpus of 3,000 well-provenanced steps with a documented list of
ligands it failed to cover is a success. A corpus of 30,000 steps admitted on scaffold similarity
is a failure that will not be visible until someone trains on it.
