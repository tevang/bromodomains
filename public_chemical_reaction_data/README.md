# Public bromodomain synthesis reactions

See the [expanded synthesis collection](synthesis-reaction-mining/README.md) for the full dataset, interactive chemistry catalog, and AFM eligibility assessment.

## Legacy reaction collection

The local collection contains **10 overall reaction records for two ligands**. Nine belong to the main synthesis routes and one describes an alternative final coupling reported for the PFI-1 series. Both final products have human BRD4 BD1 cocrystal structures.

| Final product | Reaction records | Primary synthesis and human binding sources |
| --- | ---: | --- |
| Hewings compound 4d (CHEMBL1828986) | 6 | [Hewings et al., Schemes 2–3](https://doi.org/10.1021/jm200640v), [PDB 3SVG](https://www.rcsb.org/structure/3SVG) |
| PFI-1, compound 17 (CHEMBL2179387) | 3 main + 1 alternative | [Fish et al., Scheme 1 and experimental section](https://pmc.ncbi.nlm.nih.gov/articles/PMC3506127/), [PDB 4E96](https://www.rcsb.org/structure/4E96), [SGC activity data](https://www.thesgc.org/chemical-probes/pfi-1) |

| File | Contents |
| --- | --- |
| [Reaction steps (CSV)](published_routes/bromodomain_ground_truth_routes.csv) | One row per reaction with reactant and product SMILES, reagents, solvent, conditions, reported yield, compound identifiers, and source location and evidence basis. |
| [Synthesis routes (JSON)](published_routes/bromodomain_routes.json) | The same steps grouped by final product and ordered along each route. |
| [Local database matches (CSV)](published_routes/local_db_match_evidence.csv) | 230 ChEMBL, BindingDB and PDB matches from the benchmark bundle. These are connectivity-level cross-references for route compounds and related structures. The final-product binding evidence is identified in the reaction files. |
| [PubChem cross-references (JSON)](published_routes/pubchem_lookup.json) | 20 lookup entries for route species, as stored in the benchmark bundle. |

The source for the export is the `routes/` directory in the original local AFM/FlowER test set. The original route tables remain in that archive. The exported versions add per-step source references. For route A, the Supporting Information confirms the A1–A4 yields, identifies the acid as compound 11, and gives the initial temperatures for A3 and A4. [Hewings Supporting Information, pp. S15–S17](https://citeseerx.ist.psu.edu/document?doi=3365b32ceada4ce90870e102cfb36deedfcf8728&repid=rep1&type=pdf).

Eight records have a reported yield. B1 is documented in the Fish reaction scheme and in the discussion of compound 10. B3alt is a series-level alternative that the original benchmark instantiated for PFI-1. The main article reports the compound-specific PFI-1 procedure under B3. B2 was isolated as the acetate salt, while its SMILES represents the neutral parent. [Fish et al., Scheme 1 and experimental section](https://pmc.ncbi.nlm.nih.gov/articles/PMC3506127/).

The archive also contains 27 template-generated elementary steps for model benchmarking. The [flow-matching guide](Flow_Matching_Input_Formats_and_Run_Guide.md) describes how they were generated. Coverage here is the reaction collection already present in the repository as of 2026-12-18.

## OpenSpec audit before synthesis-reaction mining

As of the 2026-12-18 audit, all **14 planned changes were archived**, with **245 of 245 task boxes checked** and no active change. The local delivery record reports that all 14 were merged and archived. Strict validation passed for all **13 current capability specs**. The bootstrap change established the project and has no separate capability spec. The validation-harness archive is at commit `3df6108`.

The archive delivery record reports 1,084 offline tests passed, with one skipped. The fresh audit passed 238 focused offline tests for literature and bioactivity mining and verified all three committed bioactivity store manifests against their shards. The fresh full-suite run was stopped before completion. Live services were outside the fresh test run.

| Archived change | Checked tasks |
| --- | ---: |
| Bootstrap OpenSpec project | 10/10 |
| Chemistry curation | 11/11 |
| Evidence ledger | 11/11 |
| In-house screen ingest | 12/12 |
| Structure evidence mining | 19/19 |
| Target curation | 14/14 |
| Bioactivity database mining | 32/32 |
| Chemotype matching | 15/15 |
| Hit triage report | 23/23 |
| Pocket homology transfer | 16/16 |
| Promiscuity assessment | 17/17 |
| Agent orchestration | 27/27 |
| Literature evidence mining | 25/25 |
| Validation harness | 13/13 |

The [bioactivity mining spec](../openspec/specs/bioactivity-db-mining/spec.md) covers measured activity and assay metadata. Its committed manifests list 181,576 ChEMBL, 65,155 PubChem and 39,638 BindingDB records. PubChem recorded eight failed assay fetches and five exclusions under the assay size cap. The local delivery record also documents a historical BindingDB outage and retention of an earlier successful snapshot. [ChEMBL manifest](../data/bioactivity/chembl/manifest.json), [PubChem manifest](../data/bioactivity/pubchem/manifest.json), [BindingDB manifest](../data/bioactivity/bindingdb/manifest.json).

The [literature mining spec](../openspec/specs/literature-evidence-mining/spec.md) implements explicit, curator-reviewed extraction of compound–target bioactivity and places patent chemistry outside its scope. The audit found neither a production literature publication run nor synthesis reaction records under `data/`. Published synthesis-route collection has no archived OpenSpec change. The two routes above were collected in the separate local benchmarking bundle.

Other recorded data dependencies are the [unconfigured ZINC availability service](../data/triage/hit_triage_dossier.md) and [homology calibration awaiting a paired screen](../data/homology/calibration_status.json).
