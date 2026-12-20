# Bromodomain synthesis reaction collection

[Open the interactive synthesis catalog](https://tevang.github.io/bromodomains/) to filter by
quality, follow synthetic steps and enlarge 2D structures in your browser.

The [dataset release](https://github.com/tevang/bromodomains/releases/tag/synthesis-reactions-2026-12-20) contains the following downloads.

| Download | Contents |
| --- | --- |
| [Offline synthesis catalog](https://github.com/tevang/bromodomains/releases/download/synthesis-reactions-2026-12-20/bromodomain-synthesis-catalog.zip) | Unzip and open `catalog/index.html` in your browser. Select **Individual reactions** to review distinct reactions by quality, or **Synthesis routes** to follow each synthetic sequence. Click any molecule to enlarge its structure. |
| [Full reaction publication](https://github.com/tevang/bromodomains/releases/download/synthesis-reactions-2026-12-20/bromodomain-reaction-records.tar.gz) | Extract beside the catalog to get the complete `records/` directory, both CSV and JSON exports, source receipts, the typed store and separate SureChEMBL patent disclosures. |
| [Replay inputs](https://github.com/tevang/bromodomains/releases/download/synthesis-reactions-2026-12-20/bromodomain-replay-inputs.zip) | Reviewed source files, admission evidence and the 133 original normalization receipts. See the [replay guide](../../data/reactions/replay/README.md). |

The catalog covers **5,823 distinct source reactions** across **16,762 routes**. The production scan covered 6,177,465 records from pinned Lowe USPTO and Open Reaction Database inputs. It matched products against the public bromodomain ligand snapshot, preserving exact full-InChIKey matches and connectivity-only candidates as separate categories. Primary articles provided the documented routes. Corpus-derived links are candidate connections between source records.

## Retrieved records

After extracting the full publication, use the following paths under `records/`.

| Path | Contents |
| --- | --- |
| `exports/text_mined/steps.csv` and `exports/text_mined/routes.json` | 151,395 step occurrences across 16,757 corpus-derived routes. |
| `exports/reported/steps.csv` and `exports/reported/routes.json` | 27 step occurrences across five primary literature routes. |
| `manifest.json`, `route-run.json` and `README.md` | Pinned inputs, source terms, coverage, file digests and reaction counts. |
| `disclosures/surechembl.jsonl.gz` | Patent associations kept separately from reaction records. |

The publication digest is `e9149e751376d504dc68a77164020dc3b61731013eeda4ff51c32192aeea9dfa`. The catalog reuses grades and 2D drawings when a source reaction occurs in several routes. From a repository clone, verify the extracted data with `uv run bromodomain-triage-reactions verify /path/to/records`.

The [reaction quality CSV](reaction-quality.csv), [route quality CSV](route-quality.csv) and [quality summary](quality-summary.json) are also available directly in Git. Consult the [publication manifest](../../data/reactions/manifest.json) and [source attribution](../../data/reactions/README.md) for per-source terms. ORD data retain CC BY-SA 4.0, and some literature sources carry noncommercial terms. SureChEMBL disclosures use **EMBL-EBI SureChEMBL bulk data** under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [SureChEMBL bulk data attribution](https://ftp.ebi.ac.uk/pub/databases/chembl/SureChEMBL/bulk_data/README.txt)

## Quality criteria

| Overall reaction grade | Distinct source reactions | Route step occurrences | Criteria |
| --- | ---: | ---: | --- |
| Good | 26 | 26 | A reviewed, compound-specific primary procedure includes experimental conditions and a reported yield, and passes the structure and source mapping checks. |
| Medium | 4,327 | 89,896 | Passes the structure and source mapping checks. Evidence is limited to a source corpus, a scheme or an incomplete procedure. |
| Poor | 1,470 | 61,500 | A recorded reactant or product is unavailable or unparseable, the inputs already contain every recorded product, a product heavy element is missing from the supplied input structures, or the source maps conflict. |

The structure check uses the deposited molecular structures of the reactants and products. As-deposited agents are included when checking the available input elements and maps. Workup components are excluded from those checks. The atom-map check flags duplicate numbers and product maps without a consistent element and isotope on the input side when both sides carry maps. A missing map or condition is recorded as a gap. Element checks flag missing information in the supplied structural representation and do not infer missing reagents or enforce overall stoichiometric balance.

The route grade begins with its lowest step grade. An unchanged selected route product or a cycle in the link graph makes the route poor. Corpus-derived links cap a route at medium. A route can have substantial precursor gaps at any grade. The route view reports the count of steps, length of the longest linked sequence, branching steps and precursor stops. It distinguishes links documented in primary evidence from links inferred by matching structures. Connectivity-only ligand matches stay explicitly marked.

## AFM training and evaluation

**Zero records in this publication are directly ready for AFM training or evaluation.** The quality categories assess overall synthesis evidence. AFM requires validated elementary steps with all atoms mapped, including explicit hydrogen nodes, and consistent chemical states along a pathway. Source atom maps are screened for obvious problems and do not establish that a mapped mechanism is valid. Training overlap is unresolved for all 5,823 source reactions, so the collection has no verified disjoint evaluation split. See the [AFM input guide](../Flow_Matching_Input_Formats_and_Run_Guide.md).

The selected products of upstream synthetic steps are shown as intermediate products. Reagents, solvents, conditions and yields are displayed when the source provides them. The 2D depictions omit atom-map labels for readability and retain source fragments and stereochemistry where parsable. A standardized parent depiction is labeled when used as a fallback. The legacy reaction tables are included in [published_routes](../published_routes/).

## Rebuild the quality outputs

Run [build_catalog.py](build_catalog.py) with an RDKit-enabled Python interpreter. Use new paths for a review build, since the asset directory must be empty. The builder reads the verified store shards, route links and overlap receipts, and reconciles counts against the published manifest.

```bash
python build_catalog.py --records /path/to/records --assets /path/to/new/assets --reports /path/to/new/reports
```
