# Bromodomain synthesis reactions

The structured-corpus scope for this publication is `complete_named_inputs`. `complete_named_inputs` covers the pinned Lowe and ORD members listed in `route-run.json`. `pilot_excerpt` covers only the specified sample. The run lists the processed archives, shards and partition counts. `manifest.json` lists the separate coverage of the patent index, patent full text, and reviewed articles, including omissions, source failures and pending terms.

Each record carries its source licence. The manifest lists pinned source revisions, terms and attribution. Restricted sources and their redistributions are refused. Network access defaults to deny. Enabled requests use a fixed host allowlist and only ledger-verified public ligand identities can be transmitted.

`exports/` contains separate per-step, route, annotation and coverage files by record type. The manifest counts step occurrences across routes and gives distinct pinned source record counts. The tables distinguish full InChIKey matches from first-block candidates. Patent disclosure leads are tracked in the acquisition coverage. Known gaps in precursor routes and unresolved training overlap are recorded explicitly.

`disclosures/surechembl.jsonl.gz` contains SureChEMBL patent disclosure leads. Its source terms and joins are recorded in the manifest.

Extract the records download, then run `uv run --locked bromodomain-triage-reactions verify /path/to/records` from the repository root. See the [replay guide](replay/README.md) for the frozen inputs and source receipts.

## Source attribution

- **ACS AuthorChoice (noncommercial)**. Fish PV et al. Identification of a Chemical Probe for Bromo and Extra C-Terminal Bromodomain Inhibition through Optimization of a Fragment-Derived Hit. J. Med. Chem. 2012, 55(22), 9831–9837. https://doi.org/10.1021/jm3010515. This is an unofficial adaptation of an article that appeared in an ACS publication. ACS has not endorsed the content of this adaptation or the context of its use.
- **ACS AuthorChoice (noncommercial)**. https://pubs.acs.org/doi/10.1021/jm200640v Hewings DS, Wang M, Philpott M, Fedorov O, Uttarkar S, Filippakopoulos P, Picaud S, Vuppusetty C, Marsden B, Knapp S, Conway SJ, Heightman TD. 3,5-Dimethylisoxazoles Act As Acetyl-lysine-mimetic Bromodomain Ligands. J Med Chem 54(19), 6761–6770 (2011). © 2011 American Chemical Society. This is an unofficial adaptation of an article that appeared in an ACS publication. ACS has not endorsed the content of this adaptation or the context of its use.
- **CC BY 4.0**. Picaud S et al. Promiscuous targeting of bromodomains by bromosporine identifies BET proteins as master regulators of primary transcription response in leukemia. Sci Adv 2(10), e1600760 (2016). Synthesis procedures adapted into structured reactions. https://doi.org/10.1126/sciadv.1600760
- **CC BY-NC 4.0**. Drouin L et al. Structure Enabled Design of BAZ2-ICR, A Chemical Probe Targeting the Bromodomains of BAZ2A and BAZ2B. J Med Chem 58(6), 2553–2559 (2015). Supporting Information. https://doi.org/10.1021/jm501963e.s001
- **CC BY-NC 4.0**. Fish PV et al. Supporting Information for Identification of a Chemical Probe for Bromo and Extra C-Terminal Bromodomain Inhibition through Optimization of a Fragment-Derived Hit. ACS Figshare, item 2021478, file 3592767; https://doi.org/10.1021/jm3010515.s001. CC BY-NC 4.0.
- **CC BY-NC 4.0**. Hewings DS, Wang M, Philpott M, Fedorov O, Uttarkar S, Filippakopoulos P, Picaud S, Vuppusetty C, Marsden B, Knapp S, Conway SJ, Heightman TD. 3,5-Dimethylisoxazoles Act As Acetyl-lysine-mimetic Bromodomain Ligands. J Med Chem 54(19), 6761–6770 (2011). © 2011 American Chemical Society. Supporting Information, adapted into structured reaction data. https://doi.org/10.1021/jm200640v.s001
- **CC-BY (ACS AuthorChoice)**. Chen P et al. Discovery and Characterization of GSK2801, a Selective Chemical Probe for the Bromodomains BAZ2A and BAZ2B. Journal of Medicinal Chemistry 59(4), 1410–1424 (2016). https://doi.org/10.1021/acs.jmedchem.5b00209
- **CC-BY-SA-4.0**. Kearnes et al., The Open Reaction Database, J. Am. Chem. Soc. 2021, 143, 18820–18826, doi:10.1021/jacs.1c09820.
- **CC0-1.0**. Lowe, Daniel (2017). Chemical reactions from US patents (1976–Sep2016). Figshare, version 1. https://doi.org/10.6084/m9.figshare.5104873.v1
