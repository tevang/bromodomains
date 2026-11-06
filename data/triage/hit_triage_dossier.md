# Disclosed CaBdf1-BD2 fragment-hit triage dossier

## Acceptance triage

Eight disclosed hits are assigned in evaluator order A→B→C→D. Rows are ranked by tier and then maximum reported nearest-neighbour evidence; nearest neighbour scores are rounded only for display. Each evidence-facing claim below carries stable ledger content keys under its hit section.
Binder-set scope: `pdb + chembl`; excluded binder metrics, census context, and citations are omitted.

| Hit | Tier | Motifs | NN PDB | NN ChEMBL | Substructure PDB | Substructure ChEMBL | KD (µM) | LE (kcal/mol/HA) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Plate 4 B5 | A | acetamido-aryl | 1.0 | 0.42 | 1 | 1 | not measured | not derived |
| Plate 5 F8 | B | N-methyl/NH amide (acetyl-lysine mimic); aryl sulfonamide | 0.47 | 0.51 | 0 | 6 | not measured | not derived |
| Plate 4 E6 | B | 1-methyl-pyrazole | 0.28 | 0.35 | 2 | 20 | not measured | not derived |
| Plate 5 E9 | C | N-methyl/NH amide (acetyl-lysine mimic) | 0.42 | 0.29 | 0 | 1 | not measured | not derived |
| Plate 1 E7 | C | aryl sulfonamide | 0.23 | 0.34 | 0 | 1 | not measured | not derived |
| Plate 11 D6 | C | thiazole/thiadiazole amide; urea | 0.28 | 0.28 | 0 | 0 | 1138.0 | 0.287 |
| Plate 2 B8 | D | none | 0.28 | 0.28 | 0 | 0 | not measured | not derived |
| Plate 4 F6 | D | none | 0.27 | 0.27 | 0 | 0 | not measured | not derived |

## Best-measured versus best-supported

Best-measured hit (Plate 11 D6) and best-supported hit (Plate 4 B5) are different molecules; measured affinity never changes the evidence tier.

Citations:
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 11/D6|QLTVHUVZTYCCNJ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=KD`
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 11/D6|QLTVHUVZTYCCNJ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:7RMD/5Z0/A|AXQYYKHQHMDBFK-HNNXBMFYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:9HT2/A1IXF/A|CPUHENVWIHLLEI-UHFFFAOYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:5POU/8U7/B|YCESGSGSKWSGFX-UHFFFAOYSA-N|O95696:560-668`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`

## Tier A/B next experiments

### Plate 4 B5 — tier A

- **Growth vector:** Extend at [*:1] in the public matched-binder variable CC(=O)N1c2ccc([*:1])cc2[C@H](NC(=O)OC(C)C)C[C@@H]1C (binder UIHJJMSWZNYBQU-OYHNWAKOSA-N; the query-side variable remains confidential).
- **Nearest literature analogue:** ZDALGCTWWSVNDR-UHFFFAOYSA-N (pdb Tanimoto 1.000000; pdb_id:5R4Z/GWA/A)
- **Discriminating experiment:** Counter-screen the non-bromodomain exact-lookup context (5QIA, 5QRT, 5RB0, 7H2R) and co-crystallise with CaBdf1-BD2 (Q5A4W8:383-494), distinguishing bromodomain-driven binding from promiscuous binding.
- **Proposal citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5N2L/8J2/A|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2L/8J2/B|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2L/8J2/C|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2L/8J2/D|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2M/8J2/A|UIHJJMSWZNYBQU-OYHNWAKOSA-N|O60885:56-166`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`

### Plate 5 F8 — tier B

- **Growth vector:** Extend at [*:1] in the public matched-binder variable COc1ccc(C(=O)NC(=S)N[*:1])cc1 (binder MHQMGRWLTOOIHZ-UHFFFAOYSA-N; the query-side variable remains confidential).
- **Nearest literature analogue:** MHQMGRWLTOOIHZ-UHFFFAOYSA-N (chembl Tanimoto 0.511628; chembl_activity_id:3771533)
- **Discriminating experiment:** Measure direct binding on the cited cognate bromodomain (Q03164:1633-1767) by SPR, with DSF as an orthogonal readout, discriminating genuine analogue-like bromodomain binding from nonspecific/promiscuous binding.
- **Proposal citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/F8|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:3771533|MHQMGRWLTOOIHZ-UHFFFAOYSA-N|Q03164:1633-1767`

### Plate 4 E6 — tier B

- **Growth vector:** Use the elaboration face of nearest chembl analogue RGABPCIHBXDKPJ-UHFFFAOYSA-N toward the KAc pocket; no extending MMP variable is recorded, so the fallback vector is taken from the cited matched-binder pose/assay context.
- **Nearest literature analogue:** RGABPCIHBXDKPJ-UHFFFAOYSA-N (chembl Tanimoto 0.350877; chembl_activity_id:27316265; chembl_activity_id:27316268; chembl_activity_id:28448969)
- **Discriminating experiment:** Measure direct binding on the cited cognate bromodomain (O60885:348-459, O60885:56-166) by SPR, with DSF as an orthogonal readout, discriminating genuine analogue-like bromodomain binding from nonspecific/promiscuous binding.
- **Proposal citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/E6|QQCDAMDAERICSZ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:27316265|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316265|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:27316268|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316268|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:28448969|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:28448969|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`

## Per-hit evidence and citations

### Plate 1 E7

- **Tier C:** Recognised KAc-mimetic motif(s), without qualifying A/B evidence.
- **Recognised motifs:** aryl sulfonamide.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=none; promiscuity flag=none. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=0, NN=0.229508; ChEMBL active-universe containment=1, NN=0.341463. MMP totals are context only (0 PDB, 1 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** CHEMBL4547512, 6 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** no KD in the sanctioned screen extract.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 1/E7|OLFVKJUZBCQROA-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5R4M/M25/A|IIMGUEXQORZTID-UHFFFAOYSA-N|Q12830:2925-3033`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 1/E7|OLFVKJUZBCQROA-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:4NUD/NUD/A|DZTGIRNXWSZBIM-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:17759308|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:17759308|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:17759657|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:17759657|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:26623648|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:26623648|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:26624695|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:26624695|JOLWBUQNYKAJRU-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:5523814|NMCKETLUGKTIKJ-UHFFFAOYSA-N|Q92830:726-834`
- **Motif-justification citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 1/E7|OLFVKJUZBCQROA-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5R4M/M25/A|IIMGUEXQORZTID-UHFFFAOYSA-N|Q12830:2925-3033`

### Plate 11 D6

- **Tier C:** Recognised KAc-mimetic motif(s), without qualifying A/B evidence.
- **Recognised motifs:** thiazole/thiadiazole amide; urea.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=none; promiscuity flag=none. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=0, NN=0.276316; ChEMBL active-universe containment=0, NN=0.276316. MMP totals are context only (0 PDB, 0 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** none, 0 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** KD 1.138 ± 0.124 mM (1138.0 µM); LE 0.287 kcal/mol/HA, derived from the committed extract at 298.15 K and kept separate from tier.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 11/D6|QLTVHUVZTYCCNJ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:7RMD/5Z0/A|AXQYYKHQHMDBFK-HNNXBMFYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:9HT2/A1IXF/A|CPUHENVWIHLLEI-UHFFFAOYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:5POU/8U7/B|YCESGSGSKWSGFX-UHFFFAOYSA-N|O95696:560-668`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 11/D6|QLTVHUVZTYCCNJ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:25562277|AXQYYKHQHMDBFK-HNNXBMFYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:25562293|AXQYYKHQHMDBFK-HNNXBMFYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:25562309|AXQYYKHQHMDBFK-HNNXBMFYSA-N|P25440:72-182`
  - `direct_measurement|chembl_activity_id:25562325|AXQYYKHQHMDBFK-HNNXBMFYSA-N|P25440:344-455`
  - `structural_pose|pdb_id:7RMD/5Z0/A|AXQYYKHQHMDBFK-HNNXBMFYSA-N|O60885:56-166`
- **Motif-justification citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 11/D6|QLTVHUVZTYCCNJ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:7RMD/5Z0/A|AXQYYKHQHMDBFK-HNNXBMFYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:9HT2/A1IXF/A|CPUHENVWIHLLEI-UHFFFAOYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:5POU/8U7/B|YCESGSGSKWSGFX-UHFFFAOYSA-N|O95696:560-668`
- **Strength citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 11/D6|QLTVHUVZTYCCNJ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=KD`
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 11/D6|QLTVHUVZTYCCNJ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`

### Plate 2 B8

- **Tier D:** No direct pose, qualifying same-set binder relation, or recognised motif.
- **Recognised motifs:** none.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=5RW0; promiscuity flag=none. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=0, NN=0.283582; ChEMBL active-universe containment=0, NN=0.283784. MMP totals are context only (0 PDB, 0 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** none, 0 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** no KD in the sanctioned screen extract.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 2/B8|VIPXLPYFNQHHKS-WPRPVWTQSA-N|Q5A4W8:383-494|observable=weighted CSP`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 2/B8|VIPXLPYFNQHHKS-WPRPVWTQSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5OWA/B0H/A|CNBKQIUIQRBCJT-PHIMTYICSA-N|P55201:626-734`
  - `structural_pose|pdb_id:5OWA/B0H/B|CNBKQIUIQRBCJT-PHIMTYICSA-N|P55201:626-734`
  - `structural_pose|pdb_id:5OWA/B0H/C|CNBKQIUIQRBCJT-PHIMTYICSA-N|P55201:626-734`
  - `structural_pose|pdb_id:6EKQ/B0H/A|CNBKQIUIQRBCJT-PHIMTYICSA-N|P55201:626-734`
  - `structural_pose|pdb_id:6EKQ/B0H/B|CNBKQIUIQRBCJT-PHIMTYICSA-N|P55201:626-734`
  - `direct_measurement|chembl_activity_id:27838415|WLWRXDGWXPXEED-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27838415|WLWRXDGWXPXEED-UHFFFAOYSA-N|O60885:56-166`
- **PDB exact-lookup subject citations (entries are in the committed cache):**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 2/B8|VIPXLPYFNQHHKS-WPRPVWTQSA-N|Q5A4W8:383-494|observable=weighted CSP`

### Plate 4 B5

- **Tier A:** Direct structural_pose evidence on a seeded bromodomain domain.
- **Recognised motifs:** acetamido-aryl.
- **PDB exact lookup:** bromodomain=5R4Z; non-bromodomain=5QIA;5QRT;5RB0;7H2R; promiscuity flag=appears in ≥3 unrelated fragment campaigns. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=1, NN=1.000000; ChEMBL active-universe containment=1, NN=0.420000. MMP totals are context only (2 PDB, 10 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** none, 0 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** no KD in the sanctioned screen extract.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:5521909|RZFNIZJTLFKUNN-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5522744|YAQVVKHKBVKKTI-UHFFFAOYSA-N|Q92830:726-834`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`
- **Motif-justification citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:4A9J/TYL/A|RZVAJINKPMORJF-UHFFFAOYSA-N|P25440:72-182`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`
- **PDB exact-lookup subject citations (entries are in the committed cache):**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`

### Plate 4 E6

- **Tier B:** Same-set containment and proximity >= 0.35 (chembl: containment=20, NN=0.350877).
- **Recognised motifs:** 1-methyl-pyrazole.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=none; promiscuity flag=none. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=2, NN=0.279070; ChEMBL active-universe containment=20, NN=0.350877. MMP totals are context only (0 PDB, 0 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** none, 0 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** no KD in the sanctioned screen extract.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/E6|QQCDAMDAERICSZ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:23277732|ARMRSVHBTPXQQX-KIYNQFGBSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277752|DXLAHNGTZNWNAW-XIRDDKMYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277744|DXUULHNXDBPSSF-RCBQFDQVSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277740|GHNDETUBWVFFHS-LEBIPQMGSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277734|HOTWUHPSWLLLCE-ZDUSSCGKSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277721|HSYFSGUXNLQCQP-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277757|IJYJMCWPKOTBOP-BBHOWBALSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277758|IJYJMCWPKOTBOP-BSZJXLGXSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277746|JHHRIHKRUJTKSL-IHRRRGAJSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277748|KFHPNYOFGSZUNZ-RCBQFDQVSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277756|KIKDYUKBYVABSF-BQFCYCMXSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277735|LEXSRVMWXAFLMV-BPUTZDHNSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23278077|LEXSRVMWXAFLMV-BPUTZDHNSA-N|P25440:344-455`
  - `direct_measurement|chembl_activity_id:23278081|LEXSRVMWXAFLMV-BPUTZDHNSA-N|Q15059:306-417`
  - `direct_measurement|chembl_activity_id:23278085|LEXSRVMWXAFLMV-BPUTZDHNSA-N|Q58F21:267-378`
  - `direct_measurement|chembl_activity_id:23277743|NXFLAVRKUGSZRQ-RCBQFDQVSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277759|OBUUYZANEKZKPZ-FAMUUCDKSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277760|OBUUYZANEKZKPZ-HLMGLICBSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277737|OFEUPAMRIRCEGG-XIRDDKMYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277722|PHJSXIWAUQLTFK-NSHDSACASA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316265|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316265|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:27316268|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316268|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:28448969|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:28448969|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:23277761|SBUMKVHLQAZKMK-BXWFABGCSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277742|XIYZXXJTKWLRBO-VHWJNRFISA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277747|ZGTZYNWIGMRJHK-RCBQFDQVSA-N|O60885:348-459`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/E6|QQCDAMDAERICSZ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:23277732|ARMRSVHBTPXQQX-KIYNQFGBSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277752|DXLAHNGTZNWNAW-XIRDDKMYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277744|DXUULHNXDBPSSF-RCBQFDQVSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277740|GHNDETUBWVFFHS-LEBIPQMGSA-N|O60885:348-459`
  - `structural_pose|pdb_id:5S8J/54Y/A|GWOXCPZAAJXFDL-UHFFFAOYSA-N|Q8WWQ0:1316-1423`
  - `direct_measurement|chembl_activity_id:23277734|HOTWUHPSWLLLCE-ZDUSSCGKSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277721|HSYFSGUXNLQCQP-UHFFFAOYSA-N|O60885:348-459`
  - `structural_pose|pdb_id:7OGY/VE5/AAA|HSYFSGUXNLQCQP-UHFFFAOYSA-N|P25440:344-455`
  - `direct_measurement|chembl_activity_id:23277757|IJYJMCWPKOTBOP-BBHOWBALSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277758|IJYJMCWPKOTBOP-BSZJXLGXSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277746|JHHRIHKRUJTKSL-IHRRRGAJSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277748|KFHPNYOFGSZUNZ-RCBQFDQVSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277756|KIKDYUKBYVABSF-BQFCYCMXSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277735|LEXSRVMWXAFLMV-BPUTZDHNSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23278077|LEXSRVMWXAFLMV-BPUTZDHNSA-N|P25440:344-455`
  - `direct_measurement|chembl_activity_id:23278081|LEXSRVMWXAFLMV-BPUTZDHNSA-N|Q15059:306-417`
  - `direct_measurement|chembl_activity_id:23278085|LEXSRVMWXAFLMV-BPUTZDHNSA-N|Q58F21:267-378`
  - `structural_pose|pdb_id:7OE5/V9H/AAA|LEXSRVMWXAFLMV-BPUTZDHNSA-N|P25440:344-455`
  - `direct_measurement|chembl_activity_id:23277743|NXFLAVRKUGSZRQ-RCBQFDQVSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277759|OBUUYZANEKZKPZ-FAMUUCDKSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277760|OBUUYZANEKZKPZ-HLMGLICBSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277737|OFEUPAMRIRCEGG-XIRDDKMYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277722|PHJSXIWAUQLTFK-NSHDSACASA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316265|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316265|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:27316268|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:27316268|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:28448969|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:28448969|RGABPCIHBXDKPJ-UHFFFAOYSA-N|O60885:56-166`
  - `direct_measurement|chembl_activity_id:23277761|SBUMKVHLQAZKMK-BXWFABGCSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277742|XIYZXXJTKWLRBO-VHWJNRFISA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23277747|ZGTZYNWIGMRJHK-RCBQFDQVSA-N|O60885:348-459`
- **Motif-justification citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/E6|QQCDAMDAERICSZ-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5EVA/5S9/A|IHVMTGWVPFOMFY-UHFFFAOYSA-N|P55201:626-734`
  - `structural_pose|pdb_id:5KTX/6XH/A|NKOJNOBJGYTLLZ-KRWDZBQOSA-N|Q92793:1084-1194`

### Plate 4 F6

- **Tier D:** No direct pose, qualifying same-set binder relation, or recognised motif.
- **Recognised motifs:** none.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=7HU1; promiscuity flag=none. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=0, NN=0.272727; ChEMBL active-universe containment=0, NN=0.267857. MMP totals are context only (0 PDB, 3 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** none, 0 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** no KD in the sanctioned screen extract.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/F6|MBLSTDCRYDGJKF-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/F6|MBLSTDCRYDGJKF-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5MGG/7MU/A|BGVBBMZMEKXUTR-UHFFFAOYSA-N|Q9UIF8:2058-2166`
  - `structural_pose|pdb_id:5MGL/7MU/A|BGVBBMZMEKXUTR-UHFFFAOYSA-N|Q9UIF9:1791-1899`
  - `direct_measurement|chembl_activity_id:23233169|VTLKPGVINKJDRE-UHFFFAOYSA-N|O60885:348-459`
  - `direct_measurement|chembl_activity_id:23233169|VTLKPGVINKJDRE-UHFFFAOYSA-N|O60885:56-166`
- **PDB exact-lookup subject citations (entries are in the committed cache):**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/F6|MBLSTDCRYDGJKF-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`

### Plate 5 E9

- **Tier C:** Recognised KAc-mimetic motif(s), without qualifying A/B evidence.
- **Recognised motifs:** N-methyl/NH amide (acetyl-lysine mimic).
- **PDB exact lookup:** bromodomain=none; non-bromodomain=5QJT;7H3N;7HKM;7IM4; promiscuity flag=appears in ≥3 unrelated fragment campaigns. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=0, NN=0.425000; ChEMBL active-universe containment=1, NN=0.291667. MMP totals are context only (0 PDB, 0 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** none, 0 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** no KD in the sanctioned screen extract.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/E9|PUIJVJNJITYIIM-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:4LZS/L46/A|LCSLEHAEHBSCSA-UHFFFAOYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:4IOO/BAE/A|QMKKJBRRKIKWFK-UHFFFAOYSA-N|O60885:56-166`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/E9|PUIJVJNJITYIIM-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:5521216|QGLXALAOQMEHPC-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5513865|TZFNNSZFCMQSGT-IZZDOVSWSA-N|Q92830:726-834`
  - `structural_pose|pdb_id:5POG/8TJ/A|UKSXMWMDJAZHOM-UHFFFAOYSA-N|O95696:560-668`
  - `structural_pose|pdb_id:5POG/8TJ/B|UKSXMWMDJAZHOM-UHFFFAOYSA-N|O95696:560-668`
  - `structural_pose|pdb_id:5POV/8TJ/A|UKSXMWMDJAZHOM-UHFFFAOYSA-N|O95696:560-668`
  - `structural_pose|pdb_id:5POV/8TJ/B|UKSXMWMDJAZHOM-UHFFFAOYSA-N|O95696:560-668`
- **Motif-justification citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/E9|PUIJVJNJITYIIM-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:4LZS/L46/A|LCSLEHAEHBSCSA-UHFFFAOYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:4IOO/BAE/A|QMKKJBRRKIKWFK-UHFFFAOYSA-N|O60885:56-166`
- **PDB exact-lookup subject citations (entries are in the committed cache):**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/E9|PUIJVJNJITYIIM-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:4LZS/L46/A|LCSLEHAEHBSCSA-UHFFFAOYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:4IOO/BAE/A|QMKKJBRRKIKWFK-UHFFFAOYSA-N|O60885:56-166`

### Plate 5 F8

- **Tier B:** Same-set containment and proximity >= 0.35 (chembl: containment=6, NN=0.511628).
- **Recognised motifs:** N-methyl/NH amide (acetyl-lysine mimic); aryl sulfonamide.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=5S39;5S5N;7G95;7HMM;7IMS; promiscuity flag=appears in ≥3 unrelated fragment campaigns. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Binder metrics:** PDB containment=0, NN=0.472222; ChEMBL active-universe containment=6, NN=0.511628. MMP totals are context only (2 PDB, 6 ChEMBL) and never tier inputs.
- **Disclosed-hit ChEMBL census:** CHEMBL67676, 4 activity records (full-universe compound context, not an additional scoped tier metric).
- **Measured strength:** no KD in the sanctioned screen extract.
- **Tier citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/F8|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:5525068|BFJRXQPNRWLQMV-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5524373|BNGSOBRHJFWEFL-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5517408|CBVDPMHQCDUUCI-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5824646|FETHADAGYGLCMS-UHFFFAOYSA-N|Q9UIF8:2058-2166`
  - `direct_measurement|chembl_activity_id:3771533|MHQMGRWLTOOIHZ-UHFFFAOYSA-N|Q03164:1633-1767`
  - `direct_measurement|chembl_activity_id:5820553|RSQKFLRMOYXFMU-UHFFFAOYSA-N|Q9UIF8:2058-2166`
  - `direct_measurement|chembl_activity_id:5525563|WWMQZRMZCAGNJP-UHFFFAOYSA-N|Q92830:726-834`
- **Match-metric citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/F8|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5RK0/T0S/A|AHQONKCJXWTTOW-UHFFFAOYSA-N|Q8WWQ0:1316-1423`
  - `direct_measurement|chembl_activity_id:5525068|BFJRXQPNRWLQMV-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5524373|BNGSOBRHJFWEFL-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5517408|CBVDPMHQCDUUCI-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5824646|FETHADAGYGLCMS-UHFFFAOYSA-N|Q9UIF8:2058-2166`
  - `direct_measurement|chembl_activity_id:3771533|MHQMGRWLTOOIHZ-UHFFFAOYSA-N|Q03164:1633-1767`
  - `direct_measurement|chembl_activity_id:5820553|RSQKFLRMOYXFMU-UHFFFAOYSA-N|Q9UIF8:2058-2166`
  - `direct_measurement|chembl_activity_id:5525563|WWMQZRMZCAGNJP-UHFFFAOYSA-N|Q92830:726-834`
- **Motif-justification citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/F8|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5R4M/M25/A|IIMGUEXQORZTID-UHFFFAOYSA-N|Q12830:2925-3033`
  - `structural_pose|pdb_id:4LZS/L46/A|LCSLEHAEHBSCSA-UHFFFAOYSA-N|O60885:56-166`
  - `structural_pose|pdb_id:4IOO/BAE/A|QMKKJBRRKIKWFK-UHFFFAOYSA-N|O60885:56-166`
- **PDB exact-lookup subject citations (entries are in the committed cache):**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/F8|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:5525068|BFJRXQPNRWLQMV-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5524373|BNGSOBRHJFWEFL-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5517408|CBVDPMHQCDUUCI-UHFFFAOYSA-N|Q92830:726-834`
  - `direct_measurement|chembl_activity_id:5824646|FETHADAGYGLCMS-UHFFFAOYSA-N|Q9UIF8:2058-2166`
  - `direct_measurement|chembl_activity_id:3771533|MHQMGRWLTOOIHZ-UHFFFAOYSA-N|Q03164:1633-1767`
  - `direct_measurement|chembl_activity_id:5820553|RSQKFLRMOYXFMU-UHFFFAOYSA-N|Q9UIF8:2058-2166`
  - `direct_measurement|chembl_activity_id:5525563|WWMQZRMZCAGNJP-UHFFFAOYSA-N|Q92830:726-834`

## ChEMBL CLASS-3 scope and drift

The tierer uses the committed active ChEMBL universe. Compound IDs and whole-ChEMBL activity totals come from the separate exact-structure `disclosed_hit_chembl_lookup.json` census. The whole-record comparison includes every seeded-target activity row with SMILES and no pActivity/ledger-status gate; it is reported beside the fixture and active-universe values, never substituted into tiering.
If whole-record measurements were instead used as tier inputs, they would additionally promote exactly Plate 1 E7 and Plate 5 E9 to B. That alternative is not implemented: both remain C under the committed active-universe inputs.

| Hit | Fixture NN | Active NN | Whole-record NN | Fixture containment | Active containment | Whole-record containment | Whole-record deviation |
|---|---:|---:|---:|---:|---:|---:|---|
| Plate 1 E7 | 0.29 | 0.34 | 0.405405 | 1 | 1 | 14 | NN differs; containment differs |
| Plate 11 D6 | 0.28 | 0.28 | 0.511111 | 0 | 0 | 0 | NN differs |
| Plate 2 B8 | 0.21 | 0.28 | 0.333333 | 0 | 0 | 0 | NN differs |
| Plate 4 B5 | 0.55 | 0.42 | 0.676471 | 1 | 1 | 16 | NN differs; containment differs |
| Plate 4 E6 | 0.35 | 0.35 | 0.408163 | 20 | 20 | 27 | NN differs; containment differs |
| Plate 4 F6 | 0.27 | 0.27 | 0.552632 | 0 | 0 | 0 | NN differs |
| Plate 5 E9 | 0.29 | 0.29 | 0.384615 | 1 | 1 | 13 | NN differs; containment differs |
| Plate 5 F8 | 0.51 | 0.51 | 0.617647 | 1 | 6 | 317 | NN differs; containment differs |

## Method and provenance

- Proximity threshold: `0.35`; B requires containment ≥1 and nearest-neighbour Tanimoto at/above threshold in the same set. Evaluator order is A→B→C→D; MMP is context only.
- Direct A evidence is restricted to seeded-domain `structural_pose` rows. Non-bromodomain exact-cache entries are promiscuity context, never A support.
- Strength values are read only from `data/ingest/disclosed_hit_screen_extract.csv`; LE = |RT ln(KD in M)|/HA at 298.15 K. Strength never feeds tier assignment.
- Motifs are most-specific-suppressed display labels from library v2; every label resolves to retained `contacts_kac_asn=true` store justifications.
- Match census fingerprint: `754e8bcbf832c07f6faabe6a79a45fedc009d2764af358babd4c5329ac1af060`; library version `2`; census retrieval date `2026-10-31`.
- ChEMBL compound census is pinned in `data/triage/disclosed_hit_chembl_lookup.json`; retrieval date `2026-11-06`; licence: ChEMBL data is made available on a Creative Commons Attribution-Share Alike 3.0 Unported License (CC-BY-SA-3.0, www.ebi.ac.uk/chembl/about).
- The triage assessor performs no network access and appends no public evidence. A fresh offline replay supplies ledger rows for the post-render citation gate. Stable content keys, not environment-local UUIDs, are rendered.
