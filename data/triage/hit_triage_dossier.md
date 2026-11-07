# Disclosed CaBdf1-BD2 fragment-hit triage dossier

## Acceptance triage

Eight disclosed hits are assigned in evaluator order A→B→C→D. Rows are ranked by tier and then maximum reported nearest-neighbour evidence; nearest neighbour scores are rounded only for display. Each evidence-facing claim below carries stable ledger content keys under its hit section.
Binder-set scope: `pdb + chembl`.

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
- **Growth-vector identity:** `growth-e6aed909e9d6067ad6baa669`
- **Nearest literature analogue:** ZDALGCTWWSVNDR-UHFFFAOYSA-N (pdb Tanimoto 1.000000; pdb_id:5QIA/GWA/4/1; pdb_id:5QRT/GWA/3/1; pdb_id:5R4Z/GWA/A; pdb_id:5RB0/GWA/4/1; pdb_id:7H2R/GWA/4/2)
- **Discriminating experiment:** Counter-screen the non-bromodomain exact-lookup context (5QIA, 5QRT, 5RB0, 7H2R) and co-crystallise with CaBdf1-BD2 (Q5A4W8:383-494), distinguishing bromodomain-driven binding from promiscuous binding.
- **Growth-vector availability:** availability-unavailable: mcp-zinc not configured; catalogue=unknown; make-on-demand=unknown; overlap=unknown; distinct union=unknown.
- **Availability suppliers:** catalogue=unknown; make-on-demand=unknown.
- **Availability derived record:** `availability-b5cafee3ec8c9b5ab83f344e` (mcp-zinc state `not_configured`; null counts mean unknown, never zero).
- **Proposal citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5N2L/8J2/A|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2L/8J2/B|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2L/8J2/C|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2L/8J2/D|UIHJJMSWZNYBQU-OYHNWAKOSA-N|P25440:344-455`
  - `structural_pose|pdb_id:5N2M/8J2/A|UIHJJMSWZNYBQU-OYHNWAKOSA-N|O60885:56-166`
  - `structural_pose|pdb_id:5QIA/GWA/4/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q460N5:1208-1388`
  - `structural_pose|pdb_id:5QRT/GWA/3/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|O15178:41-211`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`
  - `structural_pose|pdb_id:5RB0/GWA/4/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q7LBC6:1380-1728`
  - `structural_pose|pdb_id:7H2R/GWA/4/2|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q32ZE1:1509-1675`

### Plate 5 F8 — tier B

- **Growth vector:** Extend at [*:1] in the public matched-binder variable COc1ccc(C(=O)NC(=S)N[*:1])cc1 (binder MHQMGRWLTOOIHZ-UHFFFAOYSA-N; the query-side variable remains confidential).
- **Growth-vector identity:** `growth-d7885177bb21dc3d8d687fdc`
- **Nearest literature analogue:** MHQMGRWLTOOIHZ-UHFFFAOYSA-N (chembl Tanimoto 0.511628; chembl_activity_id:3771533)
- **Discriminating experiment:** Measure direct binding on the cited cognate bromodomain (Q03164:1633-1767) by SPR, with DSF as an orthogonal readout, discriminating genuine analogue-like bromodomain binding from nonspecific/promiscuous binding.
- **Growth-vector availability:** availability-unavailable: mcp-zinc not configured; catalogue=unknown; make-on-demand=unknown; overlap=unknown; distinct union=unknown.
- **Availability suppliers:** catalogue=unknown; make-on-demand=unknown.
- **Availability derived record:** `availability-0df71fa03cbc73a706877d88` (mcp-zinc state `not_configured`; null counts mean unknown, never zero).
- **Proposal citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 5/F8|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `direct_measurement|chembl_activity_id:3771533|MHQMGRWLTOOIHZ-UHFFFAOYSA-N|Q03164:1633-1767`

### Plate 4 E6 — tier B

- **Growth vector:** Use the elaboration face of nearest chembl analogue RGABPCIHBXDKPJ-UHFFFAOYSA-N toward the KAc pocket; no extending MMP variable is recorded, so the fallback vector is taken from the cited matched-binder pose/assay context.
- **Growth-vector identity:** `growth-530da4be9855060bbe26e00f`
- **Nearest literature analogue:** RGABPCIHBXDKPJ-UHFFFAOYSA-N (chembl Tanimoto 0.350877; chembl_activity_id:27316265; chembl_activity_id:27316268; chembl_activity_id:28448969)
- **Discriminating experiment:** Measure direct binding on the cited cognate bromodomain (O60885:348-459, O60885:56-166) by SPR, with DSF as an orthogonal readout, discriminating genuine analogue-like bromodomain binding from nonspecific/promiscuous binding.
- **Growth-vector availability:** availability-unavailable: mcp-zinc not configured; catalogue=unknown; make-on-demand=unknown; overlap=unknown; distinct union=unknown.
- **Availability suppliers:** catalogue=unknown; make-on-demand=unknown.
- **Availability derived record:** `availability-9f8f0dc218519108a472aff9` (mcp-zinc state `not_configured`; null counts mean unknown, never zero).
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
- **Observed non-bromodomain recurrence:** PDB entries=0; distinct observed classes=0; distinct unrelated groups=0; classes=none; liability=below the three-unrelated-group liability threshold; observations=none. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `OLFVKJUZBCQROA-UHFFFAOYSA-N`; screen fingerprint `765b12dc1d33ae17818a55cf30229377f623cd19c7ac0bb35860e5288097797b`.
- **Aggregation/frequent-hitter-risk alerts:**
  - `catalogue=alarm_nmr,filter=Alarm-NMR||S(=O)(=O)N_min(1)||9,atom_indices=[1,3,4,5],matched_smiles=NS(=O)=O,match_fingerprint=c5a59f06f8eecc6f8a2f983888aae93599cd6f6c4f74a165960bf2f6396e21e1`
  - `catalogue=alarm_nmr,filter=Alarm-NMR||c1ccccc1N_min(1)||9,atom_indices=[6,7,8,9,10,11,12],matched_smiles=Nc1ccccn1,match_fingerprint=f0bea4cbdf97338c84fa159f2c3344cf309dcdac6db23501c4c465c905c5c0c7`
- **Reactive/unstable-group alerts:**
  - none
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
- **Observed non-bromodomain recurrence:** PDB entries=0; distinct observed classes=0; distinct unrelated groups=0; classes=none; liability=below the three-unrelated-group liability threshold; observations=none. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `QLTVHUVZTYCCNJ-UHFFFAOYSA-N`; screen fingerprint `c2402b25c314b9b07a4525b347869b7bf9f700d2476ace4cd34016a37fe2699f`.
- **Aggregation/frequent-hitter-risk alerts:**
  - `catalogue=alarm_nmr,filter=Alarm-NMR||c1sccc1_min(1)||9,atom_indices=[9,12,13],matched_smiles=csc,match_fingerprint=e2040ebaefc7a657057c87fbd5d5bb7b4a4675db7b17b2e7bc3a87518a562ae4`
- **Reactive/unstable-group alerts:**
  - none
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
- **Observed non-bromodomain recurrence:** PDB entries=1; distinct observed classes=1; distinct unrelated groups=1; classes=2-oxoglutarate dehydrogenase E1 component; liability=below the three-unrelated-group liability threshold; observations=obs-080031ba2e113bbd7a2a32db. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `VIPXLPYFNQHHKS-WPRPVWTQSA-N`; screen fingerprint `7296ce01d0ab372a3d02f8513eb9d4868cce8d2887cf76890cd9a2ebe9dd236b`.
- **Aggregation/frequent-hitter-risk alerts:**
  - `catalogue=alarm_nmr,filter=Alarm-NMR||c1sccc1_min(1)||9,atom_indices=[1,13,14],matched_smiles=csc,match_fingerprint=928c9558f6cac4a3f81af3a04980090a122d4ec70e34b7091670fb7565c90966`
- **Reactive/unstable-group alerts:**
  - `catalogue=reactive_unstable_toxic,filter=Reactive-Unstable-Toxic||Alkyl Halides_min(1)||1,atom_indices=[7,8],matched_smiles=CF,match_fingerprint=f77114467d69dbbc173ab5cae97259296459a656f5a600a999ca4f33ed080c71`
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
- **Recurrence structural-observation citations:**
  - `structural_pose|pdb_id:5RW0/WGD/2/1|VIPXLPYFNQHHKS-WPRPVWTQSA-N|Q96HY7:45-919`

### Plate 4 B5

- **Tier A:** Direct structural_pose evidence on a seeded bromodomain domain.
- **Recognised motifs:** acetamido-aryl.
- **PDB exact lookup:** bromodomain=5R4Z; non-bromodomain=5QIA;5QRT;5RB0;7H2R; promiscuity flag=appears in ≥3 unrelated fragment campaigns. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Observed non-bromodomain recurrence:** PDB entries=4; distinct observed classes=4; distinct unrelated groups=4; classes=JmjC histone demethylase;PARP macrodomain;T-box transcription factor;Viral serine protease; liability=≥3 unrelated observed-bound target groups: JmjC histone demethylase; PARP macrodomain; T-box transcription factor; Viral serine protease; observations=obs-553ddcd7fe86c7e880d43159;obs-8ee82038e64742f9dbb8bedd;obs-dc74e15d8475be7f725d289e;obs-a41892be77c49d1f163aad21. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `ZDALGCTWWSVNDR-UHFFFAOYSA-N`; screen fingerprint `5cc2bd2ce3008c9d2cd47df93ef84edaded92171fb38c42c17de74e6658a194a`.
- **Aggregation/frequent-hitter-risk alerts:**
  - none
- **Reactive/unstable-group alerts:**
  - none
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
  - `structural_pose|pdb_id:5QIA/GWA/4/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q460N5:1208-1388`
  - `structural_pose|pdb_id:5QRT/GWA/3/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|O15178:41-211`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`
  - `structural_pose|pdb_id:5RB0/GWA/4/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q7LBC6:1380-1728`
  - `structural_pose|pdb_id:7H2R/GWA/4/2|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q32ZE1:1509-1675`
- **Motif-justification citations:**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:4A9J/TYL/A|RZVAJINKPMORJF-UHFFFAOYSA-N|P25440:72-182`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`
- **PDB exact-lookup subject citations (entries are in the committed cache):**
  - `direct_measurement|internal_plate_well:DSI-2026-01/Plate 4/B5|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q5A4W8:383-494|observable=weighted CSP`
  - `structural_pose|pdb_id:5R4Z/GWA/A|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q6PL18:980-1094`
- **Recurrence structural-observation citations:**
  - `structural_pose|pdb_id:5QIA/GWA/4/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q460N5:1208-1388`
  - `structural_pose|pdb_id:5QRT/GWA/3/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|O15178:41-211`
  - `structural_pose|pdb_id:5RB0/GWA/4/1|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q7LBC6:1380-1728`
  - `structural_pose|pdb_id:7H2R/GWA/4/2|ZDALGCTWWSVNDR-UHFFFAOYSA-N|Q32ZE1:1509-1675`

### Plate 4 E6

- **Tier B:** Same-set containment and proximity >= 0.35 (chembl: containment=20, NN=0.350877).
- **Recognised motifs:** 1-methyl-pyrazole.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=none; promiscuity flag=none. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Observed non-bromodomain recurrence:** PDB entries=0; distinct observed classes=0; distinct unrelated groups=0; classes=none; liability=below the three-unrelated-group liability threshold; observations=none. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `QQCDAMDAERICSZ-UHFFFAOYSA-N`; screen fingerprint `936d3ccb9766f1dddd5cc2d5cd83d0008f481c09f42be318fa814938bb83e890`.
- **Aggregation/frequent-hitter-risk alerts:**
  - none
- **Reactive/unstable-group alerts:**
  - none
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
- **Observed non-bromodomain recurrence:** PDB entries=1; distinct observed classes=1; distinct unrelated groups=1; classes=Acyl-carrier-protein thioesterase; liability=below the three-unrelated-group liability threshold; observations=obs-976e4b9414f14620238025d4. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `MBLSTDCRYDGJKF-UHFFFAOYSA-N`; screen fingerprint `b18bc1106c79935b0fb722ff6ae5587e2e309416d8bb356efff5acaf7d2c6b4b`.
- **Aggregation/frequent-hitter-risk alerts:**
  - none
- **Reactive/unstable-group alerts:**
  - none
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
- **Recurrence structural-observation citations:**
  - `structural_pose|pdb_id:7HU1/A1BM3/2/1|MBLSTDCRYDGJKF-UHFFFAOYSA-N|Q42561:75-362`

### Plate 5 E9

- **Tier C:** Recognised KAc-mimetic motif(s), without qualifying A/B evidence.
- **Recognised motifs:** N-methyl/NH amide (acetyl-lysine mimic).
- **PDB exact lookup:** bromodomain=none; non-bromodomain=5QJT;7H3N;7HKM;7IM4; promiscuity flag=appears in ≥3 unrelated fragment campaigns. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Observed non-bromodomain recurrence:** PDB entries=4; distinct observed classes=4; distinct unrelated groups=4; classes=ADP-sugar pyrophosphatase;Viral 2A protease;Viral nucleoprotein;Viral RNA-dependent RNA polymerase; liability=≥3 unrelated observed-bound target groups: NUDIX hydrolase; Viral cysteine protease; Viral nucleoprotein; Viral RNA polymerase; observations=obs-dcebdd8062e530ef54d46ea8;obs-e6fcaf58e09f94ec0dac48f6;obs-fe91f51e28551cb1f37e66c5;obs-5a60f1a571708cb958d26c54. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `PUIJVJNJITYIIM-UHFFFAOYSA-N`; screen fingerprint `778bf90ed96c1def470291442adba6b17e41bfe89e5183f48b56a357759feaf5`.
- **Aggregation/frequent-hitter-risk alerts:**
  - `catalogue=alarm_nmr,filter=Alarm-NMR||c1sccc1_min(1)||9,atom_indices=[4,7,9],matched_smiles=csc,match_fingerprint=a8097bd898643f126b9f0bef52b550c415cc2b9406b74139cb2f2ce3b4f8f7a8`
- **Reactive/unstable-group alerts:**
  - none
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
- **Recurrence structural-observation citations:**
  - `structural_pose|pdb_id:5QJT/K24/3/1|PUIJVJNJITYIIM-UHFFFAOYSA-N|Q9UKK9:1-208`
  - `structural_pose|pdb_id:7H3N/K24/2/1|PUIJVJNJITYIIM-UHFFFAOYSA-N|Q65900:869-1012`
  - `structural_pose|pdb_id:7HKM/K24/7/1|PUIJVJNJITYIIM-UHFFFAOYSA-N|Q91H74:2757-3391`
  - `structural_pose|pdb_id:7IM4/K24/3/1|PUIJVJNJITYIIM-UHFFFAOYSA-N|P0DTC9:250-364`

### Plate 5 F8

- **Tier B:** Same-set containment and proximity >= 0.35 (chembl: containment=6, NN=0.511628).
- **Recognised motifs:** N-methyl/NH amide (acetyl-lysine mimic); aryl sulfonamide.
- **PDB exact lookup:** bromodomain=none; non-bromodomain=5S39;5S5N;7G95;7HMM;7IMS; promiscuity flag=appears in ≥3 unrelated fragment campaigns. Cache basis=pfam_membership, retrieved 2026-10-31.
- **Observed non-bromodomain recurrence:** PDB entries=5; distinct observed classes=5; distinct unrelated groups=5; classes=E3 ubiquitin-protein ligase;Rho guanine nucleotide exchange factor;Tubulin-tyrosine ligase;Viral non-structural protein;Viral nucleoprotein; liability=≥3 unrelated observed-bound target groups: E3 ubiquitin-protein ligase; Rho guanine nucleotide exchange factor; Tubulin-tyrosine ligase; Viral non-structural protein; Viral nucleoprotein; observations=obs-91303ae43958a313b9b59f39;obs-af66ffeab294d9c39fe44506;obs-560e2c4efb074745ac4d6378;obs-fb50d0b4bcb2e9a464abdf7c;obs-62ec652baa19bb8ac30d2b31. Recurrence is liability context, never tier support.
- **Advisory medchem screen (not an experimental outcome):** medchem `2.1.1`; catalogue rules `medchem-2.1.1:promiscuity-categories-v1`; standardised parent `CTDFBRMMEMHBEO-UHFFFAOYSA-N`; screen fingerprint `241d7d3aac4ec3b0243a50046becd56727fed3a04cecbcedcfc97e5f6973a77c`.
- **Aggregation/frequent-hitter-risk alerts:**
  - `catalogue=alarm_nmr,filter=Alarm-NMR||S(=O)(=O)N_min(1)||9,atom_indices=[10,11,12,13],matched_smiles=NS(=O)=O,match_fingerprint=b13b2c0791686e6e6f928e22aa1b85ec7a9826dd3aa208e7c7954bd5d59904f5`
- **Reactive/unstable-group alerts:**
  - none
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
- **Recurrence structural-observation citations:**
  - `structural_pose|pdb_id:5S39/W0Y/2/1|CTDFBRMMEMHBEO-UHFFFAOYSA-N|P0DTD1:1025-1191`
  - `structural_pose|pdb_id:5S5N/W0Y/10/4|CTDFBRMMEMHBEO-UHFFFAOYSA-N|A0A8V0Z8P0:1-378`
  - `structural_pose|pdb_id:7G95/W0Y/3/2|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q92974:206-448`
  - `structural_pose|pdb_id:7HMM/W0Y/2/1|CTDFBRMMEMHBEO-UHFFFAOYSA-N|Q62191:291-470`
  - `structural_pose|pdb_id:7IMS/W0Y/2/1|CTDFBRMMEMHBEO-UHFFFAOYSA-N|P0DTC9:250-364`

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
