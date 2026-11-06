# Hit-triage feasibility notes

## CLASS-2 motif justification scan (task 1.1)

`motif_justification_scan.json` enumerates every committed structure-store record
that passed `retained=true`, `contacts_kac_asn=true`, and successful chemistry
standardisation before the SMARTS match. The scan found **121 aryl-sulfonamide**
records (`c[S](=O)(=O)[N]`) and **39 urea** records
(`[NX3][CX3](=[OX1])[NX3]`). Three retained/contacting QIY ligand instances
(8BDS J/QIY and 8BDX I/QIY, J/QIY) carry truncated SMILES and could not be
standardised; they are listed explicitly in the scan and were not treated as
justifications.

Both requested motif classes are therefore store-justifiable; no motif-absence
deviation is needed. The small-fragment anchors used for library v2 are 5R4M/M25
(instance D/M25, Q12830:2925-3033, Asn 3007) for aryl sulfonamide and 5POU/8U7
(instance G/8U7, O95696:560-668, Asn 642) for urea. They are within the complete
scan, rather than replacements for it.

## Dossier-scoped whole-record ChEMBL census (task 1.2)

`chembl_binder_universe_measurement.json` is preserved from the completed census.
Independent verification against the raw committed ChEMBL shards counted 181,576
rows, 180,704 rows with SMILES, and 97,614 distinct input SMILES, agreeing with
the artifact. Standardisation yielded 97,407 compounds with zero skipped unique
SMILES; elapsed time was 532.254 s. Its eight cells and all containment ID lists
were cross-checked for internal consistency against the eight-row fixture.

The measured whole-record scope is all seeded-target activity records with SMILES,
without pActivity/classification or ledger-status gating. It is **not** the
committed active universe used by the chemotype artifact and is a CLASS-3 scope
comparison only. The whole-record census does **not** reproduce the fixture's
binder cells at fixture precision: no nearest-neighbour cell matches, and only the
three zero-containment cells match. Therefore none of these values is adopted as a
tier input or silently substituted for a fixture value.

| Hit | Fixture NN / containment | Whole-record NN / containment | Decision |
|---|---:|---:|---|
| Plate 4 B5 | 0.55 / 1 | 0.676471 / 16 | Report deviation |
| Plate 4 E6 | 0.35 / 20 | 0.408163 / 27 | Report deviation |
| Plate 5 F8 | 0.51 / 1 | 0.617647 / 317 | Report deviation |
| Plate 1 E7 | 0.29 / 1 | 0.405405 / 14 | Report deviation |
| Plate 11 D6 | 0.28 / 0 | 0.511111 / 0 | Containment reproduced; report NN deviation |
| Plate 5 E9 | 0.29 / 1 | 0.384615 / 13 | Report deviation |
| Plate 2 B8 | 0.21 / 0 | 0.333333 / 0 | Containment reproduced; report NN deviation |
| Plate 4 F6 | 0.27 / 0 | 0.552632 / 0 | Containment reproduced; report NN deviation |

The report retains committed-active-universe NN and containment values for tiering,
and presents fixture values beside measured whole-record drift with this scope
note. MMP results remain context-only. The archived chemotype census is untouched.

The alternative whole-record measurements are not numerically interchangeable with the
active-universe rule. If used as tier inputs, E7 (containment 14, NN 0.405405) and E9
(containment 13, NN 0.384615) would additionally qualify for B. That alternative is never
used by the implemented tierer, so their delivered tiers remain C; no universal
"robustness" claim is made for the 0.35 threshold across census scopes.
