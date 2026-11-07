# Change: add-pocket-homology-transfer

## Why

Whole-domain identity is the wrong unit for transferring bromodomain binding evidence: the
curated fungal domains have only 32–36% median identity to human bromodomains, and even
CaBdf1-BD1 and CaBdf1-BD2 are only 38% identical. A pocket-centred, structure-aware transfer
measure preserves useful weak inferences without letting protein or domain identity silently
promote them.

## What Changes

- Introduce `pocket-homology-transfer`: project a reference acetyl-lysine pocket onto curated
  target domains through the preselected bromodomain-family alignment (structure-based
  fallback), including explicit ZA- and BC-loop residues and unambiguous residue mappings.
- Report pocket sequence identity, structural superposition quality, and their combined
  transfer score separately; retain whole-domain identity only as context and enumerate every
  differing pocket residue.
- Treat transfer as a continuous distance rather than a gate. Weak inferences remain visible
  with their measured source domain, score components, provenance, and residue differences;
  same-protein/paralogue transfers receive no special discount.
- Use experimental coordinates preferentially and a provenance-recorded predicted-structure
  adapter where no experimental structure exists. Missing or ambiguous alignment/coordinate
  inputs fail explicitly rather than fabricating a structural component.
- Add a calibration routine for paired C. albicans/C. auris screening measurements. Observed
  hit-call agreement anchors the high-confidence end of the scale only when real paired rows
  are supplied; synthetic fixtures test the routine and are never emitted as observations.
- Emit `inferred_by_homology` ledger rows through the existing ledger API without changing
  direct measurements or promoting transferred rows in hit-triage evidence tiers.

## Capabilities

### New Capabilities

- `pocket-homology-transfer`: family-aligned KAc-pocket definition, sequence/structure
  similarity and transfer distances, residue-difference audits, inferred-evidence writing,
  and two-organism paired-screen calibration.

### Modified Capabilities

None. The existing target, structure, and ledger contracts already provide domain identity,
public structural provenance, `measured_on`, `transfer_distance`, and
`inferred_by_homology`; this change consumes those APIs without weakening them.

## Impact

- New implementation area under `src/bromodomain_triage/homology/`, deterministic pocket and
  calibration artefacts under `data/homology/`, and focused offline tests.
- Reuse curated targets, ledger validation, and the existing gemmi coordinate substrate; add
  only narrowly scoped alignment/superposition dependencies if the current environment lacks
  them.
- Public coordinate retrieval and any external structure prediction remain explicit online
  operations. Prediction adapters accept only public target sequences, are disabled by
  default, and require `allow_external_egress=true` for third-party services; the ordinary
  suite and default reporting remain offline.
- Connector adaptation: the prompt's `mcp-structures-interactions`, Boltz, Chai-1, and
  AlphaFold2 skills are not installed in this host. Equivalent local parsing/superposition
  code and an explicit provider adapter will be used instead; no unavailable connector is
  represented as having run.
