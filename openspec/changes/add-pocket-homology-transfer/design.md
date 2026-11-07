# Design: add-pocket-homology-transfer

## Context

See proposal.md — Why and the capability delta for the external contract. The target seed already
contains 59 human and six fungal domain sequences with immutable domain identities. The structure
store contains real KAc/ALY complexes (including 4QSP/ALY chain A, 3P1C, 4NR9, and 5FE0), but no
5 Å reference pocket, loop annotation, family alignment, or superposition artefacts. Existing
mmCIF parsing retains coordinates without atom names, so it must be extended compatibly for named
atom superposition. The ledger already accepts `inferred_by_homology`, `measured_on`, string
`transfer_distance`, nullable `confidence_value`, and free-text `infra_note`; no schema migration
is needed.

There are no committed C. albicans/C. auris paired-library observations. The eight disclosed
CaBdf1-BD2 rows cannot be repurposed as a two-organism screen. The prompt's identity percentages
are source-reported context until recomputed under an explicit convention. No alignment or
superposition dependency is currently declared; the named Claude Science structure/prediction
skills and common MSA/structural-alignment executables are absent in this host.

## Goals / Non-Goals

**Goals:**

- Deterministic, versioned projection of one experimentally defined KAc reference pocket plus
  ZA/BC loops onto all 65 curated domains, with explicit gaps, coverage, and residue differences.
- A public transfer API returning full-precision sequence and structural components, a combined
  similarity and distance, coordinate/prediction provenance, and an immutable transfer record.
- Experimental-coordinate selection followed by auditable predicted-coordinate ingestion for
  domains lacking usable experimental models.
- Batch-atomic, idempotent inferred-row writing through the existing ledger and a paired-screen
  calibration routine that never invents observations.
- Committed derived alignment/pocket/anchor artefacts and offline tests; coordinates, predictor
  caches, and external calls remain outside the default offline suite.

**Non-Goals:**

- No whole-domain or same-protein shortcut, distance cutoff, automatic promotion, or modification
  of the hit-triage A–D evaluator.
- No claimed observed calibration from synthetic tests or the one-organism eight-hit extract.
- No new structure-prediction model training and no pretence that Boltz, Chai-1, or AlphaFold2
  inference ran locally when only a public predicted model was retrieved.
- No silent sequence-only fallback labelled as a combined score, no guessed loop boundaries or
  residue numbering, and no precomputed all-pairs dataset requirement when coordinates are absent.

## Decisions

1. **A versioned family MSA drives pocket projection; a separate explicit pairwise rule provides
   whole-domain context.** Build the family alignment from all 65 curated domain sequences using
   pinned `pyfamsa` (FAMSA), ordered by `target_domain_id`, with its input-sequence digest,
   package/algorithm versions, and rule fingerprint. This uses the 59 human domains as the family
   reference set without discarding the six fungal domains. Biopython supplies sequence/alignment
   I/O and SVD superposition. Pairwise-only transfer was rejected because it is less stable across
   the family; a whole-domain gate was rejected as scientifically contrary to the requirement.

   Whole-domain context uses a separately versioned global Needleman–Wunsch rule: match +2,
   mismatch −1, gap −2, deterministic diagonal/up/left tie order. Its identity is
   `matches / columns_with_residues_on_both_sides`; match/comparable/alignment-length counts and
   `comparable / max(domain_lengths)` coverage are all emitted so terminal fragments cannot look
   like unqualified 100% matches. This convention was checked during planning, not fitted into
   output code: it yields CaBdf1-BD1/BD2 41/108 = 38% rounded, C. albicans/C. auris BD1
   83/112 = 74% rounded, and BD2 90/112 = 80% rounded. These raw-count anchors are normative;
   implementation must halt rather than alter parameters if they do not reproduce. Broader
   32–36% median and 44–55% best-match statements have no specified original alignment convention:
   computed distributions and prompt-reported ranges are stored side by side and disagreements
   are exposed for review, never tuned away or substituted into transfer scores.

2. **Select a real ALY reference and measure the 5 Å pocket anew.** Deterministically evaluate the
   committed ALY candidates rather than relabelling their stored 4.5 Å contact lists. The reference
   manifest records PDB/chain/model/ALY instance, UniProt mapping, coordinate hash, licence/source,
   loop-boundary evidence, every selected residue, and its distance to the KAc ligand. The pocket is
   the union of residues with any heavy atom within 5.0 Å of ALY and the annotated ZA/BC loops.
   4QSP/ALY chain A is the first candidate because its curated domain mapping and KAc-Asn contact
   are already present, not because its complete 5 Å pocket is assumed. A candidate with missing or
   ambiguous numbering/loop boundaries fails validation with an exact reason; if no candidate is
   scientifically usable, production stops for review. Synthetic mmCIF tests establish geometry
   but never serve as the public reference.

3. **Primary MSA projection plus conservative structure-based fallback.** Each reference pocket
   column maps to a target residue through the family alignment, preserving `kac_5A`, `ZA`, and
   `BC` memberships independently. If a required column lacks a unique reliable MSA mapping and
   both structures are available, the fallback starts from unambiguous mapped Cα anchors, performs
   a rigid-body SVD fit, and iteratively accepts only one-to-one nearest residue correspondences
   within 3.5 Å with deterministic reference-column tie-breaking. At least three non-collinear
   anchor Cα pairs are required. Fallback-derived positions are labelled `structure_fallback`;
   unresolved positions remain gaps. Low similarity alone is not an error and never triggers
   cherry-picking between methods to improve a score.

4. **One coordinate model per domain, experimental first and prediction explicitly labelled.**
   Extend the existing mmCIF polymer representation with atom names while retaining its current
   contact API and primary-altloc discipline. Experimental candidates reuse committed PF00439
   domain/chain mappings and are ranked by usable pocket coverage, then resolution (missing last),
   then stable PDB/chain identifier—never by transfer outcome. Public coordinate downloads are
   explicit refresh operations cached by content hash under gitignored `.work/homology/`.

   When no usable experimental model exists, accept a predicted model from (a) AlphaFold DB with
   provider `alphafold2`, accession, model/version metadata and pocket pLDDT summary, or
   (b) provenance-complete local Boltz/Chai-1 prediction bundles. The adapter validates that model
   residues correspond exactly to the curated target-domain sequence/boundaries and records source
   licence and coordinate hash. Retrieving an existing AlphaFold2 model is reported as retrieval,
   not local inference. Public RCSB/AlphaFold refresh requires `allow_external_egress=true`;
   prediction endpoints accept curated public `target_domain_id` values only, not arbitrary or
   confidential sequences/structures. The flag defaults to false and is checked before any client
   call. No external call is necessary for ordinary tests or cached reads.

5. **Sequence identity, coverage, and sequence component are distinct.** Let `R` be all reference
   pocket columns and `C` those with residues mapped on both domains. For nonempty `C`:

   - `I_seq = identical(C) / |C|`;
   - `c_seq = |C| / |R|`;
   - `S_seq = I_seq * c_seq`.

   Empty `C` is insufficient input, not a fictitious zero-identity measurement. Substitutions and
   gaps remain visible in the residue-difference list. This prevents a tiny aligned fragment from
   obtaining a high sequence component while retaining weak but valid partial transfers.

6. **Backbone-led superposition with atom coverage and side-chain quality.** For aligned pocket
   residues, collect same-residue/same-atom heavy-atom pairs. Backbone atoms are N, CA, C, and O;
   side-chain atoms are all remaining non-hydrogen atoms (including CB). Require at least three
   non-collinear CA anchors and at least three common side-chain atom pairs; otherwise report
   `structure_unavailable:<reason>`, not a partial or zero combined score. Use Biopython's SVD
   implementation to superpose the target backbone onto the source, rejecting reflections or
   non-finite results. Report backbone RMSD over common backbone pairs and side-chain RMSD over
   common side-chain atom names after that same backbone transform.

   With `R` and `C` as above:

   - `c_bb = observed_common_backbone_pairs / (4 * |C|)`;
   - `c_sc = observed_common_sidechain_pairs / max(expected_source_sidechain_atoms(C),
     expected_target_sidechain_atoms(C))`;
   - `S_bb = c_bb * exp(-(RMSD_bb / 2.0 Å)^2)`;
   - `S_sc = c_sc * exp(-(RMSD_sc / 3.0 Å)^2)`;
   - `S_struct = c_seq * (S_bb + S_sc) / 2`.

   Expected side-chain counts are derived from mapped residue identities, including atoms absent
   from the deposit, so missing coordinates and chemically non-corresponding atoms reduce coverage.
   The 2 Å/3 Å scales and equal backbone/side-chain weights are explicit `STRUCTURE_RULE_VERSION=1`
   conventions, not fitted physical constants. Both raw RMSDs, counts, atom coverage, model
   provenance, and rule version travel with the result.

7. **The combined transfer rule is transparent, bounded, and independent of whole-domain identity.**
   `transfer_similarity = 0.5 * S_seq + 0.5 * S_struct` and
   `transfer_distance = 1 - transfer_similarity`. Equal component weighting avoids inventing a
   fitted optimum before real calibration exists. All components use unrounded values internally;
   serialization retains full precision and rounding is display-only. `transfer_similarity` is a
   score, not a probability. The record includes source/claimed target ids, score/rule versions,
   whole-domain context and its source/computed distinction, and one row per differing reference
   column (source/target residue names and domain numbers, membership flags, substitution/gap/
   unresolved status). No UniProt-shared term or paralogue bonus exists in the formula.

8. **Ledger rows link to immutable transfer details without a schema change.** For each selected
   source measurement and claimed domain, write `evidence_type=inferred_by_homology`,
   `measured_on=<source domain>`, the claimed target sequence, original continuous observable and
   threshold, original outcome, source provenance, and unrounded distance rendered as a fixed-
   precision decimal string using round-trip-safe `.17g` formatting (never a display-rounded
   value). `infra_note` carries a content hash `transfer_record=<sha256>` plus
   score/alignment/calibration versions and core metrics; the complete component/difference record
   lives in `data/homology/transfer_records.jsonl` under that hash. Without observed calibration,
   `confidence_value=null` and `confidence_reason=uncalibrated:no paired orthologue observations`.
   With calibration, the value and calibration id are set by decision 9. Writes are deterministic,
   idempotent by source-row/claimed-domain/transfer-rule identity, and batch-atomic; the direct
   source row is never edited, superseded, or reclassified.

9. **Calibration uses observed paired outcomes and a conservative one-anchor scale.** Input is
   keyed by standardised `compound_id`, source/claimed domain pair, library id, continuous value,
   units, threshold value/comparator, and definitive call eligibility for each organism. Pairing is
   restricted to the same library and domain pair. `inconclusive`, unpaired, or threshold-missing
   rows are counted separately and excluded from the denominator. Agreement is
   `(both_active + both_inactive) / paired_definitive_count`, with the full 2×2 counts preserved.

   Each calibration candidate records its combined transfer similarity and observed agreement.
   Select the highest-similarity candidate as the high-confidence anchor (stable pair-id tie-break),
   requiring `S_anchor > 0` and nonzero denominator. For an anchor `(S0, A0)`, calibrated confidence
   is `A0 * similarity / S0` below `S0`, and is conservatively capped at `A0` at or above `S0`.
   This is a monotonic evidence-strength scale, not a claim of calibrated probability or assay
   reproducibility beyond the supplied library. Every scaled row records calibration id, anchor
   numerator/denominator, formula version, and library/domain scope. The current repository ships
   `calibration_status.json` with `status=awaiting_paired_screen` and no observation counts;
   synthetic anchors are confined to temporary test stores.

10. **Derived artefacts are deterministic and fail closed.** Commit the family FASTA, reference
    manifest, per-domain pocket projections, whole-domain identity/anchor report, transfer records
    actually produced, and calibration status under `data/homology/`. Generate them in stable
    target/pair/reference-column order via validated models and atomic writes. Retrieval timestamps
    are source provenance, never substitutes for a calculation time in supposedly byte-stable
    derived records. Missing structures are explicit ledger-skippable production states; failed
    HTTP/JSON/mmCIF or provider-schema parsing raises and cannot become a zero-similarity result.
    No environment UUIDs are part of transfer ids.

11. **Alternatives rejected.** Whole-domain or accession-based transfer was rejected as the prompt's
    central failure mode. A sequence-only score was rejected because it cannot satisfy the
    sequence/structure-disagreement scenario. A hidden nearest-neighbour coordinate choice was
    rejected in favour of stable coverage/resolution ranking. Discarding weak rows, fitting weights
    to expected outcomes, and fabricating a calibration table were rejected as evidence-integrity
    violations.

## Risks / Trade-offs

- **MSA misprojection in divergent loop regions** → explicit mapping coverage and methods,
  structure fallback with audits, and residue-level differences; never hide gaps.
- **Predicted side-chain rotamers can inflate structural disagreement** → retain model type,
  pocket prediction-quality summaries, separate backbone/side-chain components, and never compare
  predicted and experimental results without provenance.
- **The equal-weight/RMSD scale is a convention, not a validated affinity model** → version the
  rule, expose both components, calibrate confidence only from real paired screens, and make no
  affinity-prediction claim.
- **A high agreement anchor may reflect mostly inactive compounds** → publish the full 2×2 counts,
  active/inactive support and denominator beside agreement, and keep calibration scope attached.
- **Experimental/PDB numbering and coordinate gaps** → fail or record partial coverage explicitly;
  never guess numbering or fill missing atoms.
- **The real paired library is currently absent** → ship the tested routine and explicit awaiting-
  data status, with nullable confidence; do not block deterministic pocket/transfer computation
  that has valid inputs.

## Migration Plan

The change is additive and requires no ledger migration. Add dependencies and the new modules,
backwards-compatibly extend atom parsing, then generate validated derived artefacts. Existing
coordinate/contact stores and direct evidence rows remain byte-identical. Rollback removes the new
capability/artefacts; any inferred rows written by an explicit run remain append-only history and
must be superseded rather than deleted.
