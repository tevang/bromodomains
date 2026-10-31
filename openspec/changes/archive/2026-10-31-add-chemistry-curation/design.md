# Design: add-chemistry-curation

## Context

See proposal.md — Why. The evidence ledger consumes `compound_id` as an opaque,
format-checked InChIKey; this capability is what guarantees the id is RIGHT (one id per
standardised parent across all sources) and that the supporting facts the spec demands
(stereo counts, aliases, library provenance, alert flags) are durably recorded.

**Skill-layer adaptation** (recorded per run instructions): the prompt directs installing
`K-Dense-AI/drug-discovery-agent-skills` (MIT) for the rdkit/datamol/medchem skill layer.
This host is OpenCode, not Claude Science — agent "skills" of that kind cannot be installed
or executed here, and no cheminformatics skill of any other provenance exists. Per the run's
standing answer on this prompt ("vendor a pinned copy of MIT-licensed K-Dense bundles"),
the K-Dense repository is vendored at a pinned commit under `third_party/` as reference
documentation (with its LICENSE), while all runtime behaviour comes from the pinned
`medchem`/`datamol`/RDKit Python packages. Nothing about the capability's behaviour depends
on the skills layer; the dependency that matters is the pinned package set.

## Goals / Non-Goals

**Goals**

- One public entry point — `curate_structure(...)` in `src/bromodomain_triage/chemistry/` —
  through which EVERY structure entering the project passes (salt stripping, charge
  neutralisation, tautomer canonicalisation, largest-fragment selection) exactly once,
  returning the parent `compound_id` (InChIKey) and registering source-form aliases.
- A compound registry (`data/compounds.sqlite`, same SQLite discipline as the ledger — the
  `.gitignore` rule `data/*.sqlite*` already covers it) holding: compound records (parent
  SMILES, InChIKey, molecular weight, stereo counts before/after), aliases (source form +
  library/catalogue + plate/well provenance), and alert flags (catalogue + filter name).
- Stereochemistry-loss protection: assigned stereocentre counts (tetrahedral R/S plus E/Z
  double bonds) computed before and after standardisation; registration fails atomically if
  the assigned count decreases.
- Advisory alert annotation using `medchem`/RDKit `FilterCatalog` catalogues: PAINS A/B/C,
  BRENK, NIH, ChEMBL sets — stored as flags with catalogue name and filter name; the
  registry has no deletion path, and molecular weight is stored so later capabilities can
  apply the <300 Da advisory rule.
- Vendored, commit-pinned copy of the MIT-licensed K-Dense skills repository under
  `third_party/` (documentation only), with provenance recorded.

**Non-goals**

- No ledger writes (no target/assay involved); the ledger integration point is downstream
  capabilities merging `compound_id` + provenance into rows.
- No removal, scoring, or demerit ranking of compounds; alerts are advisory flags only.
- No online lookups: curation is hermetic; the only network step is the one-time vendoring
  of the K-Dense repo (explicit command, never in the offline check).

## Key decisions

1. **Standardisation pipeline, in fixed order** (RDKit `rdMolStandardize` substrate, no
   hand-rolled chemistry): (a) metal disconnect / normalisation via `Cleanup`, (b)
   `LargestFragmentChooser` — salt stripping by keeping the largest organic fragment,
   (c) `Uncharger` — charge neutralisation, (d) `TautomerEnumerator().Canonicalize` —
   canonical tautomer. The four prompt-named operations map onto (a)–(d) exactly; the
   pipeline is a single reviewed function, and its order (largest fragment BEFORE
   neutralisation and tautomerization, the conventional datamol order) is recorded here so
   reviewers can check it. The prompt's ordering is a list of required operations, not a
   temporal prescription; if the implementer has evidence a different order is standard,
   they record the deviation in Notes. Enumerator parameter deviations (same note): on
   RDKit 2026.9.x the defaults `removeSp3Stereo=True` / `removeBondStereo=True` strip
   stereo tags from atoms/bonds *involved in the tautomerisation* even when the centre or
   double bond survives chemically in the canonical tautomer (verified: L-alanine →
   achiral; (E)-pent-3-en-2-one → `CC=CC(C)=O`). The enumerator is therefore configured
   `SetRemoveSp3Stereo(False)` + `SetRemoveBondStereo(False)` (review findings F2/F3);
   genuine losses are still caught by decision 4's fail-closed guard.
2. **Compound identity is InChIKey of the standardised parent only.** Stereochemistry IS
   encoded in standard InChIKey: two enantiomers get different ids. This is intended —
   stereoisomers are different compounds for screening purposes; *salt/tautomer/protonation*
   variants collapse to one id. (No InChI fixed-H layer games; RDKit default InChIKey.)
3. **Aliases are append-only provenance records.** Table `alias(id, compound_id FK,
   source_form, source_kind (in_house|vendor|pdb|literature|other), library_or_catalogue,
   plate, well, note, registered_at)`. Validation: in-house rows REQUIRE plate AND well;
   every row requires a non-empty `library_or_catalogue` (spec: library provenance is
   mandatory). The provenance identity of an alias is `(source_form, source_kind,
   library_or_catalogue, plate, well)` (`note` deliberately excluded; NULL plate/well
   normalised to `''` via `IFNULL` in the unique index). Re-submitting the identical
   identity is idempotent, returning the existing compound. The **same source form
   arriving with different provenance is appended as a second alias row for the same
   compound** (migration 0002 widens the old `UNIQUE(source_form)`; chosen over rejecting
   the conflicting submission in review finding D1, because only appending satisfies BOTH
   append-only provenance AND the spec scenario "Provenance makes a non-hit
   interpretable": e.g. an in-house P7/E6 submission of an identical SMILES after a
   vendor/PDB registration must leave the registry exposing the in-house
   library/plate/well, not discard it and not fail.) Additionally, a stored alias whose
   `compound_id` disagrees with the freshly computed standardisation raises
   `StandardisationDriftError` naming both ids, storing nothing (review finding D3 —
   drift must surface loudly, never return a stale id). Finally, the `note` field:
   because it is deliberately outside the provenance identity, a `note` supplied with
   an idempotent resubmission is NOT recorded — aliases are append-only and the first
   record stands, appending a second row is impossible anyway (`note` is outside the
   composite unique index), and rejecting the resubmission would break the re-import
   idempotency the spec scenarios rely on. To keep that drop from being silent (review
   finding G2), `CompoundRegistry.curate` logs a WARNING naming the source form and
   both the supplied and stored notes whenever a non-NULL supplied note differs from
   the stored row's note; an identical or absent supplied note drops nothing, so no
   signal fires.
4. **Stereo accounting function is pure and separately testable.** Input: RDKit mol before
   and after pipeline. "Before" is counted on the **pre-tautomerisation parent** (the
   Cleanup → largest-fragment → uncharge output exposed as
   `StandardisationResult.pre_tautomer_mol`), so both counts describe the same retained
   species: the guard protects the *parent's* stereochemistry, since salt stripping —
   mandated by the same requirement set — legitimately removes counterion stereo (review
   finding D2; a chiral tartrate/lactate counterion must not fail registration, while a
   parent that genuinely loses an assigned centre still fails). Counts: assigned
   tetrahedral (CHI_TETRAHEDRAL_CW/CCW) + assigned double-bond stereo (STEREOE/STEREOZ);
   unassigned = potential-but-unassigned centres (re-derived with
   `flagPossibleStereoCenters=True`, review finding F1 — the enumerator's canonical pick
   clears `_ChiralityPossible`, and on this RDKit build `AssignStereochemistry` defaults
   the flag to False, so without it the stored after-count collapses to 0). Fail
   registration (raise, roll back, store nothing) iff `assigned_after <
   assigned_before`. Counts stored on the compound record. Acritical edge: input SMILES
   must be parsed with `sanitize` + `AssignStereochemistryFrom3D` N/A — 2D inputs only;
   perceived-but-unassigned centres are "unassigned", never an error.
5. **Alerts via maintained catalogues, never regexes.** Catalogue assembly: prefer
   `medchem`'s curated catalogues (`medchem.alerts` / `medchem.catalogs`) where they cover
   PAINS A/B/C, BRENK, NIH, ChEMBL sets; fall back to RDKit `FilterCatalog` built-ins for
   any catalogue medchem does not ship; record WHICH mechanism supplied each catalogue. At
   curation time every registered compound is matched once; results materialised as
   `alert(compound_id, catalogue, filter_name)` rows. There is deliberately NO API that
   deletes or excludes a compound on alert grounds — advisory-only is enforced by absence,
   plus a test that a <300 Da PAINS-A fragment registers and survives with its flag.
6. **No new web fetchers.** Package versions pinned in `uv.lock`; vendored K-Dense copy
   pinned by commit hash recorded in `third_party/VENDORED.md` with license text.
7. **Registry store shape mirrors the ledger's discipline**: sqlite3 stdlib, WAL, explicit
   `init_db`, schema migration 0001, write-path validation, atomic batch registration
   (compound + aliases + alerts + stereo counts in one transaction). RDKit IS allowed in
   this package (project substrate), unlike the ledger.

## Risks

- `medchem` import cost / dependency weight (pulls datamol, loguru, etc.) — accepted; alert
  matching is offline and one-time per compound; pin and lock.
- Tautomer canonicalisation can occasionally alter stereo perception on exotic inputs —
  that is exactly what decision 4's fail-closed guard catches; a failure surfaces loudly
  rather than corrupting identity.
- FilterCatalog matches depend on pattern definitions that evolve with RDKit versions —
  mitigated by pinned `rdkit` + `medchem` versions in the lockfile; a version bump is a
  reviewable event (lockfile diff). If a bump still changes canonical-tautomer output for
  an already-registered source form, re-submission raises `StandardisationDriftError`
  naming both ids instead of silently returning a stale compound_id (review finding D3).
