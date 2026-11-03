# Design: add-chemotype-matching

## Context

See proposal.md — Why. Two committed binder sets feed this capability: (a) the
structure store's retained bromodomain ligand records (2,339 retained / 2,103
contact-bearing, with `contacts_kac_asn` annotation and ledger rows), and (b) the
bioactivity stores/ledger (ChEMBL-derived binders: ledgered `direct_measurement`
actives, pActivity-normalised, relation-aware). The Milestone-1 dossier fixture
(`bromodomain_openspec_prompts/fixtures/fragment_hit_evidence_dossier.csv`) fixes the
expected output vocabulary — per-hit `motifs`, `nn_tanimoto_PDB`,
`nn_tanimoto_ChEMBL`, `is_substructure_of_PDB_BRD`, `is_substructure_of_ChEMBL_BRD` —
which this capability must be able to produce (tiering and rendering are
`add-hit-triage-report`'s scope).

## Goals / Non-Goals

**Goals**

- Curated, versioned KAc-mimetic motif library (decision 1) with machine-checked
  auditability against the committed structure store (spec scenario).
- Motif matching + per-binder-set prevalence census (decisions 2–3).
- Substructure/MMP/NN matching engine (decision 4) with the sub-300-Da scaffold
  suppression rule.
- Committed match artefacts keyed by compound id, citing ledger row ids (decision 5).
- Domain-group placeholder keyed on `target_domain_id`, `group = ungrouped`
  (decision 6).

**Non-goals**

- No tier assignment or report rendering (`add-hit-triage-report`).
- No pocket similarity/grouping (`pocket-homology-transfer` — placeholder only).
- No new ledger vocabulary; matches are derived artefacts, not ledger rows (the
  citation chain lands on existing `structural_pose` / `direct_measurement` rows).
- No similarity expansion of binder sets, no promiscuity filtering
  (`add-promiscuity-assessment`).
- No code import from NonadditivityAnalysis — conventions only (decision 7).

## Key decisions

1. **Motif library = versioned curated asset** `data/chemotypes/motif_library_v1.json`
   (committed). Per motif: `id` (display name aligned with the dossier fixture's motif
   vocabulary — e.g. `acetamido-aryl`, `1-methyl-pyrazole`), `smarts`
   (RDKit-validated), `citation_doi` (+ optional second), `observed_domains`
   (target_domain_ids), `justification`: list of
   `{pdb_id, ccd, kac_asn_position}` — each MUST resolve to a retained record in the
   committed structure store whose ligand the SMARTS matches AND whose record carries
   `contacts_kac_asn=true`. `MOTIF_LIBRARY_VERSION` constant; any content change bumps
   it. Minimum coverage (spec): acetamide, N-methyl amide, 3,5-dimethylisoxazole,
   methyl-triazole, 2-pyridone, quinolinone, benzimidazolone, dihydroquinazolinone,
   N-methyl pyrazole, thiazole amide, thiadiazole amide. **Normative anchor: no
   invented PDB ids/positions** — the audit test (task 2.2) validates every entry
   against the committed store and fails hard on violation.
   **Amendment (2026-11-03, review round 1, F4):** justifications additionally carry
   `ligand_instance` and `target_domain_id`, and the audit asserts ALL THREE anchor
   fields (`kac_asn_position`, `ligand_instance`, `target_domain_id`) equal the
   anchor store record's — a pdb_id/ccd + retained + kac + SMARTS match alone is not
   sufficient ("no invented positions" is now enforced, not just documented).
2. **Prevalence census = committed derived artefact**
   `data/chemotypes/motif_prevalence.json`: for each motif, count + fraction of
   ligands carrying it in each binder set — (a) PDB set = retained structure-store
   records on seeded domains (recorded universe rule: contact-bearing on a seeded
   bromodomain domain), (b) ChEMBL set = distinct compounds on ledgered ChEMBL
   `direct_measurement` active rows (call rule in force) for seeded targets. Census
   carries `binder_set_universe` definitions, set sizes, computing date, and the
   library + rule fingerprint; deterministic regeneration; stale-fingerprint refusal
   (structure-mining precedent). Prevalence is REPORTED alongside every motif match
   (spec), making ubiquitous motifs (acetamide class) visibly less specific.
3. **SMARTS hygiene**: matching runs on RDKit-sanitised mols; a motif whose SMARTS
   fails to parse or matches its own justification ligand's exclusion-class
   alternative (e.g. matches only via an aromaticity perception quirk) fails the
   audit. Sub-matches are computed once per (mol, motif) — boolean carried + atom
   count, not enumerated exhaustively.
4. **Matching engine** `src/bromodomain_triage/chemotypes/`:
   - *Substructure containment*: query ⊆ binder (RDKit `HasSubstructMatch`,
     chirality-insensitive, on the canonical tautomers produced by
     chemistry-curation's standardisation) against both binder sets; each containment
     records the binder's compound id + the **ledger row ids** that evidence it
     (`structural_pose` rows for PDB set, `direct_measurement` rows for ChEMBL set) —
     this is the citation chain change 8 renders.
   - *Matched molecular pairs*: RDKit `rdMMPA` single-cut fragmentation; a query MMP
     to a binder is recorded with the transform SMARTS and the binder's ledger rows.
     **Amendment (2026-11-03, review round 1, F2/F3/F5) — final MMP restriction
     set and committed-hit shape:**
     1. single-cut `rdMMPA.FragmentMol(maxCuts=1)`, both fragment directions;
     2. context-majority: `2 * context_heavy >= query_heavy` — the cut point must
        leave a shared context carrying at least half the query's heavy atoms;
        this is the noise bound that replaces the naive full index (2.5M
        transforms/hit measured during curation);
     3. relative size gate: `abs(binder_variable_heavy − query_variable_heavy) ≤
        mmp_max_delta_heavy_atoms` (engine parameter; default = the query's own
        heavy-atom count). The earlier absolute Hussain–Rea ≤13-HA cap on the
        BINDER-side variable is REMOVED: it silently discarded exactly the
        fragment→drug elaborations this capability exists to find; the
        query-relative cap both recalls those pairs and stays bounded (measured
        on the acceptance fixture: ≤ 24 considered pairs per (row, set), ≤ 10
        emitted hits);
     4. tightness is measurable in the artefact: every row's `mmp` block records
        `n_pairs_considered` (context-matched candidates BEFORE the delta cap) so
        dropped-pair counts (`considered − n_total`) are auditable per row;
     5. committed MMP hits carry ONLY: binder compound id, `transform_hash`
        (sha256 of `context>>query_variable>>binder_variable`, first 16 hex
        chars), both variable heavy-atom counts, the PUBLIC binder-side variable
        SMILES, and the evidence associations. The shared context (`core`) and
        the query-side variable are NEVER committed — decision 5's
        confidentiality extends to query structure **fragments** (F3).
   - *Nearest-neighbour similarity*: Morgan FP (radius 2, 2048 bits) Tanimoto vs each
     binder set; reported as the top-k **numbers** with binder identity — never a
     gate, never a tier input by itself.
   - *Scaffold identity*: Murcko scaffold (generic) computed for query and binders;
     for queries **< 300 Da**, scaffold identity is recorded as
     `{"scaffold_match": true, "informative": false, "reason": "trivial_scaffold_sub_300Da"}`
     and MUST NOT appear in any evidence-facing field (normative unit test: the 201 Da
     pyridine scenario).
5. **Match artefacts committed, structure-free**: `data/chemotypes/matches_<universe_id>.jsonl`
   keyed by registry `compound_id` (+ library version + binder-set census fingerprint);
   rows carry motif matches {motif_id, prevalence refs}, containment/MMP hit lists
   with ledger row ids, NN numbers, scaffold record — **no SMILES of query compounds**
   (confidentiality convention; the 8 disclosed acceptance hits are public via the
   fixture, everything else stays id-keyed and the registry stays gitignored).
   Artefact is deterministically recomputed; consumed by hit-triage-report.
   **Amendment (2026-11-03, review round 1, F1/F3/F8):**
   - Precedent citations are `evidence_refs` — STABLE content keys
     `{evidence_type, provenance_kind, provenance_ref, compound_id,
     target_domain_id}` grouped per target domain — NEVER the per-environment
     ledger row uuids (uuid4 assigned at each environment's first replay) that
     the round-1 artefact cited. The key resolves to exactly one ledger row in
     ANY fresh replay (`chemotypes.matches.resolve_evidence_refs`); the
     acceptance is the full pipeline run twice into two fresh ledgers producing
     byte-identical artefacts with every ref resolving exactly-once in each
     replay. The append-only ledger semantics are untouched — this is an
     additive consumer-side keying change, no store migration.
   - MMP rows are non-structural on the query side (decision 4 amendment):
     `_assert_structure_free` additionally blocks `core` / `transform` /
     `query_variable` keys anywhere in a row; only the PUBLIC binder-side
     variable SMILES remains (public data).
   - `binder_coverage {n_compounds, n_missing_evidence,
     missing_evidence_compound_ids}` is threaded into every row (JSONL has no
     header), recording binders whose ledger evidence failed to write
     (13 uncuratable PDB records → 4 compounds); per-hit
     `evidence_missing: true` marks hits on those binders (F8).
6. **Group placeholder**: every precedent association carries
   `domain_group = "ungrouped"` and the association key is the evidence row's
   `target_domain_id`; the field name is the seam `pocket-homology-transfer` will
   populate later. Reporting code paths must thread the group field end-to-end even
   though it is constant today.
7. **Activity standardisation conventions (NonadditivityAnalysis, Apache-2.0)**:
   MMP-based potency comparisons use only definitive-relation (`=`) active rows on the
   same target/observable, already pActivity-normalised by bioactivity-db-mining;
   mixed-relation or mixed-observable pairs are excluded from any delta, and no
   potency delta is exported for query fragments (in-house NMR shift data is not a
   potency). The conventions + licence attribution are recorded here and in the
   asset's README section of design; no code import.
8. **Egress discipline**: this capability performs ZERO network I/O — the motif
   library, prevalence census and matching run over committed stores and the local
   registry. Confidential structures never leave the machine (default-deny: nothing to
   deny — no egress paths exist). If a bibliographic check is needed during curation,
   it is a one-off human/dev action, never a runtime path.
9. **Anchors**: NORMATIVE (halt-on-contradiction): (a) motif audit — every library
     entry validates against the committed structure store (SMARTS matches the
     justifying ligand AND `contacts_kac_asn=true` on that record AND the record's
     `kac_asn_position`, `ligand_instance`, `target_domain_id` all equal the
     justification's — amended 2026-11-03, F4); (b) the 201-Da
     pyridine scaffold scenario; (c) minimum motif coverage present and
     RDKit-parseable; (d) dossier-fixture motif vocabulary correspondence: the
     fixture's two observed motif display names (`acetamido-aryl`,
     `1-methyl-pyrazole`) resolve to library ids. SOFT (report-only): prevalence
     ordering sanity (acetamide-class ≫ dihydroquinazolinone-class in the ChEMBL set).
     Any live violation of a normative anchor halts curation/matching with a mismatch
     report — never a silent edit.

## Risks

- **Library curation is the core asset** (prompt warning) → audit-by-test against the
  committed structure store (decision 1) plus the coverage anchor; implementer chooses
  justification entries from RETAINED structure-store records only, so curation is
  grounded in our own mined data rather than hand-picked claims.
- **SMARTS over/under-matching** (e.g. acetamide matching peptide bonds) → sub-match
  hygiene rules in decision 3 + prevalence context + justification audit.
- **Prevalence universe drift** as stores refresh → census fingerprint + stale refusal
  (decision 2); consumers always read the census, never recompute ad hoc.
- **Confidential structure leakage** → structure-free artefacts (decision 5) +
  zero-egress stance (decision 8).
