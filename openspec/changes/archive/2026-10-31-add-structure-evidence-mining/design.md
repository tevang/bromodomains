# Design: add-structure-evidence-mining

## Context

See proposal.md — Why. This capability turns public PDB structure data into
domain-anchored facts the ledger can carry (`structural_pose` evidence) and feeds the
Milestone-1 validating case (Plate 4 B5 ↔ 5R4Z/ATAD2 plus its non-bromodomain other-target
hits). Confidentiality boundary: everything here is PUBLIC reference data on the inbound
side; any outgoing query about OUR compounds must pass the ingest capability's egress
guard before touching the network (design decision 8).

**Connector adaptation** (recorded per run instructions): the prompt names the Claude
Science connector `mcp-structures-interactions` (`pdb_get_structures`, `pdb_get_ligands`)
and suggests `rcsb/rcsb-mcp` (MIT) as the external equivalent; neither exists in this
host. The equivalent public RCSB services are used directly over HTTPS:
- RCSB Search API (`search.rcsb.org`) for PF00439/Pfam member entries and for graph-exact
  chemical structure queries;
- RCSB Data API (`data.rcsb.org`) for entry/polymer/non-polymer metadata, UniProt
  cross-references, and deposition/campaign metadata;
- `files.rcsb.org` for mmCIF coordinate files, parsed with gemmi.

## Goals / Non-Goals

**Goals**

- Two stores (both committed, small, text-only — coordinates and mmCIF files are NEVER
  committed):
  1. `data/structures/structure_evidence.jsonl` — mined per-ligand records: every
     non-polymer ligand of every PF00439 entry, retained or excluded, with exclusion
     reason, contact residues (UniProt numbering), KAc-Asn contact flag, campaign
     identity, ligand identity (CCD id + SMILES), chain, target-domain linkage, and
     retrieval provenance (retrieval date per entry).
  2. `data/structures/exact_lookup_cache.json` — cached graph-exact lookup results per
     standardised compound (compound_id → entries labelled bromodomain/non-bromodomain,
     retrieval date), so triage and the validation harness can replay offline.
- Online miner entry points (never in the offline check; network only here):
  `mine_pf00439_dataset()` (retrieve → parse → contacts → exclusion → persist store) and
  `refresh_exact_lookup(compound_records)` (guarded, see decision 8). Both are idempotent,
  resumable per entry, and record per-entry retrieval dates.
- Ledger writer `write_structural_pose_rows(...)`: for retained, domain-contacting ligands
  whose chain resolves to a curated target domain, write ledger rows
  (evidence_type=structural_pose, outcome=active, provenance_kind=pdb_id) with contact and
  campaign tokens in infra_note.
- Exclusion engine: maintained additive list (crystallisation additives, cryoprotectants,
  PEG series, buffers, ions, cofactors) + heavy-atom floor, every exclusion recorded with
  reason (`list:<CCD>` or `heavy_atom_floor:<n>` / `cofactor`).
- Contact engine (gemmi): heavy-atom distances ≤ 4.5 Å against the polymer chain, per-residue
  contact set mapped to UniProt numbering via the mmCIF `struct_ref_seq` alignment.
- KAc-Asn detector (decision 6) — scenario-anchored on 5R4Z/GWA (nine contacts, flag true).
- Offline test suite on synthetic mmCIF fixtures + committed-store assertions; `@online`
  tests re-verify the two spec scenario anchors against live RCSB (5R4Z/GWA contacts;
  Plate 4 B5 exact lookup) exactly like the target-curation seed builder did.

**Non-goals**

- No electron-density/PanDDA event-map analysis (presence of a modelled ligand in a
  deposited entry is the evidence; density assessment is out of scope).
- No committed coordinate data; no mining of non-PF00439 entries for pose rows.
- No similarity/substructure queries (that is chemotype-matching); exact lookup is
  identity only.
- No ledger schema or registry schema changes.

## Key decisions

1. **Gemmi over RDKit for coordinates.** gemmi parses mmCIF natively, exposes
   label/auth numbering and the struct_ref_seq UniProt alignment tables needed for
   decision 4's numbering convention, and is a light pinned dependency. RDKit stays the
   substrate for ligand structure identity (CCD SMILES → `curate_structure`).
2. **Everything mined is recorded; exclusion is a flag, never a filter.** The store holds
   one record per (entry, ligand instance): retained records carry full annotation;
   excluded records carry the reason. Queries "retained only" are a store filter. This
   satisfies the additive-exclusion audit requirement by construction.
3. **PF00439 scoping by polymer annotation.** Retrieval = RCSB Search API for entries
   with a polymer entity annotated with Pfam PF00439 (public family membership, matches
   the target-curation source). Bromodomain-labelling of exact-lookup hits reuses the
   same membership set: an entry is `bromodomain` iff it is in the mined PF00439 set
   (recorded as `label_basis=pfam_membership`).
4. **Residue numbering = UniProt, always.** Contacts are computed on chain coordinates,
   then residues are reported in UniProt numbering via mmCIF `struct_ref_seq`/
   `pdbx_auth_seq_align` mappings (the same source convention InterPro boundaries use).
   A chain that cannot be mapped to a seeded target domain gets `target_domain_id=null`,
   a recorded `skip_reason`, and no ledger row (but its store record persists).
   Two verified cases of the never-guess `no_domain_contact` fallback (live RCSB
   diagnosis 2026-10-31, review round 3, G1) are locked by store-level regression
   tests in `tests/test_structures_anchors_offline.py`:
   - **5IGM (BRD9 bromosporine, BMF):** the deposit's own `struct_ref_seq` maps the
     contacting chains to Q9H8M2 UniProt 14-134 — a span ENDING exactly at the seeded
     BRD9 bromodomain start (Q9H8M2:134-242; 1-residue overlap). Every ligand contact
     lands at UniProt 43-106, outside the seeded span, so the ligand records stay in
     the store with `no_domain_contact` and null domain fields. Sibling BRD9 entry
     4UIV (db 134-238) resolves normally — this is the deposit's own numbering, not
     an accession-resolution failure, and the contacts are never re-mapped by guess.
   - **4CUP (BAZ2B fragment, ZYB):** the contacting chain maps to Q9UIF8 UniProt
     1858-1972 — zero overlap with the seeded BAZ2B bromodomain (2058-2166); its
     contacts (UniProt 1893-1950) sit N-terminal of the bromodomain as deposited.
     Sibling BAZ2B entries (e.g. 5CQ5, db 1954-2068) resolve normally.
5. **Additive list = versioned constant set.** Canonical CCD ids grouped by class
   (ions, buffers, cryoprotectants/small organics like GOL/EDO/DMSO, PEG polymers by
   pattern family, common detergents, cofactors like PLP/FAD/NAD/HEME/ATP-class) plus a
   documented heavy-atom floor (default <5 heavy atoms) applied only to ligands NOT in
   the class lists (the floor exists to catch unlisted junk; class-listed cofactors are
   excluded by reason `cofactor` regardless of size). The list lives in code with a
   version constant; changes are reviewable diffs.
6. **KAc-Asn detector rule (scenario-anchored).** The conserved acetyl-lysine-binding
   asparagine is detected on the domain's seeded sequence as the Asn immediately preceded
   by a Tyr (YN dipeptide) within the BC-loop window of the domain (the middle fraction
   of the domain by sequence position — module constants `KAC_ASN_WINDOW` 0.35-0.75 and
   `KAC_ASN_TOLERANCE` 0.05, covering the fungal CaBdf1 BC-loop YN at frac ~0.39-0.40 as
   well as the canonical BET/ATAD2 positions at ~0.74-0.77 while staying clear of the
   known non-BC-loop YN decoys below ~0.28; review round 1, F3 — and a documented
   failure mode per target).
   A mined ligand's `contacts_kac_asn` is true iff that Asn's UniProt position is in the
   contact set. The 5R4Z/GWA anchor (nine contacts, flag true) is a normative acceptance
   test: if live mining contradicts it, the miner HALTS with a mismatch report (same
   discipline as the target-curation scenario anchors), rather than silently editing the
   rule.
7. **Campaign identity from metadata.** For each entry, campaign identity is derived from
   RCSB metadata (title/group-deposition indicators, e.g. PanDDA/XChem/fragment-screen
   keywords and deposition series) via a documented, versioned derivation rule; the raw
   title is stored verbatim alongside the derived label (`campaign=...`,
   `campaign_basis=...`).
8. **Exact-lookup egress discipline.** The graph-exact query transmits the standardised
   structure (SMILES) of the queried compound to RCSB. For public compounds this is
   unrestricted. For confidential in-house hits — including Plate 4 B5, whose validating
   case the spec REQUIRES — this IS external egress of a confidential structure, so per
   the project default-deny convention the refresh entry point routes every compound
   through the ingest capability's `assert_egress_allowed` and transmits only when the
   caller explicitly passes `allow_external_egress=true`. That explicit-flag refresh IS
   the sanctioned path for the spec's validating case, and the egress is recorded in the
   cache provenance (`egress: explicit, allow_external_egress=true,
   refresh_timestamp`). The offline check and all default pipeline runs read ONLY the
   committed cache. (If the owner later rules B5's structure must never leave, refresh
   is skipped and the offline cache stands unchanged.)
   recorded in the cache provenance (`egress: explicit, allow_external_egress=true,
   refresh_timestamp`). The offline check and all default pipeline runs read ONLY the
   committed cache. (If the owner later rules B5's structure must never leave, refresh
   is skipped and offline cache stands unchanged.) This matches the ledger project's
   default-deny convention by funnelling the single allowed outbound path through an
   explicit flag.
9. **Scale/updatability.** The miner processes the PF00439 entry list alphabetically,
   idempotent per entry (re-mining an entry replaces exactly that entry's records and
   updates its retrieval date), so partial refreshes are cheap; a full run compiles the
   store from per-entry shard files under `.work/` before atomically replacing the
   committed store (mkstemp+os.replace, same discipline as the other stores). Each
   shard record carries a miner rule fingerprint (exclusion-list version, heavy-atom
   floor, KAc-Asn window/tolerance, contact-engine mapping rule — review round 1, F6);
   a shard only resumes when its fingerprint matches the current rules, so any engine
   change automatically re-mines the affected entries instead of reusing stale shards.
   Per-run mining reports (`data/structures/mining_report_*.json`) are UNCOMMITTED per
   -run audit artefacts (git-ignored): they bake in the numbers of one run and would
   silently diverge from refreshed stores if versioned (review round 1, F2).
10. **Ledger row shape.** structural_pose rows: assay_method="crystallographic pose",
    assay_observable="domain contacts within 4.5A", value=null (units null),
    outcome=active, evidence_type=structural_pose, no threshold pair (allowed for
    structural_pose per archived validation), measured_on = construct's domain id
    (construct contacts recorded verbatim; construct-vs-domain flagging rides
    target-curation's construct registry when boundaries are reportable), infra_note
    tokens: `contacts=<n>`, `kac_asn=<bool>`, `campaign=<id|none>`, `ccd=<CCD>`,
    provenance_ref=`<pdb_id>/<ccd>/<chain>`.

## Risks

- RCSB API schema drift → mitigated by pinned JSON parsing with keyed fallbacks and by
  anchors halting on mismatch (decision 6; the two scenario anchors cover contact
  geometry AND exact lookup).
- The YN/BC-loop Asn heuristic may miss atypical family members → only the anchor
  (5R4Z) is normative; other targets carry `kac_asn_basis=heuristic` and a target-level
  failure count in the miner report, reviewable per refresh.
- mmCIF numbering edge cases (insertions, missing struct_ref_seq) → recorded as
  skip_reason on the affected records; never guessed.
- Full-PF00439 mining run time is network-bound (hundreds of entries) → idempotent
  per-entry shards (decision 9) make interruption/resumption trivial; the committed
  store is the product, only refreshed explicitly.
