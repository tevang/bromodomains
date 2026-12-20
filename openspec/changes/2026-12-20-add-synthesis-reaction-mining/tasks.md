## 1. Source manifests, licences and egress policy

- [x] 1.1 Add the `bromodomain_triage.reactions` package with schema-versioned source/run/record models and stable canonical-JSON fingerprints; verify in focused tests that a manifest missing distribution identity, revision, retrieval provenance, digest or licence fails, and that digest tampering fails closed with `source_integrity_failed`.
- [x] 1.2 Implement the per-source licence registry covering USPTO public domain, ORD CC-BY-SA 4.0 with its required citation, SureChEMBL attribution and Europe PMC per-article terms; verify every curated row and every export carries a record-level licence token and that the export manifest enumerates each distinct licence with its attribution text.
- [x] 1.3 Implement the standing refusal list (Reaxys, CAS/SciFinder, Pistachio, redistribution-forbidding vendor corpora) producing `source_refused` with a reason; verify with a transport spy that no request is issued, that a refused source is distinguishable from an empty result, and that no mirror, partial scrape or generated substitute is accepted.
- [x] 1.4 Implement whole-batch egress preflight with an exact public-host allowlist and default-deny policy; verify confidential and unclassified structures and any connectivity derived from them are refused before the first call, that the excluded count is recorded explicitly, and that no trace carries a confidential structure.

## 2. Ligand universe from the ledger

- [x] 2.1 Implement the ledger-backed universe resolver admitting only compounds with domain-specific measured binding or a structurally resolved domain complex. Materialize the production evidence ledger and curated registry from committed public evidence stores and registry inputs. Verify digest-checked inputs, traceability from a real accepted measurement and a retained structure to original source records, and rejection of similarity, scaffold, synonym, vendor-analogue, curator-asserted, unverified attribution and nonspecific assay evidence.
- [x] 2.2 Implement the content-addressed universe snapshot written before any corpus query, with its digest stamped on every downstream row; verify a mid-run ledger append does not alter the running snapshot and that a second run produces a new version rather than mutating the first. Verify the production snapshot identifies the input versions, configuration and inclusion/exclusion counts.
- [x] 2.3 Implement the configurable binding-evidence filter (evidence type and potency threshold) recorded in the snapshot header; verify the threshold in force is retrievable from any output row and that changing it requires a new snapshot version.

## 3. Corpus adapters

- [x] 3.1 Implement the USPTO text-mined adapter over a named immutable Lowe distribution and archive inventory, preserving the source's own role assignment verbatim alongside any normalisation; verify role normalisation never overwrites the source assignment and that malformed records are recorded as parse failures rather than dropped silently.
- [x] 3.2 Implement the Open Reaction Database adapter over a named immutable ORD distribution and shard inventory, preserving reagents, solvents, conditions and stoichiometry as the schema reports them; verify absent fields stay explicitly absent with no imputation.
- [x] 3.3 Implement revision-pinned cleaned-redistribution adapters rejecting any "latest" or floating reference; verify an unpinned reference fails admission.
- [x] 3.4 Implement the SureChEMBL patent-family index adapter mapping a ligand to disclosing patents with attribution, and public patent full-text retrieval for procedures; verify an unresolvable ligand yields an explicit unresolved state and that the bioactivity-side patent exclusion in `literature-evidence-mining` is not contradicted (patent reactions are a distinct claim type).
- [x] 3.5 Route open-access experimental-section acquisition through the existing literature retrieval, snapshotting, retraction-check and five-papers-per-ISO-week curator budget rather than a second literature stack; verify the budget is honoured with an engine-invocation spy and that no second retrieval path exists.

## 4. Exact-identity matching and route reconstruction

- [x] 4.1 Implement one-time chemistry-curation standardization on entry with before/after hashes and no downstream re-standardization; verify a double-standardization attempt fails and hashes are preserved on every row.
- [x] 4.2 Implement full-InChIKey and first-block matching with the matched comparison and both identifiers recorded; verify a stereoisomer match is typed `inchikey_block` as a candidate and confers no exact binding claim on the reaction product, and that similarity, MCS, scaffold and synonym paths do not exist.
- [x] 4.3 Implement bounded recursive precursor expansion with stable route ids, step positions, parent-product links, recorded link provenance, deterministic termination and cycle detection; verify cyclic precursor relations terminate with `cycle_detected` and no step is emitted twice in one route. Verify that corpus-derived links remain distinct from route order documented by primary evidence.
- [x] 4.4 Implement explicit `precursor_unresolved` and depth-limited terminus states; verify no reagent, solvent, condition or intermediate structure is invented to close a gap and that gaps are counted in the run report.

## 5. Bromodomain and organism annotation

- [x] 5.1 Implement the per-binding annotation writer emitting UniProt accession, domain boundaries, domain sequence, protein name, NCBI taxon id, organism scientific name, evidence type and supporting ledger row ids; verify a protein-level identifier alone fails to satisfy target identity.
- [x] 5.2 Verify multi-domain, multi-protein and multi-organism ligands emit one row per binding and are never collapsed, using a ligand with evidence against both domains of one protein and a ligand with evidence in two organisms.
- [x] 5.3 Implement organism resolution from the curated target domain's pinned UniProt evidence only; verify a free-text assay description never populates organism and that unresolvable names and taxon identifiers are explicitly unknown with a resolution status.

## 6. Typed store, replay and leakage control

- [x] 6.1 Implement the append-only reaction store with atomic durable writes, deterministic logical ids and a manifest of schema version, per-type counts, per-source licence, retrieval dates and shard digests verified against the shards; verify truncated or tampered history fails closed.
- [x] 6.2 Implement the reported / text-mined / generated record typing with generator identity, version and template recorded on generated steps and the overall reaction they expand from; verify any pooled count, statistic or split across types is refused and counts are reported per type.
- [x] 6.3 Verify acquisition replay against unchanged pinned sources is idempotent — no duplicate records, unchanged manifest digests.
- [x] 6.4 Implement overlap detection between curated bromodomain records and named, pinned training inputs using original source-record identity and versioned canonical overall-reaction identity. Verify per-record overlap provenance for original and cross-corpus duplicates, explicit unresolved results for incomplete comparisons, and exclusion of overlapping and unresolved results from a split claimed disjoint.

## 7. Exports, migration and documentation

- [x] 7.1 Implement the per-step tabular export (reactant/product SMILES, record type, reagents, solvent, conditions, reported yield, route id and position, compound identifiers, source location, licence), the route-grouped structured export, and the ligand annotation table; verify round-trip against committed fixtures.
- [x] 7.2 Implement the mechanistic-model input export recording target format, generator identity and version, and per-record generation failures with reasons; verify the export asserts no model accuracy, coverage or benchmark figure.
- [x] 7.3 Curate the nine compound-specific Hewings and PFI-1 steps with their primary evidence and licences and preserve the ten legacy rows in a separate compatibility artifact. Verify that the compatibility artifact reproduces the archival data, that B3alt is labeled as a series-level benchmark instantiation outside the curated PFI-1 route without independent compound-specific evidence, that B1 stays scheme-only without a procedure or yield, and that A6 remains a first-block-only candidate against the stereospecific 3SVG ligand. Verify all absent fields remain absent.
- [x] 7.4 Write a `data/reactions/` manifest mirroring the bioactivity-store layout and document per-source terms, the standing refusal list, the egress policy, pinned distributions and actual acquisition coverage, including which Lowe archives and ORD shards were processed and which inputs were unavailable, failed, unprocessed or omitted. Verify counts against the manifest and verify that a fixture or partial run cannot be mistaken for a full distribution scan or a successful empty result.
- [x] 7.5 Add offline fixtures and tests for every adapter over small committed corpus excerpts and mark live-corpus, SureChEMBL, patent full-text and Europe PMC tests `@pytest.mark.online`; verify `uv run pytest -q -m "not online"` passes and the existing eight-hit triage replay is unchanged.
