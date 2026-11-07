# Promiscuity assessment

This package supplies additive, offline liabilities for the disclosed-hit triage report.

- `observations.py` reads `data/promiscuity/observed_binding.jsonl`. The 15 validated public
  observations cover every current non-bromodomain exact-cache occurrence. They retain CCD/parent
  identity, selected entities, a contiguous SIFTS/UniProt interval, exact observed sequence,
  version-v1 class/group mapping, source fingerprints and data-use terms. Runtime and tests do not
  read the one-time builder's audited `/tmp/opencode` inputs.
- `ledger_writer.py` replays observations as non-seeded `structural_pose` rows. Their provenance is
  `<PDB>/<CCD>/<nonpolymer-entity-number>/<polymer-entity-number>` and their observable is only a
  modelled ligand in the selected polymer entity; no ligand–residue contact or bromodomain tier
  support is inferred. Recurrence allows three or more distinct unrelated groups to raise a
  liability, never an evidence tier. The legacy `ExactStructureEvidence.promiscuity_flag` remains
  unchanged.
- `chemistry.alerts.match_alert_details` (in the chemistry package) supplies the detailed medchem
  2.1.1 screens. Aggregation/frequent-hitter risk and reactive/unstable-group risk are separate
  advisory categories. Every atom set retains its catalogue, filter entry, zero-based parent atom
  indices, canonical matched SMILES and stable match/screen fingerprints. The registry's original
  six-catalogue `match_alerts()` pairs are unchanged.
- `availability.py` owns stable public growth-vector identities and typed ZINC records. Candidate
  structures are standardised at the injected-service boundary, the seed is excluded, parents and
  suppliers are deduplicated, and catalogue/make-on-demand/overlap/union counts are recomputed on
  load. Only a complete zero union after terminal searches in both spaces and terminal supplier
  resolution is `synthesis-required`. Every unavailable, failed or incomplete state has null counts.
- `zinc.py` accepts only discovery-backed operation/version metadata and an injected `invoke()`
  client. There is no built-in REST route or guessed operation. It validates egress for the entire
  batch before the first invocation using `assert_egress_allowed`; default-deny refusal returns no
  availability record. The default report performs no transport.

The committed `zinc_availability.json` contains three `public_fixture` records for the current A/B
vectors. Because no `mcp-zinc` resource is configured, each says exactly `mcp-zinc not configured`,
with a null response and null counts. Positive, zero and malformed response tests use synthetic
records under pytest temporary directories and are never production evidence.

Recurrence citations use the ordinary five-field ledger content key and must resolve uniquely after
fresh replay. Medchem screens are recomputed from the disclosed source structure and vector claims
are revalidated from their typed source record after rendering; neither is inserted into the ledger
as artificial target evidence.
