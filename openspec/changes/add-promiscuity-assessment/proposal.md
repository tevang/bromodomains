# Proposal: add-promiscuity-assessment

## Why

The dossier currently calls a fragment promiscuous after counting non-bromodomain PDB entries, not
unrelated target classes, and reports neither the observed classes nor the reasons for the warning.
It also discards structural-alert match details and gives no availability state for proposed growth
vectors. These omissions can turn recurrence into apparent support, hide assay-interference risk,
and make an unqueried chemical space look like an empty one.

## What Changes

- Add a curated, provenance-complete observed-binding store for every non-bromodomain occurrence in
  the committed eight-hit exact lookup: CCD/compound identity, selected target class, polymer entity,
  UniProt/SIFTS domain boundaries and exact observed sequence, source title, and retrieval provenance.
  Replay these public observations into the existing ledger as `structural_pose` rows without making
  them bromodomain-tier evidence and without a ledger schema migration.
- Add a versioned target-class assessment that counts distinct unrelated observed-bound classes,
  names them, retains repeated observations of one class as recurrence context, and never uses the
  resulting liability as tier support. Preserve the existing fixture `promiscuity_flag` cell while
  adding explicit count/class/liability fields.
- Extend the existing medchem integration with aggregation/frequent-hitter-risk and
  reactive/unstable-group screens. Report catalogue, filter entry, matched atom indices, and canonical
  matched-substructure SMILES while retaining the legacy alert-pair API and advisory semantics.
- Associate each proposed growth vector with a reproducible ZINC22/CartBlanche22 analogue-query
  record. Resolve suppliers and report distinct purchasable analogues separately for physical
  catalogue space and make-on-demand space, including overlap and unique totals.
- Add an offline ZINC replay store and an injected `mcp-zinc` service boundary. No `mcp-zinc`
  resource is advertised in this host, so production vectors must show an explicit unavailable state,
  not zero. Only a complete, terminally resolved search covering both availability spaces with zero
  purchasable analogues may be labelled `synthesis-required`.
- Add the recurrence, alert, and availability results to the ranked CSV and dossier. Preserve every
  normative legacy fixture cell and the existing tier/ranking behavior; all added fields are additive.
- Strengthen report validation so recurrence claims resolve to fresh-ledger rows, alert claims
  resolve to reproducible medchem matches on the same standardised parent, and availability claims
  resolve to complete typed query/response records or explicit unavailable records.
- Pin `medchem==2.1.1` at the project metadata level (already the locked version) so catalogue changes
  are reviewable. No new runtime dependency or live-service credential is required for offline replay.

## Capabilities

### New Capabilities

- `promiscuity-assessment`: class-level observed-binding recurrence and liability, detailed
  aggregation/reactivity alerts, growth-vector analogue availability, ZINC offline replay, and the
  unavailable-versus-verified-empty contract.

### Modified Capabilities

- `hit-triage-report`: clarify the traceability boundary for compound–target observations versus
  chemistry/service-derived annotations, while retaining unique fresh-ledger resolution for all
  compound–target claims and adding mandatory source/completeness validation for the new annotations.

## Impact

- New implementation under `src/bromodomain_triage/promiscuity/`, with additive changes at the
  structure replay, chemistry alert, triage assessment, next-experiment, and rendering boundaries.
- New committed, text-only public evidence and ZINC replay artifacts under `data/promiscuity/`.
  Confidential structures and confidential query/response payloads remain out of committed stores.
- Regenerated `data/triage/hit_triage_report.csv` and `data/triage/hit_triage_dossier.md` retain all
  legacy columns and values but gain the specified liability, alert, and availability columns.
- Offline tests plus explicitly marked online service tests only. The default suite performs no
  network access; a missing, partial, malformed, or incomplete ZINC result can never become a count.
