# Change: add-inhouse-screen-ingest

## Why

The in-house NMR screen is the highest-value, lowest-ambiguity evidence source in the
project: ~900 DSI-poised fragments (Enamine) against CaBdf1-BD1/BD2 from *C. albicans* and
*C. auris*, with MiniFrag screening of human BAZ2B, CBP, PCAF and ATAD2 at an early stage.
Screening is done as mixtures of four, deconvoluted on a mixture hit, read mostly by
15N-HSQC with TSA orthogonal. Getting this into the ledger — including the non-hits — is
what makes the whole triage workflow interpretable: a non-hit from a screened library is a
tested inactive, not an unknown.

## What Changes

- Introduce the `inhouse-screen-ingest` capability: ingest the COMPLETE screened library
  (hits and non-hits alike), writing every screened compound–domain pair as a ledger row
  typed `direct_measurement` — never `library_implied_inactive`, which is reserved for
  literature.
- Every ingested row records the experimental detail: per-fragment weighted chemical shift
  perturbation (ppm), the cutoff applied, the experiment type, mixture membership, and
  whether the result is pre- or post-deconvolution. Pre-deconvolution mixture hits yield
  one `inconclusive` row per member with a shared mixture_id.
- Affinity data: measured KD stored with its uncertainty where available; ligand
  efficiency computed as |ΔG| / heavy-atom count from the measured KD.
- Confidential by default: in-house compounds are marked confidential in the compound
  registry, and an egress guard refuses any external transmission of confidential
  compounds unless `allow_external_egress` is true.
- Adaptation recorded in design.md: the prompt's `pdf-explore` skill does not exist in
  this host; ingest consumes tabular (CSV/record) exports of screening reports and plate
  tables instead — no PDF parsing.

## Capabilities

### New Capabilities

- `inhouse-screen-ingest`: batch ingest of complete in-house NMR fragment screens
  (mixture-aware, pre/post-deconvolution aware) into the evidence ledger via
  target-curation and chemistry-curation, with confidentiality marking and an egress
  guard for downstream capabilities.

### Modified Capabilities

None. (Uses chemistry-curation's registry and the ledger's existing canonical fields,
including `infra_note`, without schema changes.)

## Impact

- New package area: `src/bromodomain_triage/ingest/` plus tests.
- Populates the ledger with the workflow's primary internal evidence; consumed by
  chemotype-matching, promiscuity-assessment, and hit-triage-report.
- Establishes the egress-guard contract every later external-calling capability must use.
