# Tasks

## 1. Tabular input and batch model

- [x] 1.1 Implement `ScreenObservation` + `ScreenBatch` records and the CSV loader per
      design decision 1 (column mapping contract, fail-loudly per-row validation naming
      plate/well; mixture_id required when deconvolution_status=pre)
- [x] 1.2 Unit tests: column mapping, missing-field errors, malformed rows rejected with
      plate/well named, dossier-style "Plate 4 B5" naming maps to plate/well

## 2. Ingest pipeline

- [x] 2.1 Implement `ingest_screen(batch, ledger, registry, seed)`: resolve assayed
      domain via target-curation (target_domain_id + domain sequence; unknown targets
      fail the batch), curate each fragment via chemistry-curation
      (source_kind=in_house, library/plate/well), compute outcomes per design decision
      `2`, and append ledger rows per design decision 3 mapping
- [x] 2.2 Implement mixture semantics: pre-deconvolution above-cutoff mixture ⇒ N
      inconclusive rows sharing mixture_id tokens, none active; deconvoluted members
      resolve active/inactive by cutoff
- [x] 2.3 Implement batch idempotency guard (`BatchAlreadyIngestedError`) and atomic
      per-batch ledger append
- [x] 2.4 Tests for spec scenarios: 900-compound/8-hit synthetic campaign ⇒ ~900 rows,
      ~892 inactive direct_measurement, ZERO library_implied_inactive; mixture-of-4
      pre-deconvolution ⇒ 4 inconclusive rows, shared mixture_id, none active

## 3. KD and ligand efficiency

- [x] 3.1 Implement KD row writing (value mM + `kd_uncertainty_mm` infra_note token) and
      LE computation (|ΔG|/HA, R = 1.9872e-3 kcal/mol/K, T = 298.15 K, analytical
      σ propagation) as its own ledger row per design decision 4
- [x] 3.2 Tests: spec anchor 11D6 (KD 1.138 ± 0.124 mM, 14 HA) ⇒ 0.287 ± 0.005
      kcal/mol/HA within tolerance; rows carry the required tokens; KD absent ⇒ no
      LE row

## 4. Confidentiality and egress guard

- [x] 4.1 Implement `is_confidential(compound_id)` (≥1 in-house alias in registry) and
      `assert_egress_allowed(structure_or_id, allow_external_egress=False)` raising
      `EgressRefused` naming the compound; structure arguments resolved through
      chemistry-curation so salt forms of in-house fragments stay confidential
- [x] 4.2 Tests for spec scenarios: confidential hit refused without flag, allowed with
      flag=true; public-catalogue-only compound not blocked; a public salt form of an
      in-house fragment is still confidential

## 5. Integration

- [x] 5.1 End-to-end test: synthetic campaign CSV (mixtures + singles + one KD hit)
      through CSV loader → ingest → ledger queries (outcome/evidence_type/threshold
      re-query) → registry provenance (plate/well present) → egress refusal
- [x] 5.2 Run `~/.local/bin/uv run pytest -q -m "not online"` and `openspec validate
      add-inhouse-screen-ingest --strict --no-interactive`; both green
