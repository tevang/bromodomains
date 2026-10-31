# Tasks

## 1. Domain target model and seed table

- [ ] 1.1 Implement the immutable `DomainTarget` record (accession, start, end, domain
      sequence, organism, protein name, InterPro match id, source, retrieved_at) with the
      derived `target_domain_id` property, per design decision 3
- [ ] 1.2 Implement the online seed builder (UniProt REST + InterPro IPR001487/Pfam PF00439)
      that emits `data/targets/targets_seed.json` with per-record provenance; network access
      confined to this entry point
- [ ] 1.3 Build and commit the seed: 43 reviewed human bromodomain proteins (59 domains),
      Q5A4W8 (CaBdf1), A0AAW0VEM6 (C. auris orthologue), P35817 (S. cerevisiae Bdf1); HALT and
      report if any live value contradicts the spec scenario anchors (Q5A4W8 → 206-317,
      383-494)
- [ ] 1.4 Offline tests offline: seed loads, every record is well-formed
      (`target_domain_id` format, sequence letters, boundary order), the scenario anchors are
      reproduced, and the seed contains one record per domain occurrence (59+ human + fungal
      records, no per-protein collapse)

## 2. Resolution API

- [ ] 2.1 Implement `resolve(mention, organism=None) -> list[DomainTarget]` over the seed
      (UniProt accession, protein name, gene name), organism-disambiguated; ambiguous
      unqualified mentions return an explicit error listing candidates, never a guess
- [ ] 2.2 Tests: Q5A4W8 resolves to exactly two records (206-317, 383-494) each carrying its
      own domain sequence; unqualified multi-organism mentions error with candidates

## 3. Construct registry

- [ ] 3.1 Implement `data/targets/constructs.json` registry: construct boundaries stored
      separately from annotated domain boundaries, linked by accession
- [ ] 3.2 Implement span checking: a construct not spanning the annotated domain is flagged
      `construct_does_not_span_domain` (spec scenario)
- [ ] 3.3 Tests: the spec scenario (construct 220-400 vs domain 206-317) is flagged; a
      spanning construct is not

## 4. Multi-domain attribution flagging

- [ ] 4.1 Implement the attribution checker (domain count + assay description) emitting
      `domain_attribution_unverified` plus confidence guidance per spec
- [ ] 4.2 Implement `row_flags(record) -> dict` returning canonical-compatible ledger field
      values (infra_note token + confidence_reason text), per design decision 4
- [ ] 4.3 Tests: ambiguous ChEMBL-style record gets the flag and downgraded confidence
      guidance; domain-named assay does not; `row_flags` output passes ledger
      `validate_row` when merged into a valid row

## 5. Integration

- [ ] 5.1 End-to-end offline test: resolve target → curate construct → flag check → merge
      `row_flags` into a ledger-valid row (uses the archived evidence-ledger API)
- [ ] 5.2 Run `~/.local/bin/uv run pytest -q -m "not online"` and `openspec validate
      add-target-curation --strict --no-interactive`; both green
