# Tasks

## 1. Ledger schema and storage

- [ ] 1.1 Implement schema-definition module for `evidence_row` and `run` (fields, enums for
      `outcome` and `evidence_type`, NOT NULL constraints, indexes) per design.md
- [ ] 1.2 Implement `init_db(path)` creating the SQLite file (WAL mode) with a
      `schema_migrations` table and migration 0001 applying the schema
- [ ] 1.3 Unit tests: schema creation is idempotent; expected tables/columns/indexes exist

## 2. Row validation

- [ ] 2.1 Implement `validate_row(dict)` enforcing canonical fields, enum vocabularies,
      target_domain_id `<UniProt>:<start>-<end>` format, InChIKey format check (no RDKit
      dependency), and mandatory provenance + writing agent/run_id
- [ ] 2.2 Unit tests: each spec violation (missing provenance, bad enum, bad target_domain_id,
      binary-only NMR row without continuous observable) is rejected with a named error

## 3. Append / supersede / query API

- [ ] 3.1 Implement `append(rows)` — validates the whole batch atomically, writes run record +
      rows
- [ ] 3.2 Implement `supersede(row_id, new_row)` — appends the new row and marks the old one
      with `superseded_by`
- [ ] 3.3 Implement `query(filters)` — default excludes superseded rows; `include_superseded`
      option; aggregate helper that never pools `library_implied_inactive` with
      `direct_measurement` inactives
- [ ] 3.4 Unit tests covering every spec scenario (inference vs measurement filtering,
      threshold re-query on stored continuous observable, separate inactive buckets,
      supersession chain visibility, provenance rejection)

## 4. Integration

- [ ] 4.1 End-to-end test: init → append mixed direct/inferred rows → query filters →
      supersede → verify history retained and current-best view
- [ ] 4.2 Run `uv run pytest -q -m "not online"` and `openspec validate add-evidence-ledger
      --strict --no-interactive`; both green
