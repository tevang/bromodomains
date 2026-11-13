## 1. Immutable source and run contracts

- [ ] 1.1 Add the literature package and schema-versioned run/source/citation/candidate models with stable canonical-JSON fingerprints; verify malformed statuses, missing DOI/provenance/terms/source locations and digest tampering fail in focused contract tests.
- [ ] 1.2 Implement whole-batch egress preflight, exact public-host allowlists and default-deny network policy; verify with transport spies that confidential/unclassified content, derived connectivity and network engine endpoints are refused before the first call and produce no secret-bearing trace.
- [ ] 1.3 Implement immutable Europe PMC and licensed-local full-text admission with retrieval metadata, exact-content snapshots, licence/terms and abstract/substitution rejection; verify two versions cannot cross-bind and offline replay reproduces identical source hashes.
- [ ] 1.4 Implement retrieved-only citation rendering and Europe PMC retraction/withdrawal checks bound to source identity/version; verify unretrieved citations, inconsistent identifiers, retracted/withdrawn papers, malformed responses and outages cannot become publication-eligible, and successful status is `no_retraction_flag_found`.

## 2. Validated engine adapters and candidate acquisition

- [ ] 2.1 Implement external `EngineManifest` validation and actual source-revision/version handshakes for separately installed BioMiner and MARCUS-compatible OCSR engines; verify missing installs, wrong revisions, proprietary/unknown licences and test-double manifests are rejected with unavailable/failed states.
- [ ] 2.2 Implement the pinned local BioMiner argument-vector invocation and bounded tabular-output adapter with isolated run directories, timeouts, source locations and raw-input/output hashes; verify every candidate carries engine name/version/revision and source-content identity without any bespoke extraction fallback or shell execution.
- [ ] 2.3 Implement independent OCSR result adapters and typed candidate-only acquisition batches/traces; verify failed, unavailable, refused, zero-candidate and valid outcomes remain distinct and no acquisition interface exposes a ledger or chemistry-registry writer.

## 3. Structure, target and measurement verification

- [ ] 3.1 Implement one-time chemistry standardization and exact standardized-parent InChIKey verification against cached/live PubChem or ChEMBL records with database IDs and request/response provenance; verify name, fuzzy, substructure, similarity, empty, ambiguous and parse-failed responses never verify a structure and no registry write precedes verification.
- [ ] 3.2 Implement same-depiction independent-OCSR agreement verification; verify canonical agreement proceeds to review and any disagreement produces `ocsr_disagreement` and blocks publication even when one output has an exact database match.
- [ ] 3.3 Implement curated target-seed resolution, domain/construct attribution flags and caps, and source-faithful assay/relation/value/units/outcome/threshold binding; verify ambiguous proteins/domains cannot become unrestricted full-confidence rows, definitive calls without their actual threshold fail, and unsupported outcomes remain inconclusive.

## 4. Review budget and durable human decisions

- [ ] 4.1 Implement serialized append-only queue events with atomic durable writes, monotonic state folding, validation on restart and deterministic logical IDs; verify duplicate replay, malformed/truncated history and conflicting events cannot duplicate or silently alter queue state.
- [ ] 4.2 Implement the default system-wide five-distinct-papers-per-ISO-week pre-extraction admission budget and explicit versioned overrides; verify deterministic ordering, same-paper replay, week rollover, zero budget and the sixth-paper `review_budget_exceeded` deferral with an engine-invocation spy proving no sixth call.
- [ ] 4.3 Implement approval/rejection/needs-correction decisions and curator checklist records with fingerprints over candidate, source, target/assay, engine, structure and retraction evidence; verify every changed input invalidates approval, modified history fails closed, identical decisions are idempotent and unreviewed/null-confidence candidates cannot become primary-eligible.

## 5. Conditional library-implied inactives

- [ ] 5.1 Implement versioned complete `ScreenedLibraryManifest` and detection-limit-bound screened-minus-reviewed-hits candidate generation; verify unnamed/partial libraries, unscreened members, unresolved library structures, missing limits and incomplete hit accounting each yield zero inferred candidates with distinct refusal reasons.
- [ ] 5.2 Map human-confirmed implied-inactive candidates to canonical rows with no fabricated measured value, per-row detection-limit comparator/value/units/relation tokens, library/version/membership/assay provenance and unchanged source DOI; verify evidence-type aggregation never pools them with direct-measurement inactives.

## 6. Coordinator-only publication and recovery

- [ ] 6.1 Implement the write coordinator that revalidates all source, engine, structure, target/chemistry, review, citation and retraction fingerprints immediately before writing and serializes accepted canonical rows in `Ledger.atomic()`; verify all-or-nothing rejection and unreviewed/direct-worker/negative-gate publication spies cause no ledger change.
- [ ] 6.2 Add durable prepared/ledger-committed/writer-completed/verified/phase-committed publication journals containing expected row digests/counts and decision IDs; inject crashes before and after atomic commit and verify exact committed evidence can reconcile, partial/unexplained rows fail closed, and resume emits no duplicate write.
- [ ] 6.3 Implement full-history stable-candidate publication lookup and manifest/write-lineage records; verify exact replay returns original IDs, current conflicting rows halt, superseded history is not resurrected, and every accepted row records engine/version/revision, human decision, source, verification and retraction-check provenance without claiming a calibrated confidence score.

## 7. Registry, CLI and honest service behavior

- [ ] 7.1 Register and statically bind the literature acquisition adapter in `config/tools.yml` with schema/version/phase/egress declarations and manifest tracing; verify invalid declarations fail before execution, failed/zero-row children remain auditable, prohibited payloads stay out of traces, and the canonical DAG does not select literature without an explicit literature run.
- [ ] 7.2 Add the `fetch`, `extract`, `queue`, `review`, `publish` and `status` CLI operations with safe JSON/status summaries; verify unsupported patents/arXiv/bioRxiv, unavailable skills/models/connectors and offline cache misses are not reported as empty evidence or successful publication.
- [ ] 7.3 Add narrow marked-online smoke tests for Europe PMC metadata/retraction and exact public chemical cross-reference responses; verify the tests validate response vocabulary and provenance rather than fixed evidence counts and are fully deselected by the offline suite.

## 8. Documentation and acceptance

- [ ] 8.1 Add curator/operator documentation covering external pinned-engine setup, five-paper budget, local queue/decision files, retrieved-only citations, retraction limits, structure disagreement, library-implied inactives, licences, confidentiality, unavailable states and unsupported patents; verify command examples have CLI parser coverage and no example implies that fixture engines produced real scientific evidence.
- [ ] 8.2 Add end-to-end offline public-fixture workflows for approved publication, human rejection, changed-output re-review, OCSR disagreement, retraction outage, sixth-paper deferral and replay after interruption; verify identical reruns preserve stable logical manifests, row content and queue decisions.
- [ ] 8.3 Run `openspec validate add-literature-evidence-mining --strict --no-interactive`, `openspec validate --all --strict --no-interactive`, `git diff --check`, and `uv run pytest -q -m "not online"`; verify all pass and report exact counts/results.
- [ ] 8.4 Replay both the legacy and canonical orchestrated eight-hit workflows against unchanged committed inputs with and without the literature package registered but without literature scope; verify CSV/dossier bytes, tiers, ranks, cited evidence, ablations and scientific row content are unchanged, and no unavailable literature service is recorded as completed empty.
