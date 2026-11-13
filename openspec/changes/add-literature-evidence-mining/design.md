## Context

See `proposal.md` — Why. The ledger has a fixed canonical row schema whose free-form audit carrier is `infra_note`; it already supports DOI provenance, direct measurements, library-implied inactives, target flags, confidence values and atomic batch append. Target-seed resolution handles accessions, genes and protein names but deliberately does not guess a bromodomain. Chemistry registration provides the standardization boundary. The orchestration registry provides statically resolved candidate-only acquisition tools, while only coordinators receive write-capable ledgers.

The default assessor has a deliberately fixed evidence universe and byte-sensitive eight-hit artifacts. It cannot simply start reading DOI rows. The literature workflow therefore needs its own explicit run and queue lifecycle, with only future, separately specified assessor work able to consume human-confirmed literature as primary evidence.

The requested `literature-review`, `mcp-pubmed`, `mcp-literature`, `mcp-biorxiv` and `pdf-explore` skills were invoked on 2026-11-13 and are unavailable; MCP discovery returned no resources or templates. BioMiner's retrieved upstream README describes local open-weight model and OCSR components, version 1.0.0, MIT code licensing, a command-line PDF example and substantial GPU/model requirements. MARCUS's retrieved README describes DECIMER, MolNexTR and MolScribe OCSR services and human review. Neither engine nor its model weights is installed as a project dependency. No patent-chemistry connector is available.

## Goals / Non-Goals

**Goals:**

- Keep extraction behind a pinned external-engine contract and turn its output into deterministic, source-located typed candidates.
- Make structure verification, exact target attribution, retrieved-source/retraction checks and human approval independent mandatory gates.
- Make queue admission, approval, publication and replay durable under interruption.
- Support both cached/offline verification and explicitly authorized public-network acquisition without confidential egress.
- Register the acquisition capability declaratively while leaving the canonical orchestrated triage and legacy entry points unchanged.

**Non-Goals:**

- No model training, model-weight download, extraction heuristics, LLM prompts implemented as a replacement extractor, patent Markush handling or automatic citation writing.
- No web service, graphical review application, general-purpose reference manager or whole-corpus crawler.
- No automatic literature-based tier promotion, source-hierarchy conflict winner, cross-assay supersession or change to the canonical eight-hit report.
- No claim that a database cross-reference proves biological interpretation, that two agreeing OCSR engines guarantee correctness, or that one retraction query proves permanent non-retraction.
- No implicit support for every publisher, preprint server or local PDF. Unsupported sources and parsers remain visible states.

## Decisions

### 1. Use an explicit literature workflow beside the canonical DAG

Add a `bromodomain_triage.literature` package and a `bromodomain-triage-literature` command with `fetch`, `extract`, `queue`, `review`, `publish` and `status` operations. Its small supervisor resolves a new `literature-acquisition` tool through the existing static `ToolRegistry`, so the tool's adapter/version/input/output/egress declarations are checked and traced. The adapter returns a literature-specific candidate batch and has no ledger, chemistry-registry writer or canonical artifact path.

The literature workflow is not inserted into the canonical eight-hit DAG. A `LiteratureRunSpec` names source IDs, immutable input manifests, review budget, engine configuration, source allowlists and egress authorization. Its run root is `.work/literature/<run-id>/`, with source snapshots, engine outputs, review queue, decisions, traces and publication journals. Public committed fixtures are limited to tiny synthetic service/engine payloads under tests; local paper content and model outputs remain ignored.

The literature coordinator is a separate write-phase consumer of approved queue items. It reuses `TargetSeed.resolve`, existing attribution/flag helpers, `CompoundRegistry`, `Ledger.atomic`, canonical ledger validation and structured orchestration-style traces. This does not modify any existing capability requirement: the new capability imposes stronger gates before calling those APIs.

**Alternative:** Adding literature as another default acquisition worker would make the assessor wait on an asynchronous human queue and risk changing report inputs. A standalone but registry-mediated workflow makes the additional scope explicit and preserves replay behavior.

### 2. Bind source content, metadata and retraction evidence before extraction

Use immutable `SourceDocument`, `RetrievalRecord`, `CitationRecord` and `RetractionCheck` documents. `SourceDocument` requires a normalized DOI for ledger-eligible publications, exact title/container metadata as retrieved, source URI, retrieval timestamp, content SHA-256, byte count, media type, version identifier where supplied, and licence/terms provenance. PMID/PMCID and other identifiers remain cross-references rather than silently replacing a DOI.

The first direct public adapter covers Europe PMC metadata and open-access full-text XML because no PubMed MCP exists. When the retrieved full-text links declare an openly available PDF and its terms permit local model processing, the adapter may admit that exact PDF instead; the source manifest records media type and engine-compatible content form. BioMiner PDF acquisition rejects XML-only sources as unsupported rather than converting them with a new parser. A local full-text XML/PDF adapter may process a lawfully supplied file only after matching retrieved metadata and an explicit local-content licence/terms declaration are recorded. PDF bytes are passed only to a local validated engine; this change does not add a bespoke PDF text extractor. Abstract-only, unmatched local PDF, paywalled retrieval and unsupported arXiv/bioRxiv/patent requests end in explicit supported-source states.

The Europe PMC adapter also captures explicit retraction publication types and retraction links available in the retrieved record. Its result vocabulary is `no_retraction_flag_found`, `retracted`, `withdrawn` and `check_unavailable`; malformed responses and unknown vocabulary are not converted to success. The check is bound to the publication identifier and source-content version and includes endpoint and retrieval time. Publication requires a completed check whose publication/content fingerprint matches. Live acquisition performs a new check; an explicitly offline replay may reuse its run's cached check while retaining the original check time and never claiming renewed status.

Citations are rendered mechanically from `CitationRecord`; extraction output can propose identifiers but cannot create one. A source-location reference points to XML section/paragraph/table coordinates or PDF page/figure/table/region supplied by the engine, plus a short source excerpt stored only where terms permit. No prose citation generated by an engine is trusted.

**Alternative:** Searching arbitrary web pages and accepting model-supplied DOI strings would broaden coverage but cannot meet the retrieved-source and retraction gates with the connectors available here.

### 3. Validate a pinned local engine and adapt, never replace, its output

`EngineManifest` requires distribution (`BioMiner` or a named MARCUS-compatible OCSR engine), semantic version where the distribution supplies one, full immutable source revision, repository/source URL, MIT code-licence identifier, executable entry point, invocation schema, expected output schema and configuration digest. No engine is downloaded at test time. The operator supplies a separate checkout/environment and its manifest; the adapter verifies the actual revision and version handshake before processing any paper.

The BioMiner adapter invokes its pinned PDF inference command with an argument vector (never a shell string), per-run isolated output directory, timeout and bounded output size. Its tabular result adapter validates every protein/ligand/measurement/SMILES field and associates output with the exact input hash and engine-run manifest. OCSR ensemble adapters similarly return depiction-region identity, SMILES and engine/versioned raw result. Parsing and schema validation are delegation boundaries, not a new extraction algorithm. A fixture engine used by tests is always marked as a test double and cannot satisfy a production manifest.

Every `ExtractionCandidate` has a stable content key over normalized but non-standardized extracted fields, publication/content identity, source locations, engine identity/version/revision and raw-output digest. Chemistry standardization occurs later and does not overwrite the raw extracted fields. Engine disagreement and unavailable states are never collapsed to zero rows.

**Alternative:** Calling a hosted LLM or implementing table regexes would be easier to deploy, but would violate egress and the requirement to use the validated external engine. Vendoring BioMiner and model weights would make CI huge without improving the adapter boundary; the immutable external checkout manifest is the reproducible dependency record.

### 4. Make structure verification a separate typed gate

`StructureVerification` binds candidate structure, raw SMILES/depiction digest, standardized-parent SMILES/InChIKey, chemistry-curation record, verification method and verification provenance. Standardization happens once before verification; no downstream component silently restandardizes a different string.

For database verification, exact full standardized-parent InChIKey is the only positive match. PubChem and ChEMBL clients have fixed host allowlists, paced requests, timeouts and cached request/response hashes. Their returned database identifiers, standardized identity and retrieval provenance are recorded. Empty, ambiguous, name-only, substructure, similarity or parse-failed responses are not verification. A cached negative is not proof of inactivity, retains its retrieval time and cannot later be upgraded to verification without a matching positive record.

For OCSR verification, the primary and secondary engines must be independent distributions/revisions and receive the identical depiction region. Compare canonical standardized identity. Any disagreement yields `ocsr_disagreement` and dominates a simultaneous database match, as required by the OCSR-disagreement scenario. A corrected depiction/candidate is a new content key requiring fresh verification and review.

No structure candidate reaches chemistry-registry publication or the ledger before this gate. The human decision can reject a formally verified structure but cannot waive missing or contradictory verification.

**Alternative:** Accepting curator eyeballed agreement would put unverified structure into the canonical chemistry registry. The queue can show the depiction and both outputs, but publication still requires one of the two objective verification paths.

### 5. Derive exact target/assay candidates without guessing measurements

Resolve the extracted protein mention with the curated seed, requiring organism/disambiguating context whenever several accessions match. Reuse existing domain attribution and construct/flag checks. An exact named domain must match the curated domain architecture; a protein-level measurement on a multi-domain protein may fan out only with the established `domain_attribution_unverified` flag and confidence cap. Unresolved or contradictory attribution remains in review.

The candidate preserves the source's assay prose, observable type, relation, numeric value and original units. Human review binds an outcome and its source-stated threshold/comparator. The writer does not infer an active/inactive call from a selected universal potency threshold and does not convert unlike observables to pActivity in this change. Existing ledger validation therefore permits a value-bearing `inconclusive` direct measurement without a made-up threshold, while definitive calls must carry their actual source threshold. Reported relation and original units remain audit tokens even if a future normalization capability is added.

**Alternative:** Reusing the database miner's pActivity call rule would impose an unrelated threshold and can invert bounded relations. Keeping source measurements in their reported observable is narrower and scientifically safer.

### 6. Use an append-only queue with hash-bound human decisions

Implement queue events and decisions as schema-versioned canonical JSON/JSONL documents, atomic same-directory writes, an interprocess queue lock around admission/decision append and monotonic fold validation. `PaperAdmission`, `CandidatePresented`, `CandidateCorrected`, `ReviewDecision`, `VerificationRecorded`, `CitationChecked` and `PublicationRecorded` are distinct event types. Events have deterministic logical IDs over run/paper/candidate/content/decision hashes; timestamps and local row IDs are not logical identity.

A `ReviewDecision` is `approved`, `rejected` or `needs_correction`. Approval contains curator identity, timestamp, rationale and a fingerprint over all source, extraction, target, assay/outcome/threshold, structure-verification and retraction-check fields, plus individual confirmation flags for those checks. A local curator ID is an audit assertion, not a claim of cryptographic authentication. Approval applies to exactly one candidate content key and verification/citation fingerprints. A second conflicting decision for the same content fails for inspection; replaying byte-equivalent logical decisions succeeds without duplication.

The coordinator recomputes every fingerprint when publishing. Mutating a stored candidate, verification record, source snapshot or decision is a validation error, not a new authorization. A corrected candidate supersedes only queue state, never ledger history, and must be reviewed again.

`confidence_value` is null while a candidate is unreviewed. Approved literature rows carry `literature_human_confirmed`, decision ID, engine/version/revision, source hash, verification and retraction-check tokens in `infra_note`, and a confidence reason stating that extraction was human-confirmed rather than a calibrated probability. This capability does not define a numerical extraction-confidence score or add such rows to the assessor.

**Alternative:** A mutable `approved=true` column is simpler but loses exactly which source/output was reviewed and allows edits after approval. Hash-bound append-only decisions make replay and audit enforceable.

### 7. Enforce the five-paper default at admission

The shared queue computes ISO year/week from the admission timestamp and counts distinct normalized publication identities already admitted in that week. The default limit is 5 across the literature workflow, not five per worker or per curator. Run creation sorts requested paper identities deterministically; admission is serialized with budget accounting. Replaying an existing admission is idempotent. Selecting a sixth identity records `review_budget_exceeded` before engine invocation and performs no extraction request.

A non-default limit, including zero to disable admission, must be present in a versioned `ReviewBudget` referenced by `LiteratureRunSpec`; workers cannot override it. Later weeks may admit deferred papers without changing queue history. Throughput is therefore controlled by review capacity rather than pretending engine speed is the limiting factor.

**Alternative:** Limiting only the number of queue rows would allow a single large paper to evade the paper budget or many papers to be extracted before review. Paper-level pre-extraction admission follows the five-papers-per-week planning decision directly.

### 8. Isolate network and confidential inputs by construction

`allow_external_egress` defaults to false on every source, engine and cross-reference adapter. Network operations require an explicit run declaration and exact public HTTPS host allowlists; the declarative registry separately records each adapter's egress capability. Offline operation can reuse immutable admitted public source and verification payloads, with their retrieval provenance intact, but cannot claim freshness beyond the recorded times.

Before the first call, the coordinator recursively classifies the entire requested source batch and all derived lookup keys. Confidential documents, unpublished structures/connectivity, secrets and unknown payload classifications refuse the whole affected batch; there is no per-record fallback to another public service. Public paper metadata and public extracted structures may use declared services only under the explicit run authorization. Local engine invocation is distinct from external transport, and any engine endpoint configured on a network host is refused unless its egress declaration and authorization are present.

Transport adapters use argument vectors or fixed URL construction without arbitrary shell evaluation, bounded response sizes, timeouts and capture of safe request/response hashes. Traces and error messages redact URLs or fields containing prohibited payloads. Unavailable service and refused egress are terminal typed outcomes, never `completed_empty`.

**Alternative:** Sending only standardized public parents might appear to reduce exposure, but connectivity itself is confidential under the project convention. Whole-batch preflight refusal avoids leaking some records before a later record fails validation.

### 9. Model library-minus-hits as a reviewed inference, not an extraction shortcut

A `ScreenedLibraryManifest` identifies supplier/library and version, source publication and library evidence, complete member list digest, retrieval/licence terms and standardized member structure records. An `ImpliedInactiveRequest` additionally binds one assay, detection-limit value/relation/comparator/units, screened member scope and the complete reviewed reported-hit set. Any unnamed in-house library, partial member list, unresolved structure or incomplete hit accounting returns a typed refusal with zero candidates.

The deterministic set-difference operation creates review-only `library_implied_inactive` candidates; it is not presented as engine extraction or direct inactivity measurement. Human review covers member identity, inclusion in the screen, reported-hit exclusion and the assay detection limit. Published rows have `outcome=inactive`, no fabricated measured value, and detection-limit `threshold_value`/`threshold_comparator`; because the canonical schema has no standalone threshold-units field, `infra_note` carries mandatory `detection_limit_units`, `detection_limit_relation`, library/version, membership and source-assay tokens. Existing evidence-type-bucketed aggregation remains the only inactive-count API.

**Alternative:** Emitting all unreported database compounds as inactive would be false because library membership and actual screening coverage are unknown. The complete manifest and per-row detection limit make the limited inference explicit.

### 10. Journal coordinator publication and revalidate every gate at write time

`ReviewApproved` alone does not write. The coordinator reloads the current candidate and its source, engine, verification, target/chemistry, citation, retraction and human-decision records and rejects any missing, stale or contradictory fingerprint. Workers never receive this coordinator interface.

Before writing, create a durable journal containing batch key, candidate keys, expected standardized compound identities, expected canonical row-content digests and count, decision IDs and `prepared` state. Curate chemistry idempotently and record exact compound identities plus `curation_writer_completed`; a registry-only crash remains uncommitted at run level and resumes only when those exact identities reconcile. Write accepted canonical rows inside one `Ledger.atomic()` group. Record allocated row IDs and a `writer_completed` marker only after the whole group returns, then verify registry, rows and artifacts and mark `phase_committed`. A crash with an authenticated ledger commit but no writer marker is reconciled by the exact journal digests/count and stable candidate IDs; unexplained or partial evidence fails closed and never advances.

The writer queries full ledger history for its stable literature candidate key. Exact replay returns the previously assigned IDs without another append. Any existing current conflicting row or a superseded historical assertion halts for curator/conflict handling rather than silently resurrecting or superseding it. Approved correction behavior is a future explicit ledger supersession decision, not implicit re-extraction.

Run manifests contain source/engine versions, licences, input/output hashes, review-budget use, all children including failed/zero-row outcomes, decisions and write lineage, but no prohibited raw confidential content or secrets. The default canonical `bromodomain-triage-orchestrate` and legacy triage CLI do not select the literature tool. Acceptance compares their CSV/dossier and stable logical outputs against the unchanged baseline and tests that absent literature inputs leave configuration fingerprints/results compatible.

## Risks / Trade-offs

- [External engine setup is substantial and the current host has no GPU/model bundle] → Ship and test the validated adapter plus honest `unavailable` state; do not fabricate production extraction or make model weights an offline dependency.
- [Europe PMC and chemical services can change or be unreachable] → Version response validation, immutable cached public payloads, paced online tests and `check_unavailable`; never reinterpret failures as complete empty.
- [Open-access text and figure rights differ from code licences] → Track content terms separately, keep local full text out of version control, limit excerpt storage and do not redistribute engine inputs.
- [BioMiner output may omit page/region coordinates needed for audit] → Reject incomplete source locations for ledger eligibility and retain review-only candidates; do not invent locations.
- [Protein names may be ambiguous and papers may use tandem constructs] → Reuse curated seed and attribution flags/caps; no sequence or domain guessing.
- [Database identity can verify the wrong biological association] → Structure verification and biological/source interpretation are separate human gates.
- [Two OCSR engines can agree on the same wrong answer] → Record the method limitation and require human review; agreement is a minimum verification condition, not a correctness guarantee.
- [Default five-paper budget limits recall] → Intentional trade-off under delegated planning judgement; explicit versioned configuration is required to alter it, with no automatic escalation.
- [Library membership and detection-limit provenance may be incomplete] → Refuse the inference rather than turning incomplete lists into inactives.
- [Queue and SQLite commits are not a distributed transaction] → Journaled expected rows, atomic ledger writes, writer-completion authentication and fail-closed reconciliation; append-only evidence is never rolled back.
- [Offline fixtures could create false confidence in production extraction] → Label test doubles, verify production manifest/revision handshakes and leave live validation online-only.
- [Standalone workflow adds a second runner] → Share typed registry, trace, curation and ledger contracts and make canonical replay an explicit non-interference acceptance gate.

## Migration Plan

1. Add versioned source/engine/queue schemas, admission and immutable local manifests; validate offline fixtures without installing an engine.
2. Add Europe PMC/retraction and chemical-verification adapters with cached payloads and online-only tests; add engine revision validation and test-double invocation tests.
3. Add target/assay adaptation, structure verification, bounded review queue and human-decision evaluation; no ledger writer is registered yet.
4. Add conditional library-implied-inactive candidate generation and its complete-manifest tests, including the unnamed-library scenario.
5. Add coordinator-only publication, crash replay, full-history idempotency, declarative tool registration and CLI documentation.
6. Run strict OpenSpec validation and the entire offline suite, then compare canonical legacy and orchestrated eight-hit artifacts byte-for-byte and verify no live confidential transport. Optional public online tests are reported separately, never required for offline success.
7. Roll back by omitting literature runs and selecting the unchanged legacy/canonical entry points. Existing queued candidates remain local review data; already approved ledger rows remain immutable history and cannot be deleted by rollback.
