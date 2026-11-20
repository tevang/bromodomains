# Explicit literature acquisition and curator operations

Literature acquisition is an optional workflow beside the canonical triage DAG. Running
`bromodomain-triage-orchestrate` or the legacy report without an explicit literature scope does not
fetch papers, invoke an extraction engine, or add literature to the assessor source universe.
Literature rows require source, structure, target/assay, citation, retraction, and human-review
gates, followed by coordinator-only publication.

The command examples below are **syntax examples with placeholders**, not scientific workflows or
proof that evidence exists. A fresh cache and a missing external engine correctly return nonzero
`unavailable` statuses. Test executables under `tests/` are synthetic adapter fixtures and must
never be used as production engines or cited as real extraction results.

## Install and validate the external engine

BioMiner and MARCUS-compatible OCSR engines, their environments, model weights, and any GPU
requirements are installed separately. This project does not download a model, train an extractor,
convert XML to PDF, or provide a bespoke extraction fallback. Use a lawfully obtained,
MIT-licensed engine checkout and pin its exact version and immutable source revision.

The JSON supplied to `extract --engine-manifest` has these fields (replace every placeholder with
the validated installation's actual values):

```json
{
  "schema_version": 1,
  "distribution": "BioMiner",
  "engine_kind": "biominer",
  "engine_version": "<semantic-version>",
  "source_revision": "<full-40-to-64-character-lowercase-hex-revision>",
  "repository_url": "https://github.com/jiaxianyan/BioMiner",
  "code_license": "MIT",
  "install_root": "/absolute/path/to/separate/install-root",
  "entry_point": "<install-root-relative-validated-entry-point>",
  "invocation_schema": "biominer.pdf-arguments.v1",
  "output_schema": "biominer.tabular-candidates.v1",
  "configuration_sha256": "<lowercase-sha256-of-engine-configuration>"
}
```

The entry point must implement the installation's literal version/revision/schema handshake and the
pinned argument-vector PDF invocation. `validate_external_engine` runs
`--literature-engine-handshake` before paper processing and compares the receipt to the manifest. A
missing install, executable failure, version/revision drift, non-MIT or unknown code licence,
network endpoint without its separate egress contract, malformed output, or test-double manifest
is `unavailable` or `failed`; none is a zero-paper or zero-candidate finding. Do not point a
production manifest at `tests/literature_helpers.py` or another fixture executable.

BioMiner acquisition accepts only the exact admitted PDF bytes whose hashes are in the run manifest.
XML-only input is explicitly refused rather than silently parsed or converted. Independent OCSR
verification uses a named MARCUS-compatible manifest and separately installed second engine; the
two readings must identify the same source depiction region and have independent distributions,
revisions, and manifest identities.

## Retrieve and preserve the exact source

Offline `fetch` reads only a content-addressed snapshot already admitted in this run. It requires
both the DOI and exact content digest. A missing cache entry is unavailable, not empty evidence.

```bash
uv run bromodomain-triage-literature fetch --run-id literature-local-1 --root .work/literature --doi 10.1234/replace-with-public-doi --content-sha256 0000000000000000000000000000000000000000000000000000000000000000
```

Live Europe PMC retrieval requires an explicit `--live`, retrieval timestamp, applicable article
licence, and processing terms. Only exact declared public HTTPS hosts are contacted. For a PDF,
select both PDF media type and content form:

```bash
uv run bromodomain-triage-literature fetch --run-id literature-local-1 --root .work/literature --doi 10.1234/replace-with-public-doi --live --retrieved-at 2026-11-13T12:00:00+00:00 --licence "record the article-specific licence" --terms "record lawful local-model processing terms" --media-type application/pdf --content-form pdf
```

The adapter retrieves bibliographic metadata and the full text, refuses abstract substitution, and
stores the exact admitted bytes under `sources/<content-sha256>/content.bin` with `source.json`.
Extraction and every candidate bind to that digest, byte count, version, and source-snapshot
fingerprint. A later publication version cannot cross-bind to the earlier snapshot.

The licensed-local Python adapter additionally requires separately retrieved matching metadata,
lawfully supplied full text, its licence/terms, and explicit local-processing authorization. Local
papers, model outputs, databases, queues, and `.work` run roots are local operational data, not
public fixtures to commit. Article/content licences and attribution terms are separate from the
engine's MIT code licence; source excerpts may be retained only when the terms permit them.

Patent chemistry is outside this capability. `--source-kind patent`, `arxiv`, and `biorxiv` return
`unsupported`; recognized arXiv/bioRxiv DOI scopes are also refused. No Markush structure, chemical
claim, successful retrieval, or empty-evidence conclusion is invented. The previously advertised
`literature-review`, `mcp-pubmed`, `mcp-literature`, `mcp-biorxiv`, and `pdf-explore` integrations
are not dependencies and must not be represented as available services.

## Extract after paper admission

```bash
uv run bromodomain-triage-literature extract --run-id literature-local-1 --root .work/literature --doi 10.1234/replace-with-public-doi --content-sha256 0000000000000000000000000000000000000000000000000000000000000000 --engine-manifest /absolute/path/to/biominer-manifest.json --at 2026-11-13T12:00:00+00:00
```

Admission happens before the source read, engine-manifest read, handshake, or engine invocation.
The default budget is **five distinct DOI-normalized papers per ISO week across the shared queue**,
not five per worker or curator. Repeated papers are idempotent. Deterministically ordered papers
above the budget receive durable `review_budget_exceeded`; they are not extracted and are not shown
as reviewed. A later ISO week may admit them without changing queue history.

A non-default budget, including zero, requires a versioned document passed via `--budget`:

```json
{
  "schema_version": 1,
  "version": "review-budget.local-override.v1",
  "papers_per_iso_week": 3,
  "explicit_override": true
}
```

Candidates, raw engine-output hashes, and source locations stay in the private candidate batch.
Registered acquisition writes redacted trace and manifest records covering adapter/tool version,
status, and fingerprints. `completed_empty` is reserved for a valid completed engine run with no
candidates. `unavailable`, `failed`, `refused`, and deferred runs remain distinguishable from it.

## Maintain the local queue and review exact evidence

To admit DOIs explicitly, or to present a previously acquired candidate batch only for admissions
that succeeded:

```bash
uv run bromodomain-triage-literature queue --run-id literature-local-1 --root .work/literature --present-batch .work/literature/literature-local-1/acquisitions/replace-with-batch-id/batch.json --at 2026-11-13T12:00:00+00:00
```

The run root contains:

- `queue.jsonl` and its lock — canonical, hash-chained admission, presentation, decision,
  verification/citation, and publication events; replay is validated and append-only;
- `sources/` — immutable source manifests and private exact content snapshots;
- `acquisitions/` — private candidate batches plus redacted traces/manifests;
- `evidence/structures/` and `evidence/retractions/` — content-addressed retrieved response bytes and
  their typed verification/retraction receipts, persisted with `RetrievedEvidenceStore`;
- curator-selected decision-item JSON files and `publication-journal.json` by default;
- `ledger.sqlite` and `compounds.sqlite` by default for this standalone literature run.

Do not edit queue history or an approval in place. `approved`, `rejected`, and
`needs_correction` are durable review decisions bound to the exact candidate, source content and
locations, target-resolution inputs, target/assay/outcome/threshold, engine identity/output,
standardized structure and verification, retrieved citation, and source-versioned retraction check.
Changed output has a new content key and invalidates the old approval.

The `review --item` document is assembled through the typed APIs from `candidate`, `source`,
`standardized`, `target_resolution`, `bindings`, `verification`, `citation`, and `retraction`
records. Build `target_resolution` with `TargetResolutionContext.for_candidate`, supplying the
actual generation inputs: the optional source-supported `organism`, an optional explicit curated
`target_domain_id` selection, and any typed source constructs. Its candidate key binds those inputs
to the extraction; its fingerprint is included in the human evidence hash. The optional domain ID
is an explicit selection input, not a value copied back from an output binding. Omitting an
organism for a shared multi-organism protein mention remains ambiguous and fail-closed; a wrong or
mismatched qualifier is not silently repaired. The admitted
source is first persisted with `SourceSnapshotStore.save`. For a database match, the exact cached or
retrieved PubChem/ChEMBL response is persisted with
`RetrievedEvidenceStore.save_structure_verification`; the retrieved Europe PMC retraction response
is likewise persisted with `save_retraction_check`. Independent-OCSR agreement instead retains and
revalidates both typed engine readings. Publication replays these local artifacts only: it never
refreshes a receipt or calls the network.

Both `review` and `publish` reconstruct deterministic standardization from `candidate.raw_smiles`,
recompute exact database verification or OCSR agreement, rebuild the citation from the admitted
source, and reproduce a successful retraction result from its persisted response. They also call
the canonical target resolver with the imported candidate and its typed resolution context, and
require every imported binding to equal the regenerated binding exactly: curated identity/sequence,
assay/outcome fields, attribution and construct flags, confidence cap, and fingerprint all match.
An imported binding cannot manufacture an unflagged result for protein-level, generic, or tandem
prose, select BD2 for BD1 prose, or launder full confidence by repeating its own output domain as
an alleged explicit selection. Any contradiction fails before review/publication writes; the
coordinator repeats this same validation as defence in depth. Other imported fields must likewise
equal their reconstructed records. A missing, forged, changed, or wrong-publication receipt fails
before review/publication writes. Negative and unavailable records remain reviewable but do not
become publication-eligible. The committed curated target seed is used by default; an operator
using an explicitly supplied curated seed passes the same `--target-seed` path to both operations.
Structure standardization, exact database/OCSR verification, curated target-domain and
source-faithful assay binding, retrieved citation construction, and the retraction lookup happen
before curator review; the CLI is not permission to type an unverified structure or target into
JSON. A protein name alone does not identify a bromodomain, a single resolvable BD ordinal selects
only that curated domain, tandem/domain ambiguity remains flagged and capped or review-only, and a
definitive outcome needs its actual source threshold.

```bash
uv run bromodomain-triage-literature review --run-id literature-local-1 --root .work/literature --item .work/literature/literature-local-1/pending-item.json --output .work/literature/literature-local-1/approved-item.json --decision approved --curator local-curator-id --rationale "Checked source, structure, target, assay, citation, and retraction records" --at 2026-11-13T12:00:00+00:00 --confirm-all
```

`--confirm-all` records the curator's assertion after individually checking all six checklist
fields; it does not perform those checks. Use `--decision rejected` or `needs_correction` without
it when appropriate. Rejection remains history and cannot be published.

Citations are rendered mechanically only from the exact retrieved `CitationRecord`; an engine cannot
propose a new bibliography. A successful retraction result is `no_retraction_flag_found`, tied to
the DOI, content digest, source version, endpoint, response hash, and check time. It is not a
permanent guarantee of non-retraction. Retraction/withdrawal, malformed or inconsistent responses,
unknown vocabulary, and `check_unavailable` all prevent primary-eligible publication. An offline
replay may use only its matching cached check and retains the original check time rather than
claiming a fresh live check.

Independent OCSR outputs can proceed only after canonical same-depiction agreement. Any
`ocsr_disagreement` remains review-only and blocks publication even if one individual output has an
exact PubChem/ChEMBL match. Agreement is a minimum gate, not a guarantee that both engines are
correct. Exact database identity likewise verifies structure only, never the biological
interpretation.

## Publish through the coordinator

```bash
uv run bromodomain-triage-literature publish --run-id literature-local-1 --root .work/literature --item .work/literature/literature-local-1/approved-item.json --started-at 2026-11-13T12:00:00+00:00
```

Only `LiteratureWriteCoordinator` receives write-capable chemistry and ledger stores. Acquisition
workers have no ledger writer. Immediately before writing, the coordinator reloads the durable queue
and revalidates every content fingerprint and gate. All accepted canonical rows in the batch append
inside one `Ledger.atomic()` transaction. No direct worker, unreviewed candidate, negative review,
stale approval, structure disagreement, ambiguous binding, or retraction outage can produce a
partial accepted batch.

Durable prepared/committed/writer-completed/verified/phase-committed journals bind expected stable
row keys, scientific row digests/counts, compound identities, and decision IDs. After interruption,
`publish` reconciles the exact journal and full ledger history. An authenticated exact committed
batch is reused without duplicate append; partial, unexplained, changed, or conflicting rows fail
closed. Stable-candidate replay returns the original row IDs and never resurrects superseded
history. `infra_note` carries engine/version/revision and review/source/verification/retraction
provenance for direct measurements, with no claim of calibrated extraction confidence.

Inspect sources, acquisition states, queue totals, and optionally the publication journal:

```bash
uv run bromodomain-triage-literature status --run-id literature-local-1 --root .work/literature --journal .work/literature/literature-local-1/publication-journal.json
```

Every operation emits one JSON status object and uses a nonzero exit for unsupported, refused,
unavailable, deferred, incomplete, or failed outcomes. Error summaries deliberately use safe reason
codes rather than echoing paper text, structures, URLs, or secret-bearing parser exceptions. Zero
`candidate_count` accompanying `unavailable` is not evidence that a paper contains no candidates.

## Screened-library-implied inactives

This separate reviewed inference is not BioMiner output and must never be labeled direct inactivity
measurement. `ScreenedLibraryManifest` requires supplier/library name and version, exact source,
complete immutable sorted membership, verified standardized member structures, screen inclusion,
licence/terms, and membership digest. `ImpliedInactiveRequest` additionally requires one exact
curated target/assay, complete human-reviewed reported-hit accounting, and a numeric detection limit
with comparator, units, and source relation. Generation and coordinator publication resolve the
domain ID and exact sequence against the curated target seed (pass its `TargetSeed` explicitly when
using a non-default curated seed); absent IDs and sequence mismatches are contract failures, never
free-form row fields.

Only `generate_implied_inactives`'s deterministic screened-minus-reviewed-hits set difference may
create `library_implied_inactive` candidates. Unnamed/partial libraries, unscreened members,
unresolved structures, unknown limits, out-of-library hits, and incomplete hit review each yield
zero inferred candidates with a distinct refusal reason. None means that the unreported compounds
were experimentally shown inactive.

Present each inferred candidate in the same durable queue and record an `ImpliedInactiveReview`
covering member identity, screen inclusion, reported-hit exclusion, and detection limit. Publish a
`LibraryPublicationItem` through `LiteratureWriteCoordinator`, not by appending the row mapper's
output directly. The coordinator applies the same durable-decision, atomicity, journal, and replay
gates as for direct measurements. Each accepted row has no measured value, retains the unchanged
source DOI, and carries per-row detection-limit value/comparator plus units/relation, library
version, membership, member, assay, and verification tokens in `infra_note`. Evidence aggregation
keeps `library_implied_inactive` separate from `direct_measurement`.

## Confidentiality, verification, and checks

External egress remains default-deny. Confidential documents, unpublished structures, derived
connectivity/InChIKeys, credentials, and unclassified payloads refuse the entire affected external
batch before the first request; a safe-payload-only alternative is not substituted. `--live` is not
authorization to send confidential material. Public cached verification failures remain unavailable
rather than being bypassed with name, fuzzy, substructure, similarity, nearest-analogue, or prose
matches.

Run the offline checks from the repository root:

```bash
uv run pytest -q -m "not online"
```

The narrow Europe PMC and exact PubChem/ChEMBL smoke tests are marked `online`, are fully excluded
above, and validate response vocabulary and provenance rather than fixed evidence counts:

```bash
uv run pytest -q -m online tests/test_literature_online.py
```

Online availability is not required for offline acceptance and never substitutes for curator review.
