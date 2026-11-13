# Offline agent orchestration

The additive orchestration entry point coordinates the existing acquisition, curation/write,
inference and assessment capabilities. It does not replace the legacy `run_triage_report` API and
does not change evidence tiers, ranking, analogue selection, recurrence semantics or report cells.
The canonical command uses only committed validated inputs; it does not contact a source service or
export traces.

## Command

Create a run with an explicit stable identity:

```bash
uv run bromodomain-triage-orchestrate \
  --run-id canonical-local-1 \
  --workers 1 \
  --requery-cap 2 \
  --inference-rerun-cap 2 \
  --conflict-policy manual_review_with_corrections.v1
```

The worker limit must be 1–4. Both global iteration caps must be non-negative integers; initial
acquisition and initial inference consume neither cap. The alternative conflict policy is
`manual_review_only.v1`, which also requires an authorised curator decision for a correction.
`--allow-external-egress` records the explicit authorization needed by a nonpublic **live** adapter;
it does not authorize implicitly and does not cause the canonical cached run to invoke transport.

The default run root is `.work/orchestration/<run-id>/`. Override its parent with `--store-root`.
Final deliverables default to `<run-root>/outputs/hit_triage_report.csv` and
`<run-root>/outputs/hit_triage_dossier.md`; `--csv` and `--dossier` select different destinations.
The command prints a JSON summary containing the terminal status, logical fingerprint, final
snapshot ID and local audit/output paths. A completed run exits zero; a returned non-completed
status exits 2. Validation and execution errors are nonzero and must not be interpreted as a
completed assessment.

### Curated domain groups

By default the canonical map is explicitly unmapped, so no support-gap request can be invented from
a similarity or homology distance. A versioned map can instead be supplied as strict typed JSON:

```bash
uv run bromodomain-triage-orchestrate \
  --run-id canonical-with-groups \
  --domain-group-map config/domain_groups.json
```

The document has `schema_version`, `version`, `groups` (group name to exact target-domain IDs) and
`curation_ref` fields, for example:

```json
{
  "schema_version": 1,
  "version": "curated-site-groups-v1",
  "groups": {
    "group-A": ["O15164:899-1006"]
  },
  "curation_ref": "curated:local-review-2026-11-12"
}
```

Every assigned target must occur in at most one curated group; unmapped targets fail closed and
cannot route feedback. The canonical cached runner does not
fabricate live request drivers: a nonempty grouped map therefore fails closed if feedback would
require them. Programmatic runs use `plan_targeted_requeries` and `FeedbackController` with declared
source/group scopes. Their egress guard checks the complete batch before the first client call.
Whole-acquisition merge APIs retain unaffected shards and citations during any targeted refresh.

Cached absence alone is never an empty-result proof. A PDB `completed_empty` result requires source
records for the explicitly scoped curated group that yield no ledger-eligible rows. A cached
bioactivity empty proof additionally requires complete manifest coverage for every scoped accession
and no truncated or failed assays for that scope. Missing scoped records, omitted manifest entries,
incomplete assay censuses and unproven caches remain `cached_without_coverage_proof`; they cannot
trigger curated support-gap feedback.

### Resume and incomplete runs

Resume with the same run ID and identical immutable configuration, including worker count, caps,
policy, group map, egress setting and committed input content:

```bash
uv run bromodomain-triage-orchestrate \
  --run-id canonical-local-1 \
  --workers 1 \
  --requery-cap 2 \
  --inference-rerun-cap 2 \
  --conflict-policy manual_review_with_corrections.v1 \
  --resume
```

A manifest is created as `pending` before tool execution and atomically updated throughout the run.
`resumable`/`incomplete` means a durable boundary or cross-store publication still needs validated
reconciliation; it never means assessment completed. An artifact failure after a ledger commit
preserves that ledger history and leaves the affected phase uncommitted. Resume verifies run and
parent lineage, tool registry, immutable inputs, full ledger state, write IDs/content keys, artifact
hashes, counters, conflict decisions and durable trace position before continuing. A valid later
worker/artifact/trace suffix is monotonic progress; a changed checkpoint prefix is refused.
Completed appends and issued requests are deduplicated, and consumed cap counters are retained.
`failed` children remain visible and block assessment. `cap_reached` is terminal and records the
independent exhausted counter and safe attempted operation; assessment is not started.

Recovery distinguishes completed work from an uncertain operation. A missing checkpoint or a gap
between the checkpoint, terminal trace, manifest child, staging directory and publication journal
does not by itself authorize repetition. The runner reconstructs a successful child only from the
exact input fingerprint, validated staged bytes and matching output fingerprint. It retries only a
missing or failed sibling; nonempty homology citation rows are rebuilt from the validated private
request ledger before their fingerprint is accepted. Unsupported state, unexplained disk changes
and snapshot mismatches fail closed.

A crash after a ledger append but before journal advancement can remain in `prepared`. Recovery
accepts only the exact writer-owned new-row and supersession-link suffix whose removal reproduces
the journaled pre-append full-history digest, and only after the durable `writer_completed` marker
proves that the writer returned. It authenticates the rows already present instead of calling the
legacy writer or appending them again. An unchanged prepared ledger permits a retry under the
original journal-bound writer/run identity; a changed ledger without the completion marker is
refused. Bioactivity supersessions and their batch append share one SQLite transaction, so a crash
or HALT after an individual supersession cannot retain a partial rules-bump result. Any unrelated
insert, change or other drift is refused. Ordinarily an existing snapshot requires an exactly
matching current-ledger digest. The single permitted suffix is an exact homology publication bound
to that snapshot, its source rows, full before/after digests and authenticated publication journal;
without that complete authentication the same ledger suffix is stale.

Artifact journals bind the snapshot ID, destination directory and filenames as well as content
hashes. Atomic directory publication can therefore leave `artifacts_pending` or `verified` state on
a real resume path. Files in those states remain outside the manifest until coordinator phase
commit, even though they already exist under `published/`; resume authenticates and promotes them
without repeating inference or ledger writes. Committed phase journals also authenticate artifact
suffixes that reached disk after the last checkpoint. Resume checks both directions: every on-disk
suffix has a committed journal hash, and every journal-committed file still exists with that hash.
Final assessment publication uses the same journal discipline with an unchanged-ledger fingerprint.

A completed resume is a verification-only path. Before copying caller-facing outputs it validates
the manifest inference snapshot ID against the actual latest-pass inference sidecar and its database,
then validates the recorded final snapshot and current ledger, assessor parent/child lineage,
registered manifest writes, staged and published artifact hashes, and an exact match with freshly
recomputed offline evaluation. A crash while copying CSV or dossier outputs therefore replays the
verified staged bytes without running the assessor again; altered evaluation, missing artifacts,
unexplained ledger drift, another valid snapshot substituted for the inference snapshot, or a result
from another final snapshot cannot be rebound as a successful resume.

Targeted re-query counters are reserved before the driver starts. Once a transport outcome may be
uncertain, resume never invokes that driver again; only a known unissued or safely retryable state
can continue. Public egress audit records contain only scope hashes/counts and an `egress_mode`
classification, never credentials or confidential query material. Exact-key disagreements found in
production acquisition remain visible until an authorised curator decision is submitted through the
supervised curation coordinator. Its context is checked explicitly, and the consolidated winner and
all supersession links are journaled before resumed inference.

Use these local files for diagnosis:

- `manifest.json` — redacted run specification, all child outcomes, writes, coverage, conflicts,
  artifacts, caps and final/incomplete status;
- `events.jsonl` — deterministic parent/child/phase/attempt traces, including refused and zero-row
  calls;
- `checkpoint.json` — last validated phase boundary;
- `evaluation.json` — offline ordering, snapshot, cap and manifest-coverage evaluation;
- `private_state.json`, private databases and worker staging — exact local resume material only.

Run roots beneath `.work` are ignored. Public manifests/artifacts reject confidential structures,
raw query/response payloads and secret-bearing keys recursively. `private_state.json` can contain
exact target sequences needed for local resume and is not a publishable artifact.

## Python API

The CLI is only a wrapper around the public canonical API:

```python
from bromodomain_triage.orchestration.runner import (
    CanonicalInputPaths,
    make_canonical_spec,
    run_orchestrated,
)

paths = CanonicalInputPaths()  # replace fields to pin another committed input set
spec = make_canonical_spec(
    paths,
    worker_cap=4,
    requery_cap=0,
    inference_rerun_cap=1,
    conflict_policy="manual_review_with_corrections.v1",
    allow_external_egress=False,
    run_id="canonical-api-4",
)
result = run_orchestrated(
    spec,
    paths,
    store_root=".work/orchestration",
    csv_path=".work/canonical-api-4/report.csv",
    dossier_path=".work/canonical-api-4/dossier.md",
)

# After an interrupted run, reconstruct the IDENTICAL spec and paths, then:
resumed = run_orchestrated(
    spec,
    paths,
    store_root=".work/orchestration",
    csv_path=".work/canonical-api-4/report.csv",
    dossier_path=".work/canonical-api-4/dossier.md",
    resume=True,
)
```

Use a different run ID for a fresh worker-count comparison. Scientific outputs and logical
fingerprints exclude physical scheduling and environment-local ledger UUIDs.

## Service boundaries and checks

No MCP or host SDK invocation, LangFuse SDK/service, external trace exporter, online fake or graph
workflow runtime is configured or required. Local JSONL traces follow the future export boundary,
but are never represented as submitted telemetry. The explicit linear phase DAG plus bounded loop
controllers is sufficient here; **maize is intentionally unnecessary**. Only the existing runtime
dependencies are used.

Run focused and offline verification from the repository root:

```bash
uv run pytest -q tests/test_orchestration_*.py tests/test_structures_pipeline.py
uv run pytest -q -m "not online"
```

Tests that genuinely contact external services must remain marked `@pytest.mark.online` and are
excluded from the offline check.
