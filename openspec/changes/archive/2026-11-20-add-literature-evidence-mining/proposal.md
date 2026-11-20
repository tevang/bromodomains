## Why

Publication-derived bioactivity could fill gaps left by the committed structure and bioactivity stores, but the selected extraction approach has a low reported biotriplet F1 (0.32 in the build brief). The workflow therefore needs a narrow, auditable acquisition and human-review boundary, not an autonomous literature miner that can introduce unverified structures, unsupported citations, or implied measurements into triage.

## What Changes

- Add a bounded public-literature intake that snapshots the exact retrieved metadata and source content used for extraction, records source/licensing and retrieval provenance, checks retraction or withdrawal status, and admits at most five distinct papers per ISO week into the default human-review budget.
- Integrate a separately installed, version-pinned BioMiner extraction engine, with MARCUS-compatible independent OCSR verification as an alternative structure-validation input. Extraction returns typed, candidate-only records carrying engine identity/version, raw-output hashes, source locations, and terminal acquisition status; unavailable engines and connectors remain explicit states.
- Cross-reference every extracted structure by exact standardized identity against PubChem or ChEMBL, or validate a depiction with a second independent OCSR engine. Disagreement, missing verification, ambiguous target attribution, and citation/retraction failures never reach the evidence ledger.
- Add durable, append-only review-queue and curator-decision artifacts. Human approval is bound to the exact candidate, retrieved source, verification evidence, and engine fingerprints; replay is idempotent and edits require a new review decision.
- Publish only structure-verified, source-checked, human-confirmed candidates through the coordinator, using the existing target/chemistry curation and canonical ledger APIs. Preserve engine/version, review, verification, and retraction-check provenance on every literature-derived row.
- Support `library_implied_inactive` candidates only for an explicitly identified and versioned screened library with complete membership and a recorded assay detection limit. Attach that limit to every implied row and never infer inactives from an unnamed library or incomplete hit accounting.
- Expose literature acquisition through the declarative orchestration registry without granting extraction workers ledger authority. The canonical offline/default triage remains unchanged: literature is an explicit additional acquisition scope, not a new default tiering source.
- Do not implement patent chemistry, a bespoke extraction model, automatic protein/domain guessing, or a web UI. Unsupported patent inputs and unavailable advertised skills/connectors are reported honestly.

## Capabilities

### New Capabilities

- `literature-evidence-mining`: Retrieved-source extraction, structure verification, bounded human review, citation/retraction integrity, conditional library-implied inactives, and coordinator-only ledger publication.

### Modified Capabilities

None. The new capability uses the existing ledger, curation, and orchestration contracts and does not change their scientific behavior or the established assessor source universe.

## Impact

- New `bromodomain_triage.literature` modules for typed source/engine manifests, retrieval and retraction adapters, structure verification, review-budget/queue state, human decisions, coordinator publication, and a CLI.
- Declarative literature acquisition entries and a narrow adapter alongside the existing orchestration tools; the default registry/run without literature inputs produces the same legacy artifacts.
- New review-queue fixtures and offline adapter/service-double tests, plus explicitly marked online tests for public metadata, retraction, and exact chemical cross-reference services. No large model weights, external engine checkout, or live service is required by offline CI.
- An optional separately installed MIT-licensed BioMiner/MARCUS engine identified by an immutable source commit/version manifest; no proprietary hosted-model endpoint or confidential-document egress is enabled by default.
- Documentation for curator workflow, review budget, public-document/licensing constraints, unavailable-service behavior, and the unchanged eight-hit triage replay.
