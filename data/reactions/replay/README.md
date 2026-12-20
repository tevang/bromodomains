# Reproduce the pinned synthesis collection

Download the full records and the replay inputs from the [dataset release](https://github.com/tevang/bromodomains/releases/tag/synthesis-reactions-2026-12-20). Verify the released publication from a repository checkout.

```bash
uv run --locked bromodomain-triage-reactions verify /path/to/records
```

The archive contains the frozen public ligand snapshot `047d068ef98c516b749127b6f0f11c409d4ed1dba19fce120f8c571e920d90e9`. Use that snapshot to reproduce the release. A new `freeze` run assigns deterministic identities in a fresh scratch ledger. The original snapshot used the historical ledger's row identities.

## Structured sources

[verified-source-inventory.json](verified-source-inventory.json) pins both original Lowe archives, both extracted members and the 94 ORD Parquet shards. Follow the source URLs and verify the included digests. Name the archives `lowe-applications.7z` and `lowe-grants.7z` and extract the original `.rsmi` members alongside them. Place the ORD shards at `ord-data/<member>` using the pinned Git LFS objects. [adapter-scan-report.json](adapter-scan-report.json) records the source census, and [source-retrieval-times.json](source-retrieval-times.json) lists the original receipt timestamps by member.

Use the maintained `bromodomain-triage-reactions scan` command to rebuild the product indexes against the archived snapshot. For matching source manifest identities, copy the inventory and populate each member's `retrieved_at` field from the published times. Use the same inventory copy for `scan` and `routes`. The current normalizer has a new implementation digest. For `routes`, pass `--normalizer src/bromodomain_triage/reactions/scan.py`, the archived census and documented links, and the original route bounds `--max-depth 3 --max-routes-per-match 4 --max-reported-depth 9`. Use a fresh output directory for each run.

[normalize_corpora.py](normalize_corpora.py) preserves the historical implementation identified in the production receipt. It ran with the corpus member and archive modification times recorded in the source manifests. The replay download has all 133 original source normalization receipts. Their file digests, including timing and local path metadata, are pinned in [route-run.json](../route-run.json). The original multi-gigabyte normalization indexes are upstream build intermediates. Rebuilding the indexes and receipts from the same raw corpus can produce a new run digest. Use the published snapshot, store and exports for byte-level verification of the released run.

## Reviewed literature

The replay download includes the eight input groups, their versioned source files, the five-paper admission queue, source snapshot metadata, retraction responses and the PFI-1 supplement's component metadata. It carries the original source terms. The 22 documented links are in [combined-documented-links.json](combined-documented-links.json). For a route replay, pass the extracted `combined-reported.json` as `--reported-inputs` and `review-witnesses.json` as `--reported-review`. The route loader compares the rows to the pinned source bytes, shared queue, eligible retraction checks and, for the PFI-1 supplement, its parent article.

[flower-training-pin.json](flower-training-pin.json) identifies the released AFM/FlowER training asset used in the overlap assessment. The corresponding overall-reaction source mapping was unavailable. The release preserves that finding as unresolved overlap.
