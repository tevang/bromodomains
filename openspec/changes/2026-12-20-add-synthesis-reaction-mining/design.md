# Design — synthesis-reaction-mining

## Context

The repository's only reaction data is a hand-made export of 10 overall reactions for 2 ligands
(Hewings compound 4d, PFI-1), lifted from the local AFM/FlowER benchmarking bundle. It carries no
capability, no licence record, no provenance contract and no test. Meanwhile the committed
bioactivity stores hold 286,369 records over 42 UniProt accessions and 97,614 distinct ChEMBL
compound structures, and two public reaction corpora totalling roughly two million records have
never been queried for bromodomain chemistry. This change specifies the missing acquisition path.

## Audit basis for "the 10 records are not all of it"

| Check | Result |
| --- | --- |
| Archived OpenSpec changes covering reactions | none of 14 |
| `retrosynth`/`USPTO`/`reaction record`/`reaction smiles`/`synthetic route` in `openspec/specs/` | zero occurrences |
| `literature-evidence-mining` scope | compound–target bioactivity; patent chemistry explicitly excluded |
| `bioactivity-db-mining` scope | measured activity and assay metadata; no synthetic chemistry |
| Reaction records under `data/` | none |
| Distinct bromodomain-active compound structures in committed stores | 97,614 (ChEMBL), 22,695 (PubChem), 20,431 (BindingDB) |
| Ligands with reaction records | 2 |

## Source landscape and decisions

**Admitted.**

- **USPTO text-mined reactions (Lowe).** Pin version 1 of *Chemical reactions from US patents
  (1976–Sep2016)* and track the grants archive (Figshare file 8664379) and applications archive
  (Figshare file 8664370) separately. DataCite records the distribution licence as CC0 1.0 Universal
  (CC0-1.0). The mined records can lack reported yields and have noisy role assignments.
  [Versioned source](https://doi.org/10.6084/m9.figshare.5104873.v1) ·
  [DataCite rights metadata](https://api.datacite.org/dois/10.6084/m9.figshare.5104873.v1)
- **Open Reaction Database.** Pin the `open-reaction-database/ord-data` distribution to commit `5274485bd65df23794517aef6a3f6e0ac982a8ce` and record
  the selected Parquet shards and their digests. Resolve Git LFS pointers to verified shard content. Curated and high-throughput entries are available under CC-BY-SA 4.0, with a
  structured schema that preserves reagents, solvents and conditions properly. Smaller, cleaner.
- **Revision-pinned cleaned redistributions** of either corpus, admitted only by immutable
  revision, never by "latest".
- **Europe PMC open-access experimental sections**, routed through the existing
  `literature-evidence-mining` retrieval, snapshotting and curator-review machinery rather than a
  second literature stack. This is the only route to the J. Med. Chem.-style procedures that the
  present 10 records came from.
- **SureChEMBL patent families**, used as an index from a ligand to the patents that disclose it,
  with attribution; procedures are then read from public patent full text.

**Refused, as a standing list.** Reaxys, SciFinder and other CAS products, Pistachio, and any
subscription or vendor corpus forbidding redistribution or automated extraction. These are
recorded as `source_refused` with the reason. A refused source is never approximated by a mirror,
a partial scrape or generated chemistry, and never reported as "no bromodomain reactions found".

## Key decisions

**Decision 1 — reaction records are not ledger rows.** The ledger is the only inter-agent channel
for assertions about a compound and a protein. A reaction is an assertion about a compound and
another compound, so forcing it into the ledger would corrupt that invariant. The reaction store
is its own append-only store; it *reads* the ledger to decide which compounds are in scope and to
annotate them, and writes nothing back. The annotation table is therefore a projection of ledger
rows, carrying their identifiers, not a new source of binding claims. Production materializes
public evidence using the committed ChEMBL, PubChem and BindingDB store manifests and shards,
the retained domain-resolved structure evidence, and the curated target registry. Reuse existing
ledger ingestion and target identity. Record the input paths and digests, ledger row identifiers
and source-record references, configuration and inclusion/exclusion counts so the materialization
can be replayed. Measured evidence must establish the specific curated domain and pass the
configured evidence filter. Rows flagged `domain_attribution_unverified` or lacking a domain-specific
assay or construct assignment do not qualify. Known taxonomy comes from pinned UniProt evidence;
unresolved taxonomy does not invalidate an otherwise confirmed domain binding.

**Decision 2 — exact identity only.** Every alternative (similarity, scaffold, MCS, name) admits
chemistry that is not the ligand's chemistry, which is exactly the failure mode that would poison
a retrosynthesis training set. The one concession is the InChIKey first block, which tolerates
salt, stereo and isotope differences; the matched comparison is always recorded so a stereo-
tolerant match can never be mistaken for an exact one. Keep the matched ledger ligand and reaction
product as distinct identities for such a link. The reaction candidate inherits no binding
assertion about its product, and exact-identity claims refer only to full InChIKey matches.

**Decision 3 — product-side matching plus upstream expansion.** Matching only final products would
discard the intermediates that make a route a route. Matching every participant against the
universe would admit unrelated reactions that happen to use a ligand as a reagent. The resolution:
match on products, then expand recursively upstream to a bounded depth, recording each step's
position. Exact precursor-to-product joins across corpus records establish candidate upstream
links. Only explicit primary-source route ordering establishes a documented route. Unresolved
precursors remain gaps.

**Decision 4 — reported and generated steps never pool.** The project already separates
measurements from inferences. The mechanistic-dataset generator that turns overall reactions into
atom-mapped elementary steps is an inference engine; its 27 template-generated steps in the current
bundle are not experimental records. Keeping the types separate is what lets a later evaluation
state honestly what the model was tested on.

**Decision 5 — leakage control is a curation-time obligation.** If AFM or FlowER is trained on
USPTO and evaluated on bromodomain routes mined from USPTO, the evaluation is contaminated. The
store therefore carries source corpus, publication identifier and year on every record so the
overlap can be checked against the exact, pinned training inputs. Compare original source identifiers
with their namespaces and canonical overall-reaction identity. Use the same versioned identity
policy for both inputs, with ordered sides and order-independent multisets of full standardized
participant keys. Retain multiplicity where encoded and use documented participant-role rules.
Publication identifiers give provenance and do not alone establish equivalence between steps.
A missing input or identity that cannot be computed leaves the comparison unresolved unless a
positive source or identity match already establishes overlap.

**Decision 6 — egress stays default-deny.** Only ledger-public ligand structures are allowed in an
outbound query, to allowlisted public hosts, with the excluded confidential count recorded
explicitly so an empty exclusion cannot be confused with a silent leak.

## Scale expectation

Honest bounds, not promises. The admitted corpora contain on the order of 10^6 reactions; the
ligand universe after a binding filter is on the order of 10^3–10^4 compounds. Exact-identity
product matching against USPTO and ORD is expected to return a four-figure to low five-figure
number of steps; the open-access experimental-section route is bounded by the existing five-papers-
per-ISO-week curator budget and will contribute tens of high-quality routes per quarter, not
thousands. The deliverable is a specified, re-runnable corpus with known coverage and known gaps,
not a claim of completeness.

## Risks

- **USPTO role noise.** Reagents written as reactants and vice versa. Mitigation: preserve the
  source's own role assignment verbatim alongside any normalisation, and never overwrite it.
- **Patent chemistry is a scope boundary elsewhere.** `literature-evidence-mining` excludes patent
  chemistry for *bioactivity*. This change admits patent *reactions*, which is a different claim
  type; the boundary is stated so the two specs do not appear to contradict each other.
- **Atom mapping.** Public corpus mappings vary in quality and AFM needs a bijection. Mapping is
  delegated to the pinned generator, and failures are recorded per record rather than repaired.
- **The existing 10 benchmark records.** Retain all ten in the compatibility artifact. Curate the
  nine compound-specific steps on their primary evidence. B1 is reported in the scheme and has no
  experimental procedure or yield. B2 was isolated as the acetate salt and is represented as the
  neutral parent. The legacy A6 product leaves stereochemistry unspecified and matches the stereospecific
  3SVG structure only on the first InChIKey block. B3alt is a reported series-level alternative instantiated for PFI-1 by the
  benchmark. Keep it outside the curated PFI-1 route unless independent, compound-specific primary
  evidence supports that instantiation. Preserve absent fields throughout.
