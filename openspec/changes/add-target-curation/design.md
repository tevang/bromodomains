# Design: add-target-curation

## Context

See proposal.md — Why. Ledger rows already require `target_domain_id` in strict
`<UniProt>:<start>-<end>` format plus the domain sequence; this capability is what guarantees
those two fields are RIGHT, not merely well-formed. The evidence-ledger schema rejects unknown
fields, so curation flags ride in canonical-compatible carriers (design decision 4).

**Connector adaptation** (recorded per run instructions): the prompt names the Claude Science
connectors `mcp-protein-annotation` (`get_domain_architecture`, `get_interpro_entry`) and
`mcp-genes-ontologies` (`get_uniprot_entries`); neither exists in this host. The equivalent
public APIs — UniProt REST (`https://rest.uniprot.org/uniprotkb/{accession}`) and the
InterPro API (entry IPR001487 / Pfam PF00439 domain matches) — are used directly over HTTPS.
Only public reference data is fetched; no confidential structure ever leaves the project
(project conventions), and all network use is confined to explicit refresh entry points.

## Goals / Non-Goals

**Goals**

- A curated, versioned seed table (`data/targets/targets_seed.json`) of bromodomain targets:
  one record per domain occurrence with `target_domain_id`, accession, boundaries, domain
  sequence, protein name, organism, and annotation provenance (source database + retrieval
  date). Seed contents per prompt: the 43 reviewed human bromodomain proteins (59 domains),
  Q5A4W8 (CaBdf1), A0AAW0VEM6 (C. auris orthologue), P35817 (S. cerevisiae Bdf1).
- An offline-first resolution API: `resolve(mention) -> [DomainTarget, ...]` mapping gene
  name / UniProt accession / target mention to domain records; one `target_domain_id` per
  domain occurrence.
- A construct registry (`data/targets/constructs.json`): construct boundaries recorded
  separately from annotated domain boundaries, with `construct_does_not_span_domain` flagging.
- An attribution checker: given a target protein's domain count and an assay description,
  decide whether the measured domain is identified; emit `domain_attribution_unverified`
  flag + downgraded confidence guidance when it is not.
- A refresh tool (online; never part of the offline check) regenerating the seed from primary
  sources with full provenance.

**Non-goals**

- No sequence-similarity computation (that is pocket-homology-transfer / chemotype work).
- No ledger schema changes.
- No handling of non-bromodomain domains beyond counting them for the multi-domain flag.

## Key decisions

1. **Offline-first seed data with online refresh, never online at runtime.** Every normal
   operation reads the committed seed; live API calls happen only in the explicit refresh
   tool. This keeps the offline check hermetic, makes curation reproducible, and puts
   annotation drift under version control (a refresh diff is a reviewable event). Tests that
   touch the network are marked `online` and excluded from the offline check.
2. **Spec scenario values are normative acceptance anchors.** The Q5A4W8 scenario
   (domains 206-317 and 383-494, each with its own sequence) is an owner-supplied acceptance
   value. The seed builder MUST reproduce it from primary sources (UniProt + InterPro/Pfam).
   If live data contradicts a scenario anchor, work HALTS and the mismatch is reported
   instead of silently editing the spec or the data. (Relatedly, an earlier change's test
   fixture used a different CaBdf1 accession with invented boundaries — fixtures there are
   explicitly dummies; this change's seed is the authoritative table.)
3. **DomainTarget is the single identity object.** Immutable record: accession, start, end,
   domain_sequence, organism, protein_name, interpro_match_id, source, retrieved_at.
   `target_domain_id` is derived, never stored separately, so format drift is impossible.
4. **Flags ride canonical-compatible fields.** `domain_attribution_unverified` and
   `construct_does_not_span_domain` are emitted as (a) a token in the ledger row's
   `infra_note` field and (b) explicit text in `confidence_reason`, because the ledger
   validates rows against the fixed canonical vocabulary. Writers get a helper
   `row_flags(record) -> dict` returning the exact field values to merge into a ledger row;
   they do not invent their own encoding. When any flag fires the helper also emits
   `confidence_value` capped at 0.5 (the spec requires the confidence to be *set
   accordingly* at write time), so a flagged row can never silently keep a high confidence.
5. **Multi-domain counting is InterPro/Pfam-based.** "Multi-domain protein" for the
   attribution flag means the curated target has more than one annotated domain occurrence
   in the seed (for bromodomains) or the source record indicates additional annotated
   domains; when the seed has no domain architecture beyond bromodomains, the checker
   treats "assay names no domain" as unverified regardless.

## Risks

- Live UniProt/InterPro responses shift over time → mitigated by decision 1 (committed seed,
   reviewable refresh diffs) and by halting on scenario-anchor mismatch (decision 2).
- Gene-name ambiguity across organisms → resolution requires and records organism when a
  mention maps to more than one accession; ambiguous unqualified mentions resolve to zero
  records with an explicit error, never a guess.
