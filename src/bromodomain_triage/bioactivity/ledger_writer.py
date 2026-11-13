"""Ledger writer: mined bioactivity records as ``direct_measurement``
evidence rows (design decision 4).

:func:`write_bioactivity_rows` (and its session wrapper
:class:`LedgerSession`) stamps every store record's ``ledger_status``
and writes the canonical-compatible rows through the ONLY inter-agent
channel — the ledger API (project conventions):

- ``evidence_type="direct_measurement"``; ``assay_method`` = the
  source's assay type/description, truncated, with the source assay id
  token; ``assay_observable`` = the reported observable class
  (``IC50|EC50|Ki|Kd|pactivity-mixed`` … as reported);
- ``value`` = the NORMALISED pActivity, ``units="pActivity"``
  (decision 5); the threshold pair = the activity-call rule in force
  (``pActivity >= 6.0``, recorded per retrieval config — archived
  validation requires the pair on definitive direct_measurement rows);
- ``outcome`` = ``active`` iff the call rule fires on the reported
  activity, ``inactive`` for explicitly inactive-classified or
  below-stated-threshold records (relation-bounded semantics keep a
  ``> 100 µM`` record a certified inactive, never an active call);
- ``infra_note`` tokens: ``reported_type``, ``reported_value``,
  ``reported_relation``, ``reported_units`` (verbatim preservation),
  ``source_db``, ``organism``,
  ``domain_attribution=protein_level|domain_construct`` (decision 4),
  the source assay id, the rules-provenance pair
  ``pactivity_rules=<PACTIVITY_RULES_VERSION>`` +
  ``call_rule=pActivity>=<threshold>`` (review round 1, F1 — every row
  is auditable against the rules that computed it), for PubChem the
  ``pubchem_sid``/``store_record_id`` tokens making the store→ledger
  join explicit (F9), and the curation-flag tokens from
  :func:`bromodomain_triage.targets.flags.row_flags` with the archived
  confidence cap when attribution is unverified;
- ``confidence_reason`` names the source, the assay type and the
  normalisation basis.

Attribution (design decision 4 / the prompt's multi-domain warning): a
protein assay whose description names ONE resolvable measured domain
(``BD2``, "second bromodomain", …) is attributed to THAT seeded domain
(``domain_attribution=domain_construct``); an assay naming a TANDEM
multi-domain construct (the canonical ``BD1,2``, ``BD1/BD2``,
``BD1+BD2`` formats — review round 1, F4), a DIGIT-CONJUNCTIVE tandem
phrasing spanning both bromodomains ("bromodomain 1 and 2 (N44 to E460
residues)" — the BROMOscan family, review cap-extension H1, verified
live in BOTH committed stores), a WORD-PHRASED multi-domain
assay on a multi-bromodomain protein ("first and second bromodomains",
"both bromodomains", "N-terminal and C-terminal bromodomain", "tandem
bromodomains" — review round 3, G4, verified live in the ChEMBL
O60885 corpus), or no domain at all is attributed at protein level to
EVERY seeded domain of the accession — one ledger row per domain —
carrying the archived ``domain_attribution_unverified`` flag and its
confidence cap.

Skip/reject triad (decision 4, extended review round 1): a
classification-only record with NO stated cutoff anywhere
(``missing_value``) is NEVER ledger-written — it stays store-retained
as ``skipped:classification_no_threshold``; a value-carrying record
whose relation bound certifies NO definitive call (e.g.
``> 10 nM`` → pActivity 8.0 is ``inconclusive``) is the distinct
``skipped:no_definitive_call`` (F7); any other unresolvable record is
``rejected:<rejection_reason>``; unseeded accessions are the audited
skip ``skipped:unseeded_accession`` (F12); SMILES-less/uncuratable
compounds and provenance-colliding records are the audited ledger
skips (``no_smiles`` / ``uncuratable_smiles`` / ``already_ledgered``).

Idempotency and rules provenance (F1/F2/F8, review round 1). Writes
are batch-atomic per invocation (the miner invokes per (source,
target) shard; supersessions are per-row ledger transactions). The
existing rows are queried with ``include_superseded=True`` so a
supersession is NEVER silently un-done:

- a live row written under the CURRENT rules tokens
  (``pactivity_rules``/``call_rule`` match) ⇒ the store record is
  ``skipped:already_ledgered``;
- a live row carrying a STALE rules token (a rules/threshold bump
  re-mined the shard) ⇒ the stale row is replaced through
  :meth:`Ledger.supersede` — the append-only trail keeps the old-rule
  row visible via ``include_superseded`` and the store/ledger never
  diverge on rules provenance. The rules-bump reconciliation works PER
  TRIPLE (review round 3, G1/G2): EVERY stale live row on the triple is
  superseded as its recomputed counterpart is processed — including the
  differing-outcome siblings the F8 policy wrote legitimately (the
  outcome change is what supersession exists for) — and a current-rules
  live row whose outcome disagrees with the recomputed record only
  HALTs when NO stale sibling on the triple can absorb the recomputed
  assertion (a genuine manual edit / source drift, never the second
  half of an F8 pair being recomputed in a later batch position).
  Stale-row matching prefers the same outcome, then identical
  ``assay_method``/``assay_observable``; a stale row differing ONLY on
  the assay fields (the source re-annotated assay text/units across the
  bump, review round 3 G2) is superseded with ``allow_key_change=True``
  (the ledger's mis-typed-key correction path) instead of aborting the
  whole batch on an uncaught key-mismatch :class:`LedgerError`;
- a live row at the triple carrying NO rules token (pre-fix or
  foreign/manual row) ⇒ the write HALTS loudly (:class:`LedgerError`
  with a mismatch report, naming provenance and row id) — never a
  blanket-skip and never a silent overwrite. This gate is DOMINANT
  (review cap-extension, H2): it is checked BEFORE the current-rules
  skip and the stale-row supersession above, so a MIXED triple (a
  token-less live row plus stale/current siblings) can never proceed
  to supersede+append alongside the foreign row and leave two live
  identical assertions on the triple;
- ALL rows at the (provenance, compound, domain) triple superseded
  (e.g. a human correction) ⇒ the record is
  ``skipped:superseded`` and NO fresh live row is inserted over the
  supersession (F2).

Duplicate rule (F8): within one write batch, records sharing
(provenance_kind, provenance_ref, compound_id, target_domain_id,
outcome) are IDENTICAL duplicates of one assertion — the first writes
(or supersedes), the rest collapse to ``skipped:already_ledgered``
(PubChem can serve the same AID/SID twice, e.g. under ED50 and Kd
labels of one measurement); duplicates whose OUTCOME differs BOTH
write — binding-mode disagreement between two source classifications
is real evidence, never collapsed.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

from bromodomain_triage.chemistry import (
    DEFAULT_REGISTRY_PATH,
    ChemistryError,
    CompoundRegistry,
)
from bromodomain_triage.chemistry import init_db as init_registry_db
from bromodomain_triage.ledger import Ledger
from bromodomain_triage.ledger.schema import DEFAULT_LEDGER_PATH, init_db
from bromodomain_triage.targets.attribution import (
    FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED,
    check_attribution,
)
from bromodomain_triage.targets.flags import row_flags
from bromodomain_triage.targets.seed import TargetSeed, load_seed

from bromodomain_triage.ledger.errors import LedgerError

from .pactivity import (
    DEFAULT_CALL_COMPARATOR,
    DEFAULT_CALL_THRESHOLD,
    PACTIVITY_RULES_VERSION,
)

__all__ = [
    "AGENT",
    "LedgerSession",
    "LedgerWriteReport",
    "write_bioactivity_rows",
]

#: Agent identity recorded on this capability's ledger rows.
AGENT = "bioactivity-db-mining"

EVIDENCE_TYPE = "direct_measurement"
UNITS = "pActivity"

#: Compound-curation kind/catalogue naming (decision 4 / project
#: conventions): the source form is curated exactly as reported
#: (non-goal: no similarity expansion), kind ``literature`` with the
#: source-named catalogue.
_SOURCE_CATALOGUES = {
    "chembl": lambda record: f"ChEMBL:{record['compound_ref']}",
    "pubchem": lambda record: f"PubChem:AID:{record['assay_id']}",
    "bindingdb": lambda record: (
        f"BindingDB:{record['doc_ref']}"
        if record.get("doc_ref")
        else f"BindingDB:{record['compound_ref']}"
    ),
}

_PROVENANCE_KINDS = {
    "chembl": "chembl_activity_id",
    "pubchem": "pubchem_aid",
    "bindingdb": "bindingdb_id",
}

#: Named-domain ordinal extraction from assay descriptions ("BD2",
#: "bromodomain 2", "second bromodomain", "N-terminal bromodomain").
#: Both digit-ordinal patterns accept TIGHTLY-ATTACHED separator-digit
#: continuations (no whitespace before the digit) so the canonical
#: tandem constructs of the ChEMBL corpus — "BRD4-BD1,2 by FRET",
#: "BD1/2", "BD1+2", "BD1&2" — yield BOTH ordinals; whitespace-separated
#: prose ("BD1, 2024") is never misread as a tandem. Repeated "BD"
#: tokens ("BD1/BD2", "BD1 + BD2") are found independently.
#:
#: Review cap-extension (H1): the continuation class also admits the
#: conjunctive prose joiner " and "/" or " — the BROMOscan family of
#: the committed corpus ("BRD4 long isoform bromodomain 1 and 2 (N44
#: to E460 residues)", "BRD3 bromodomain 1 and 2 (P24 to P416
#: residues)") spans BOTH bromodomains in its residue range and must
#: resolve BOTH ordinals, never silently attribute the pan-domain
#: readout to the first matched digit at full confidence. ONE shared
#: continuation fragment keeps "bromodomain N and M" and "BD N and M"
#: on the same code path (no regex sprawl). Every continuation digit
#: carries a ``(?![0-9])`` guard so assay-volume prose — corpus-
#: verified "20 μL for BD1 and 40 μL for BD2" — never misreads the
#: leading digit of a multi-digit quantity as a continuation ordinal.
_ORDINAL_WORDS = {
    "one": 1,
    "two": 2,
    "three": 3,
    "four": 4,
    "first": 1,
    "second": 2,
    "third": 3,
    "fourth": 4,
}
_DIGIT_CONTINUATION = r"(?:[,/+&]|\s+(?:and|or)\s+)[1-9](?![0-9])"
_BD_ORDINAL_RE = re.compile(
    r"\bbd\s*[-_]?\s*([1-9])((?:" + _DIGIT_CONTINUATION + r")*)",
    re.IGNORECASE,
)
_BROMODOMAIN_DIGIT_ORDINAL_RE = re.compile(
    r"\bbromodomain\s+([1-9])((?:" + _DIGIT_CONTINUATION + r")*)\b",
    re.IGNORECASE,
)
#: The digit-extracting ordinal patterns: one code path (H1) — the
#: first captured digit plus every captured continuation ordinal.
_DIGIT_ORDINAL_RES = (_BD_ORDINAL_RE, _BROMODOMAIN_DIGIT_ORDINAL_RE)
_ORDINAL_PATTERNS = tuple(
    re.compile(pattern, re.IGNORECASE)
    for pattern in (
        r"\bbromodomain\s+(one|two|three|four|first|second|third|fourth)\b",
        r"\b(first|second|third|fourth)\s+bromodomain\b",
        r"\b(n-terminal|c-terminal)(?:-most)?\s+bromodomain\b",
    )
)

#: Word-phrased multi-domain forms (review round 3, G4 — verified live
#: in the ChEMBL O60885 corpus, e.g. "Displacement of acetylated
#: histone peptide from the first and second bromodomains of BRD4" and
#: "Binding of the two tandem bromodomains, BRD4-1 and BRD4-2"). The
#: plural ``bromodomains`` defeats every single-ordinal pattern above
#: (``\bbromodomain\b`` never matches), and a digit-ordinal elsewhere
#: in the text would otherwise silently win a full-confidence
#: single-domain attribution. The conjunctive and N-/C-terminal pair
#: forms resolve BOTH ordinals directly (unioned like the digit
#: tandem); the bare "both/all bromodomains" and "tandem" indicators
#: cannot resolve WHICH domains, so they flag the full domain set only
#: when nothing else resolvable was named (the reviewer's "without a
#: resolvable single domain" condition).
_CONJUNCTIVE_ORDINAL_RE = re.compile(
    r"\b(first|second|third|fourth)\s+(?:and|or|/)\s+"
    r"(first|second|third|fourth)\s+bromodomains?\b",
    re.IGNORECASE,
)
_TERMINAL_PAIR_RE = re.compile(
    r"\b(n-terminal|c-terminal)(?:-most)?\s+(?:and|or|/)\s+"
    r"(n-terminal|c-terminal)(?:-most)?\s+bromodomains?\b",
    re.IGNORECASE,
)
_ALL_DOMAINS_RE = re.compile(
    r"\b(?:both|all)\s+(?:of\s+the\s+)?bromodomains\b", re.IGNORECASE
)
_TANDEM_WORD_RE = re.compile(r"\btandem\b", re.IGNORECASE)
_BROMODOMAIN_WORD_RE = re.compile(r"\bbromodomains?\b", re.IGNORECASE)


@dataclass(frozen=True)
class _Attribution:
    """Domain attribution verdict for one record."""

    domains: tuple  # seeded DomainTarget records the row is attributed to
    token: str  # "protein_level" | "domain_construct"
    flagged: bool  # carries domain_attribution_unverified
    flag_text: str


def _extract_ordinals(description: str, domain_count: int) -> frozenset:
    """1-based ordinals of EVERY measured domain the text names.

    A single named domain resolves as a one-element set; a TANDEM
    construct ("BRD4-BD1,2 by FRET", "BD1/BD2", "BD1+BD2", "first and
    second bromodomain", "bromodomain 1 and 2" — the latter the
    BROMOscan digit-conjunctive family, review cap-extension H1)
    resolves to several (review round 1, F4) so it is attributed at
    protein level, never silently to the FIRST matched ordinal at full
    confidence. The seeded ``domain_count`` keys the N-/C-terminal
    ordinals.
    """
    text = description or ""
    found: set[int] = set()
    for pattern in _DIGIT_ORDINAL_RES:
        for match in pattern.finditer(text):
            found.add(int(match.group(1)))
            for extra in re.findall(r"[1-9]", match.group(2)):
                found.add(int(extra))
    for pattern in _ORDINAL_PATTERNS:
        for match in pattern.finditer(text):
            token = match.group(1).lower()
            if token == "n-terminal":
                found.add(1)
            elif token == "c-terminal":
                found.add(domain_count)
            else:
                found.add(_ORDINAL_WORDS[token])
    # G4 (review round 3): word-phrased multi-domain forms. The
    # conjunctive pair "first and second bromodomains" resolves BOTH
    # ordinals (unioned, like the digit tandem "BD1,2"), so a
    # digit-ordinal elsewhere in the text can never demote a
    # both-domain measurement to a full-confidence single-domain row.
    for match in _CONJUNCTIVE_ORDINAL_RE.finditer(text):
        found.add(_ORDINAL_WORDS[match.group(1).lower()])
        found.add(_ORDINAL_WORDS[match.group(2).lower()])
    for match in _TERMINAL_PAIR_RE.finditer(text):
        for terminal in (match.group(1), match.group(2)):
            found.add(
                1 if terminal.lower() == "n-terminal" else domain_count
            )
    if not found and (
        _ALL_DOMAINS_RE.search(text)
        or (_TANDEM_WORD_RE.search(text) and _BROMODOMAIN_WORD_RE.search(text))
    ):
        # "both/all bromodomains", "tandem bromodomains": the assay
        # indicates measurement on BOTH/ALL domains of a multi-BD
        # protein without a resolvable single domain — protein-level
        # with the unverified flag, same as the digit tandem. The
        # max(..., 2) keeps a contradictory "both ..." on a one-domain
        # seed multi-ordinal so it still flags instead of resolving to
        # an unearned single-domain attribution.
        found.update(range(1, max(domain_count, 2) + 1))
    return frozenset(found)


def _attribute(
    domains: list, assay_description: str | None
) -> _Attribution:
    """Decide attribution for one record accession + description.

    ONE resolvable named domain ⇒ that domain alone, attributed as a
    domain construct; a TANDEM multi-domain construct or anything else
    ⇒ protein level across ALL seeded domains, carrying the unverified
    flag (the prompt's warning: protein-level attribution flags are the
    norm on this evidence).
    """
    ordered = sorted(domains, key=lambda d: d.start)
    accession = ordered[0].accession
    ordinals = _extract_ordinals(assay_description or "", len(ordered))
    if len(ordinals) == 1:
        ordinal = next(iter(ordinals))
        if ordinal <= len(ordered):
            return _Attribution(
                domains=(ordered[ordinal - 1],),
                token="domain_construct",
                flagged=False,
                flag_text="",
            )
        return _Attribution(
            domains=tuple(ordered),
            token="protein_level",
            flagged=True,
            flag_text=(
                f"{FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED}: the assay names"
                f" bromodomain {ordinal} but the curated seed holds"
                f" {len(ordered)} domain(s) for {accession} — attribution"
                " unverified; confidence downgraded accordingly"
            ),
        )
    if len(ordinals) > 1:
        named = ", ".join(f"BD{n}" for n in sorted(ordinals))
        return _Attribution(
            domains=tuple(ordered),
            token="protein_level",
            flagged=True,
            flag_text=(
                f"{FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED}: the assay names"
                f" a tandem multi-domain construct ({named}) — the"
                " measured value is a pan-domain or unresolved readout"
                " attributed at protein level to every seeded domain of"
                f" {accession}; confidence downgraded accordingly"
            ),
        )
    verdict = check_attribution(ordered, assay_description or "")
    return _Attribution(
        domains=tuple(ordered),
        token="protein_level",
        flagged=verdict.flag is not None,
        flag_text=verdict.confidence_text,
    )


@dataclass(frozen=True)
class _UnverifiedCarrier:
    """Duck-typed FlagCarrier for the named-but-unresolvable case."""

    flag: str | None
    confidence_text: str


@dataclass
class LedgerWriteReport:
    """Outcome of a bioactivity ledger write batch."""

    written_ids: list[str] = field(default_factory=list)
    skipped: list[dict] = field(default_factory=list)


def _truncate(text: str, limit: int = 160) -> str:
    return text if len(text) <= limit else text[: limit - 1] + "…"


_RULES_TOKEN_RE = re.compile(r"(?:^|\s)pactivity_rules=(\S+)")
_CALL_TOKEN_RE = re.compile(r"(?:^|\s)call_rule=(\S+)")


def _row_rules_tokens(row: Mapping[str, object]) -> tuple[str | None, str | None]:
    """The (pactivity_rules, call_rule) tokens of one stored ledger row
    (``(None, ...)`` when unstamped — pre-fix or foreign rows, F1)."""
    note = str(row.get("infra_note") or "")
    rules = _RULES_TOKEN_RE.search(note)
    call = _CALL_TOKEN_RE.search(note)
    return (
        rules.group(1) if rules else None,
        call.group(1) if call else None,
    )


def write_bioactivity_rows(
    records: Sequence[Mapping[str, object]],
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    seed: TargetSeed | None = None,
    agent: str = AGENT,
    run_id: str,
    config_hash: str | None = None,
    code_version: str | None = None,
    rules_version: str = PACTIVITY_RULES_VERSION,
    call_threshold: float = DEFAULT_CALL_THRESHOLD,
    call_comparator: str = DEFAULT_CALL_COMPARATOR,
) -> LedgerWriteReport:
    """Atomically publish all supersessions and appends for one writer call.

    The existing per-record reconciliation remains unchanged, but no partial
    rules-bump result can survive a later HALT, crash or invalid batch row.
    """
    with ledger.atomic():
        return _write_bioactivity_rows(
            records, ledger, registry,
            seed=seed, agent=agent, run_id=run_id,
            config_hash=config_hash, code_version=code_version,
            rules_version=rules_version, call_threshold=call_threshold,
            call_comparator=call_comparator,
        )


def _write_bioactivity_rows(
    records: Sequence[Mapping[str, object]],
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    seed: TargetSeed | None = None,
    agent: str = AGENT,
    run_id: str,
    config_hash: str | None = None,
    code_version: str | None = None,
    rules_version: str = PACTIVITY_RULES_VERSION,
    call_threshold: float = DEFAULT_CALL_THRESHOLD,
    call_comparator: str = DEFAULT_CALL_COMPARATOR,
) -> LedgerWriteReport:
    """Reconcile direct_measurement rows inside the caller's transaction.

    Rows are validated by the canonical ledger write path (archived
    ``validate_row``). Supersessions and the final batch append join the
    enclosing atomic operation. Every record's ``ledger_status`` is stamped
    (the committed store's statuses stay factual):
    ``written``, ``skipped:classification_no_threshold |
    no_definitive_call | no_smiles | uncuratable_smiles |
    already_ledgered | superseded | unseeded_accession``, or
    ``rejected:<rejection_reason>``. ``records`` are store-schema dicts
    from the miner (mutated in place — the store is compiled after).
    ``rules_version``/``call_threshold``/``call_comparator`` are the
    rules provenance stamped on every row (F1) and matched against the
    existing live rows for supersession (see the module docstring).
    """
    seed = seed or load_seed()
    by_accession: dict[str, list] = {}
    for domain in seed.records:
        by_accession.setdefault(domain.accession, []).append(domain)
    rules_token = f"pactivity_rules={rules_version}"
    call_value = f"pActivity{call_comparator}{call_threshold}"
    call_token = f"call_rule={call_value}"
    report = LedgerWriteReport()
    rows: list[dict] = []
    # In-batch duplicate tracking (F8): (provenance_kind, provenance_ref,
    # compound_id, target_domain_id, outcome) keys written or superseded
    # by THIS invocation — appends commit at the end, so the DB query
    # alone cannot see them. The provenance pair stays in the key:
    # DISTINCT records of one shard (two ChEMBL activity ids, two AIDs)
    # reporting the same compound with the same outcome are separate
    # assertions and must BOTH write.
    batch_keys: set[tuple[str, str, str, str, str]] = set()
    # Per-invocation cache of queried provenance rows (kept in sync with
    # this batch's own supersessions) — a PubChem AID ref is shared by
    # every record of one assay.
    rows_by_ref: dict[str, list[dict]] = {}

    def _skip(record, status: str, **extra: object) -> None:
        record["ledger_status"] = status  # type: ignore[index]
        report.skipped.append(
            {
                "source_record_id": record.get("source_record_id"),
                "source": record.get("source"),
                "reason": status,
                **extra,
            }
        )

    for record in records:
        pactivity = record.get("normalised_pactivity")
        rejection = record.get("rejection_reason")
        classification = record.get("classification")
        if pactivity is None:
            # Decision-4 triad: classification-only (nothing measurable)
            # is NEVER written; anything else unresolvable is a hard,
            # machine-readable rejection (never guessed).
            if rejection == "missing_value":
                _skip(record, "skipped:classification_no_threshold")
            else:
                _skip(record, f"rejected:{rejection}")
            continue
        if classification not in ("active", "inactive"):
            # F7: the record CARRIES a value but its relation bound
            # certifies no definitive outcome under the call rule (e.g.
            # ">10 nM" -> pActivity 8.0 is inconclusive) — distinct
            # from "no stated cutoff anywhere" so the census reports
            # the two volumes separately.
            _skip(record, "skipped:no_definitive_call")
            continue
        if not record.get("smiles"):
            _skip(record, "skipped:no_smiles")
            continue
        source = str(record["source"])
        accession = str(record["target_accession"])
        domains = by_accession.get(accession)
        if domains and record.get("organism") is None:
            record["organism"] = domains[0].organism  # seed is identity
        if domains and record.get("target_protein_name") is None:
            record["target_protein_name"] = domains[0].protein_name
        if not domains:
            # F12: a store-retained skip (never a pseudo-rejection —
            # ``rejected:`` must equal ``rejected:<rejection_reason>``).
            _skip(record, "skipped:unseeded_accession", accession=accession)
            continue
        attribution = _attribute(
            domains, record.get("assay_description") or None
        )
        provenance_kind = _PROVENANCE_KINDS[source]
        provenance_ref = (
            str(record["assay_id"])
            if source == "pubchem"
            else str(record["source_record_id"])
        )
        try:
            compound_id = registry.curate(
                str(record["smiles"]),
                source_kind="literature",
                library_or_catalogue=_SOURCE_CATALOGUES[source](record),
                note=(
                    f"provenance={source}:{record['source_record_id']}"
                    f" retrieval_date={record['retrieval_date']}"
                ),
            )
        except ChemistryError:
            _skip(record, "skipped:uncuratable_smiles")
            continue
        outcome = str(classification)
        flags = row_flags(
            _UnverifiedCarrier(
                FLAG_DOMAIN_ATTRIBUTION_UNVERIFIED if attribution.flagged else None,
                attribution.flag_text,
            )
        )
        assay_id = str(record["assay_id"])
        assay_method = _truncate(
            f"{source} {assay_id}: "
            + " ".join(
                part
                for part in (
                    str(record.get("assay_type") or "").strip(),
                    str(record.get("assay_description") or "").strip()
                    or str(record.get("reported_type") or "no description"),
                )
                if part
            )
        )
        assay_observable = str(record.get("reported_type") or "untyped-activity")
        infra_tokens = [
            f"reported_type={record.get('reported_type') or 'none'}",
            f"reported_value={record.get('reported_value') or 'none'}",
            f"reported_relation={record.get('reported_relation') or 'none'}",
            f"reported_units={record.get('reported_units') or 'none'}",
            f"source_db={source}",
            f"organism={record.get('organism')}",
            f"domain_attribution={attribution.token}",
            f"assay={assay_id}",
            # F1: rules provenance on every row (auditable against the
            # rules that computed it; staleness drives supersession).
            rules_token,
            call_token,
        ]
        if source == "pubchem":
            # F9: the store's compile-time id can carry a ``#<n>``
            # panel-dup suffix the bare provenance AID lacks; the
            # writer-visible id + the SID token keep the store→ledger
            # audit join explicit for every PubChem row.
            pubchem_sid = (
                str(record["source_record_id"])
                .split("/", 1)[-1]
                .split("#", 1)[0]
            )
            infra_tokens.append(f"pubchem_sid={pubchem_sid}")
            infra_tokens.append(f"store_record_id={record['source_record_id']}")
        infra_note = " ".join(infra_tokens)
        confidence_reason = (
            f"public bioactivity record from {source} (assay {assay_id},"
            f" type={record.get('assay_type') or 'unreported'},"
            f" observable={record.get('reported_type') or 'unreported'});"
            f" pActivity basis {record.get('pactivity_basis')}"
        )
        if flags:
            infra_note = f"{infra_note} {flags['infra_note']}"
            confidence_reason = f"{flags['confidence_reason']}; {confidence_reason}"
        existing = rows_by_ref.get(provenance_ref)
        if existing is None:
            # F2: full history — a supersession is NEVER invisible, so a
            # routine re-run can never silently un-correct it.
            existing = ledger.query(
                {
                    "provenance_kind": provenance_kind,
                    "provenance_ref": provenance_ref,
                    "evidence_type": EVIDENCE_TYPE,
                },
                include_superseded=True,
            )
            rows_by_ref[provenance_ref] = existing

        def build_row(domain) -> dict:
            return {
                "compound_id": compound_id,
                "target_domain_id": domain.target_domain_id,
                "target_sequence": domain.domain_sequence,
                "assay_method": assay_method,
                "assay_observable": assay_observable,
                "outcome": outcome,
                "value": float(record["normalised_pactivity"]),
                "units": UNITS,
                "threshold_value": call_threshold,
                "threshold_comparator": call_comparator,
                "measured_on": domain.target_domain_id,
                "evidence_type": EVIDENCE_TYPE,
                "confidence_reason": confidence_reason,
                "provenance_kind": provenance_kind,
                "provenance_ref": provenance_ref,
                "infra_note": infra_note,
                "agent": agent,
                "run_id": run_id,
                "config_hash": config_hash,
                "code_version": code_version,
                **(
                    {"confidence_value": flags["confidence_value"]}
                    if "confidence_value" in flags
                    else {}
                ),
            }

        domain_statuses: list[str] = []
        for domain in attribution.domains:
            key = (
                provenance_kind,
                provenance_ref,
                compound_id,
                domain.target_domain_id,
                outcome,
            )
            triple = [
                row
                for row in existing
                if row["compound_id"] == compound_id
                and row["target_domain_id"] == domain.target_domain_id
            ]
            live = [row for row in triple if row["superseded_by"] is None]
            superseded_rows = [
                row for row in triple if row["superseded_by"] is not None
            ]
            if key in batch_keys:
                # F8: an identical duplicate inside this batch collapses
                # (a differing OUTCOME has a different key and writes —
                # binding-mode disagreement is real evidence).
                domain_statuses.append("already_ledgered")
                continue
            if not live:
                if superseded_rows:
                    # F2: never re-insert over a supersession.
                    domain_statuses.append("superseded")
                    continue
                rows.append(build_row(domain))
                batch_keys.add(key)
                domain_statuses.append("written")
                continue
            current, stale = [], []
            for row in live:
                row_rules, row_call = _row_rules_tokens(row)
                if row_rules is None:
                    continue  # unversioned HALTs immediately below (H2)
                (current if (row_rules, row_call) == (
                    rules_version, call_value
                ) else stale).append(row)
            unversioned = [
                row for row in live if _row_rules_tokens(row)[0] is None
            ]
            if unversioned:
                # F1, DOMINANT on mixed triples (review cap-extension,
                # H2): as soon as ANY live row at this triple carries NO
                # rules token — pre-fix or foreign/manual — the write
                # HALTs loudly, BEFORE the current-rules skip or the
                # stale-row supersession below can silently proceed
                # alongside the token-less row: superseding the stale
                # sibling and appending fresh while a foreign manual row
                # stays live would leave two live identical assertions
                # on the triple (no unique index stops it). Never a
                # blanket-skip and never a silent overwrite.
                raise LedgerError(
                    "bioactivity ledger write HALT (review round 1, F1):"
                    f" provenance {provenance_kind}:{provenance_ref} holds"
                    " live row(s) with NO pactivity_rules token for"
                    f" compound {compound_id}, domain"
                    f" {domain.target_domain_id}, row ids"
                    f" {[r['id'] for r in unversioned]} — pre-fix or"
                    " foreign rows; rebuild the local ledger from the"
                    " committed stores or resolve the rows manually, but"
                    " they are never silently skipped or overwritten"
                )
            if any(str(row["outcome"]) == outcome for row in current):
                domain_statuses.append("already_ledgered")
                continue
            if stale:
                # F1/G1 (review rounds 1/3): a rules/threshold bump
                # recomputed this record — replace ONE stale rule-stamped
                # row through the append-only supersession trail (never
                # a blanket-skip; the old-rule row stays visible via
                # include_superseded). The reconciliation is PER TRIPLE:
                # the F8 differing-outcomes policy can leave SEVERAL
                # stale live rows on the triple (two legitimate outcomes
                # under the old rules) — each recomputed record supersedes
                # exactly one, so a batch carrying both outcomes retires
                # every stale sibling (the second record sees the first
                # record's fresh CURRENT-rules row, disagrees with it,
                # and lands here instead of the spurious "different
                # outcome" HALT that order-dependently re-fired on every
                # re-run, G1). A stale row whose source record is no
                # longer re-served is left live (never silently deleted).
                # Ranking (G2): the SAME outcome is the natural
                # predecessor; identical assay fields break the tie.
                pick = min(
                    stale,
                    key=lambda row: (
                        str(row["outcome"]) != outcome,
                        not (
                            row["assay_method"] == assay_method
                            and row["assay_observable"] == assay_observable
                        ),
                    ),
                )
                key_changed = (
                    pick["assay_method"] != assay_method
                    or pick["assay_observable"] != assay_observable
                )
                new_row = build_row(domain)
                # G2: a REAL assay-field drift across the bump (assay
                # text/units re-annotated by the source) must still
                # supersede — the ledger's ``allow_key_change``
                # mis-typed-key correction path — never abort the whole
                # batch on an uncaught key-mismatch LedgerError.
                new_id = ledger.supersede(
                    str(pick["id"]), new_row, allow_key_change=key_changed
                )
                pick["superseded_by"] = new_id  # keep the cache truthful
                existing.append(
                    {**new_row, "id": new_id, "superseded_by": None}
                )
                report.written_ids.append(new_id)
                batch_keys.add(key)
                domain_statuses.append("written")
            else:
                # G1: HALT only when NO stale sibling on the triple can
                # absorb the recomputed assertion — a live CURRENT-rules
                # row with a DIFFERENT outcome and nothing stale means
                # source drift or a manual edit under the current rules.
                # (A live token-less row HALTs FIRST, above — H2 — so
                # this branch is reached only with ``current``
                # non-empty: ``stale`` empty + ``current`` empty +
                # ``unversioned`` empty contradicts ``live`` non-empty.)
                raise LedgerError(
                    "bioactivity ledger write HALT (review round 1, F1):"
                    f" provenance {provenance_kind}:{provenance_ref} holds"
                    " live row(s) stamped with the CURRENT rules"
                    f" ({rules_token}) but a DIFFERENT outcome"
                    f" ({sorted({str(r['outcome']) for r in current})}"
                    f" vs recomputed {outcome!r}) for compound"
                    f" {compound_id}, domain {domain.target_domain_id},"
                    f" row ids {[r['id'] for r in current]} — source"
                    " drift or a manual edit under the current rules;"
                    " refusing to reconcile silently"
                )
        if "written" in domain_statuses:
            record["ledger_status"] = "written"  # type: ignore[index]
        elif "already_ledgered" in domain_statuses:
            _skip(record, "skipped:already_ledgered")
        else:
            # Every attributed domain's rows are superseded (F2).
            _skip(record, "skipped:superseded")
    if rows:
        report.written_ids.extend(ledger.append(rows))
    return report


class LedgerSession:
    """A reusable ledger+registry session for a mining run.

    Opens (initialising when explicitly asked) the canonical ledger and
    compound registry; ``write_bioactivity_rows`` batches per
    (source, target) shard. The run carries ONE ``run_id`` so all rows
    of a refresh join as one run record.
    """

    def __init__(
        self,
        *,
        ledger_path: str | Path | None = None,
        registry_path: str | Path | None = None,
        seed: TargetSeed | None = None,
        agent: str = AGENT,
        run_id: str | None = None,
        config_hash: str | None = None,
        code_version: str | None = None,
        rules_version: str = PACTIVITY_RULES_VERSION,
        call_threshold: float = DEFAULT_CALL_THRESHOLD,
        call_comparator: str = DEFAULT_CALL_COMPARATOR,
    ) -> None:
        self._ledger_path = Path(ledger_path or DEFAULT_LEDGER_PATH)
        self._registry_path = Path(registry_path or DEFAULT_REGISTRY_PATH)
        if not self._ledger_path.exists():
            init_db(self._ledger_path)
        else:
            init_db(self._ledger_path)  # idempotent migration application
        if not self._registry_path.exists():
            init_registry_db(self._registry_path)
        self._ledger = Ledger(self._ledger_path)
        self._registry = CompoundRegistry(self._registry_path)
        self._seed = seed or load_seed()
        self._agent = agent
        self._run_id = run_id or (
            "bioactivity-mining-"
            + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
        )
        self._config_hash = config_hash
        self._code_version = code_version
        self._rules_version = rules_version
        self._call_threshold = call_threshold
        self._call_comparator = call_comparator
        self.written_rows = 0
        self.skipped_census: dict[str, int] = {}

    def write_bioactivity_rows(
        self, records: Sequence[Mapping[str, object]], *, seed: TargetSeed | None = None
    ) -> LedgerWriteReport:
        report = write_bioactivity_rows(
            records,
            self._ledger,
            self._registry,
            seed=seed or self._seed,
            agent=self._agent,
            run_id=self._run_id,
            config_hash=self._config_hash,
            code_version=self._code_version,
            rules_version=self._rules_version,
            call_threshold=self._call_threshold,
            call_comparator=self._call_comparator,
        )
        self.written_rows += len(report.written_ids)
        for skip in report.skipped:
            # F7 (review round 1): the census splits by the FULL skipped
            # reason (``skipped:classification_no_threshold`` vs
            # ``skipped:no_definitive_call`` are never conflated);
            # rejected reasons split by their machine-readable class.
            reason = str(skip["reason"])
            if reason.startswith("rejected:"):
                reason = ":".join(reason.split(":", 2)[:2])
            self.skipped_census[reason] = self.skipped_census.get(reason, 0) + 1
        return report

    def close(self) -> None:
        self._ledger.close()
        self._registry.close()

    def __enter__(self) -> LedgerSession:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()
