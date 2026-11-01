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
  the source assay id, and the curation-flag tokens from
  :func:`bromodomain_triage.targets.flags.row_flags` with the archived
  confidence cap when attribution is unverified;
- ``confidence_reason`` names the source, the assay type and the
  normalisation basis.

Attribution (design decision 4 / the prompt's multi-domain warning): a
protein assay whose description names a resolvable measured domain
(``BD2``, "second bromodomain", …) is attributed to THAT seeded domain
(``domain_attribution=domain_construct``); anything else is attributed
at protein level to EVERY seeded domain of the accession — one ledger
row per domain — carrying the archived
``domain_attribution_unverified`` flag and its confidence cap.

Skip/reject triad (decision 4): a classification-only record with NO
stated cutoff anywhere (``missing_value``) is NEVER ledger-written — it
stays store-retained as ``skipped:classification_no_threshold``; any
other unresolvable record is ``rejected:<rejection_reason>``; SMILES-
less/uncuratable compounds and provenance-colliding records are the
audited ledger skips (``no_smiles`` / ``uncuratable_smiles`` /
``already_ledgered``). Writes are batch-atomic per invocation (the
miner invokes per (source, target) shard) and idempotent by
provenance: a (provenance, compound, domain) triple already carrying a
non-superseded direct_measurement row is skipped.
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

from .pactivity import DEFAULT_CALL_COMPARATOR, DEFAULT_CALL_THRESHOLD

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
_ORDINAL_PATTERNS = tuple(
    re.compile(pattern, re.IGNORECASE)
    for pattern in (
        r"\bbd\s*[-_]?\s*([1-9])\b",
        r"\bbromodomain\s+([1-9])\b",
        r"\bbromodomain\s+(one|two|three|four|first|second|third|fourth)\b",
        r"\b(first|second|third|fourth)\s+bromodomain\b",
        r"\b(n-terminal|c-terminal)(?:-most)?\s+bromodomain\b",
    )
)


@dataclass(frozen=True)
class _Attribution:
    """Domain attribution verdict for one record."""

    domains: tuple  # seeded DomainTarget records the row is attributed to
    token: str  # "protein_level" | "domain_construct"
    flagged: bool  # carries domain_attribution_unverified
    flag_text: str


def _extract_ordinal(description: str, domain_count: int) -> int | None:
    """1-based ordinal of the named measured domain, or ``None``."""
    text = description or ""
    for pattern in _ORDINAL_PATTERNS:
        match = pattern.search(text)
        if not match:
            continue
        token = match.group(1).lower()
        if token == "n-terminal":
            return 1
        if token == "c-terminal":
            return domain_count
        if token.isdigit():
            return int(token)
        return _ORDINAL_WORDS[token]
    return None


def _attribute(
    domains: list, assay_description: str | None
) -> _Attribution:
    """Decide attribution for one record accession + description.

    A resolvable named domain ⇒ that domain alone, attributed as a
    domain construct; anything else ⇒ protein level across ALL seeded
    domains, carrying the unverified flag (the prompt's warning:
    protein-level attribution flags are the norm on this evidence).
    """
    ordered = sorted(domains, key=lambda d: d.start)
    accession = ordered[0].accession
    ordinal = _extract_ordinal(assay_description or "", len(ordered))
    if ordinal is not None and ordinal <= len(ordered):
        return _Attribution(
            domains=(ordered[ordinal - 1],),
            token="domain_construct",
            flagged=False,
            flag_text="",
        )
    if ordinal is not None:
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
) -> LedgerWriteReport:
    """Write direct_measurement rows for mined records through the ledger.

    Rows are validated by the canonical ledger write path (archived
    ``validate_row`` — the batch fails atomically listing every
    violation). Every record's ``ledger_status`` is stamped (the
    committed store's statuses stay factual): ``written``,
    ``skipped:classification_no_threshold | no_smiles |
    uncuratable_smiles | already_ledgered``, or
    ``rejected:<rejection_reason>``. ``records`` are store-schema dicts
    from the miner (mutated in place — the store is compiled after).
    """
    seed = seed or load_seed()
    by_accession: dict[str, list] = {}
    for domain in seed.records:
        by_accession.setdefault(domain.accession, []).append(domain)
    report = LedgerWriteReport()
    rows: list[dict] = []
    pending: list[tuple[Mapping[str, object], str]] = []
    for record in records:
        status: str | None = None
        pactivity = record.get("normalised_pactivity")
        rejection = record.get("rejection_reason")
        classification = record.get("classification")
        if pactivity is None:
            # Decision-4 triad: classification-only (nothing measurable)
            # is NEVER written; anything else unresolvable is a hard,
            # machine-readable rejection (never guessed).
            if rejection == "missing_value":
                status = "skipped:classification_no_threshold"
            else:
                status = f"rejected:{rejection}"
        elif classification not in ("active", "inactive"):
            # Relation-bounded value certifying no definitive call versus
            # the call rule — not a ledger outcome (decision 4).
            status = "skipped:classification_no_threshold"
        elif not record.get("smiles"):
            status = "skipped:no_smiles"
        if status is None:
            pending.append((record, "candidate"))
        else:
            record["ledger_status"] = status  # type: ignore[index]
            report.skipped.append(
                {
                    "source_record_id": record.get("source_record_id"),
                    "source": record.get("source"),
                    "reason": status,
                }
            )
    for record, _ in pending:
        source = str(record["source"])
        accession = str(record["target_accession"])
        domains = by_accession.get(accession)
        if domains and record.get("organism") is None:
            record["organism"] = domains[0].organism  # seed is identity
        if domains and record.get("target_protein_name") is None:
            record["target_protein_name"] = domains[0].protein_name
        if not domains:
            record["ledger_status"] = f"rejected:unseeded_accession:{accession}"
            report.skipped.append(
                {
                    "source_record_id": record.get("source_record_id"),
                    "source": source,
                    "reason": record["ledger_status"],
                }
            )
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
            record["ledger_status"] = "skipped:uncuratable_smiles"
            report.skipped.append(
                {
                    "source_record_id": record.get("source_record_id"),
                    "source": source,
                    "reason": record["ledger_status"],
                }
            )
            continue
        existing = ledger.query(
            {
                "provenance_kind": provenance_kind,
                "provenance_ref": provenance_ref,
                "evidence_type": EVIDENCE_TYPE,
            }
        )
        ledgered = {
            (row["compound_id"], row["target_domain_id"]) for row in existing
        }
        missing_domains = [
            domain
            for domain in attribution.domains
            if (compound_id, domain.target_domain_id) not in ledgered
        ]
        if not missing_domains:
            record["ledger_status"] = "skipped:already_ledgered"
            report.skipped.append(
                {
                    "source_record_id": record.get("source_record_id"),
                    "source": source,
                    "reason": record["ledger_status"],
                }
            )
            continue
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
        infra_note = " ".join(
            [
                f"reported_type={record.get('reported_type') or 'none'}",
                f"reported_value={record.get('reported_value') or 'none'}",
                f"reported_relation={record.get('reported_relation') or 'none'}",
                f"reported_units={record.get('reported_units') or 'none'}",
                f"source_db={source}",
                f"organism={record.get('organism')}",
                f"domain_attribution={attribution.token}",
                f"assay={assay_id}",
            ]
        )
        confidence_reason = (
            f"public bioactivity record from {source} (assay {assay_id},"
            f" type={record.get('assay_type') or 'unreported'},"
            f" observable={record.get('reported_type') or 'unreported'});"
            f" pActivity basis {record.get('pactivity_basis')}"
        )
        if flags:
            infra_note = f"{infra_note} {flags['infra_note']}"
            confidence_reason = f"{flags['confidence_reason']}; {confidence_reason}"
        for domain in missing_domains:
            rows.append(
                {
                    "compound_id": compound_id,
                    "target_domain_id": domain.target_domain_id,
                    "target_sequence": domain.domain_sequence,
                    "assay_method": assay_method,
                    "assay_observable": str(
                        record.get("reported_type") or "untyped-activity"
                    ),
                    "outcome": str(record["classification"]),
                    "value": float(record["normalised_pactivity"]),
                    "units": UNITS,
                    "threshold_value": DEFAULT_CALL_THRESHOLD,
                    "threshold_comparator": DEFAULT_CALL_COMPARATOR,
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
            )
        record["ledger_status"] = "written"
    if rows:
        report.written_ids = ledger.append(rows)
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
        )
        self.written_rows += len(report.written_ids)
        for skip in report.skipped:
            key = str(skip["reason"]).split(":", 1)[0]
            self.skipped_census[key] = self.skipped_census.get(key, 0) + 1
        return report

    def close(self) -> None:
        self._ledger.close()
        self._registry.close()

    def __enter__(self) -> LedgerSession:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()
