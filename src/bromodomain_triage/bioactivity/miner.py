"""Orchestration: mine every curated target from ChEMBL, PubChem and
BindingDB into the committed stores (design decisions 1–11).

:func:`mine_bioactivity_dbs` is the ONLY online entry point (network is
confined to the source clients it injects into): for every curated seed
accession — ANY organism (decision 3) — and each of the three sources it

1. retrieves the COMPLETE activity set of the target (no active-only
   retrieval parameter anywhere in the pull path, decision 6);
2. builds store records preserving the verbatim reported
   value/relation/units, source identifiers, organism, licence string
   and the rule-fingerprint token (decisions 2 and 9);
3. stamps every record's ``ledger_status`` through
   :func:`.ledger_writer.write_bioactivity_rows` — per-(source, target)
   atomic, idempotent — so committed statuses are FACTUAL (decision 4);
4. writes per-(source, target) shards under ``data/bioactivity/.work/``
   (fingerprint-gated resumption — the H1 lesson: stale shards never
   silently compile) and compiles each committed store atomically. A
   FAILED query for a target whose shard is ALREADY committed ABORTS
   that source's compile with a :class:`~.errors.SourceError` — the
   previous store stays intact, durable evidence never shrinks on a
   transient source failure (review round 1, F3);
5. checks the NORMATIVE anchors (decision 10): the ChEMBL human mapping
   census and the per-source inactive retention HALT the run with a
   :class:`~.errors.AnchorMismatchError` mismatch report instead of
   silently editing (the inactive-retention anchor also HALTS when its
   evidentiary basis is empty because queries failed — never a vacuous
   record, F5). Uncommitted ``mining_report_*.json`` (gitignored)
   carries the per-source/organism/mapping censuses, skip/reject
   censuses and retrieval dates.

``write_ledger=False`` runs mine records without a ledger audit: every
freshly built record is stamped the store-contract status
``skipped:ledger_disabled`` (F6 — the compile never sees an unstamped
record; shards resumed from a completed ledger-audited run keep their
factual statuses).

Per-source flows (design decision 11 — complete activity sets, with
per-query retrieval dates):

- **ChEMBL** — SINGLE PROTEIN target lookup by UniProt accession → every
  activity record of the mapped target (unmapped is the legitimate
  ``unmapped:no_single_protein_target`` mapping status).
- **PubChem** — AID list of the accession (a 404 carrying the
  authoritative ``PUGREST.NotFound`` fault body =
  ``unmapped:no_target_aids``; ANY OTHER sustained 404 is a counted
  ``failed:...`` query, never a silent unmapped — review round 1, F5);
  AIDs whose summary SID count exceeds
  :data:`pubchem.PUBCHEM_MAX_ROWS_PER_AID` are not pulled — recorded
  verbatim (id, name, SID count) in the truncation census AND durably
  in the committed per-source manifest (F13), never silently
  subselected; AIDs whose detail endpoints FAIL (withdrawn/superseded
  assays retained in the target's AID list) are mined through
  per-AID-tolerantly and recorded verbatim (id, retrieval date, reason)
  in the failed-AID census AND durably in the committed per-source
  manifest (review round 3, G3) so the resulting durable-store shrink
  stays auditable from the committed artefacts; every other AID is
  pulled COMPLETE and rows are scoped
  to the queried accession (rows carrying another accession belong to
  that other target's shard; rows carrying no accession stay whole).
  Cross-shard panel-dup store ids are disambiguated BEFORE the ledger
  audit (review round 3, G5) so the ledger's ``store_record_id``
  infra-note token mirrors the authoritative committed id.
- **BindingDB** — every affinity row of the accession (empty list =
  ``unmapped:no_ligand_data``); exact duplicate rows collapse once with
  a census note (the source serves replicates; they are not new
  evidence).
"""

from __future__ import annotations

import json
import logging
import os
import re
import tempfile
import time
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from datetime import date, datetime, timezone
from pathlib import Path

from bromodomain_triage.targets.seed import TargetSeed, load_seed

from . import bindingdb, chembl, pubchem
from .errors import AnchorMismatchError, SourceError, SourceNotFoundError
from .pactivity import (
    DEFAULT_CALL_COMPARATOR,
    DEFAULT_CALL_THRESHOLD,
    PACTIVITY_RULES_VERSION,
    normalise_pactivity,
    outcome_call,
)
from .store import (
    DEFAULT_STORE_DIR,
    DEFAULT_WORK_DIR,
    LICENCES,
    STORE_SCHEMA_VERSION,
    compile_store,
)

__all__ = [
    "MINER_AGENT",
    "MINER_RULE_FINGERPRINT",
    "BioactivityCandidateBatch",
    "disambiguate_cross_shard_records",
    "mine_bioactivity_dbs",
    "retrieve_bioactivity_candidates",
]

logger = logging.getLogger(__name__)

MINER_AGENT = "bioactivity-db-mining"

#: Fingerprint of the mining rules baked into every store record's
#: ``miner`` token AND into shard sidecars; a shard mined under a stale
#: fingerprint re-mines instead of silently surviving a refresh
#: (structure-mining precedent, review finding F6/H1).
MINER_RULE_FINGERPRINT = (
    f"{PACTIVITY_RULES_VERSION}"
    f"|store_v{STORE_SCHEMA_VERSION}"
    f"|pc_aid_max_rows_{pubchem.PUBCHEM_MAX_ROWS_PER_AID}"
    "|contentless_drop_v1"
)

MINER_TOKEN = f"bromodomain_triage.bioactivity.miner v1 ({MINER_RULE_FINGERPRINT})"

#: Sources mined in stable order.
SOURCES = ("chembl", "pubchem", "bindingdb")

#: NORMATIVE census floor (decision 10 anchor (a), prompt expectation).
CHEMBL_HUMAN_CENSUS_FLOOR = 33

#: ChEMBL activity comments that explicitly classify NO activity.
_INACTIVE_COMMENT_RE = re.compile(
    r"\b(not active|inactive|no inhibition|no significant activity"
    r"|no activity)\b",
    re.IGNORECASE,
)

#: BindingDB affinity value: optional embedded relation + number (nM).
_BDB_VALUE_RE = re.compile(
    r"^\s*(<=|>=|<|>|~|=)?\s*([0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\s*$"
)


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat()


def _today() -> str:
    return date.today().isoformat()


def _nonempty(value: object) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return text or None


@dataclass
class _Query:
    """Provenance stamp of one (source, target) retrieval."""

    retrieval_date: str
    retrieved_at: str


# ---------------------------------------------------------------------------
# Record builders (raw payloads -> store-schema records, decisions 2/5/6)
# ---------------------------------------------------------------------------


def _base_record(
    source: str,
    accession: str,
    query: _Query,
    *,
    source_record_id: str,
    organism: str | None,
    target_protein_name: str | None,
    source_target_ref: str,
    assay_id: str,
    assay_type: str | None,
    assay_description: str | None,
    doc_ref: str | None,
    compound_ref: str,
    smiles: str | None,
    reported_type: str | None,
    reported_value: str | None,
    reported_relation: str | None,
    reported_units: str | None,
    reported_pchembl: str | None,
    reported_comment: str | None,
    source_classification: str | None,
) -> dict:
    """Assemble + normalise one store record.

    The pActivity normalisation of the VERBATIM reported value/units is
    applied here (decision 5): a normalisable record carries
    ``normalised_pactivity`` + ``pactivity_basis``; otherwise the
    machine-readable ``rejection_reason``. ``classification`` is the
    record's activity call under the call rule in force (decision 4):
    an explicitly inactive-classified record stays inactive; otherwise
    the call rule fires on the normalised value with the relation's
    bound semantics; relation-bounded records that certify no call are
    ``inconclusive`` (never an active call when bound from above,
    decision 5). ``ledger_status`` is stamped later by the ledger
    writer (decision 4's triad).
    """
    norm = normalise_pactivity(
        reported_value, reported_units, reported_type, reported_relation
    )
    classification = outcome_call(
        norm.pactivity, reported_relation, source_classification
    )
    return {
        "schema_version": STORE_SCHEMA_VERSION,
        "source": source,
        "source_record_id": source_record_id,
        "retrieval_date": query.retrieval_date,
        "retrieved_at": query.retrieved_at,
        "licence": LICENCES[source],
        "target_accession": accession,
        "organism": organism,
        "target_protein_name": target_protein_name,
        "source_target_ref": source_target_ref,
        "assay_id": assay_id,
        "assay_type": assay_type,
        "assay_description": assay_description,
        "doc_ref": doc_ref,
        "compound_ref": compound_ref,
        "smiles": smiles,
        "reported_type": reported_type,
        "reported_value": reported_value,
        "reported_relation": reported_relation,
        "reported_units": reported_units,
        "reported_pchembl": reported_pchembl,
        "reported_comment": reported_comment,
        "classification": classification,
        "normalised_pactivity": norm.pactivity,
        "pactivity_basis": norm.basis,
        "rejection_reason": norm.rejection,
        "ledger_status": None,  # stamped by the ledger writer
        "miner": MINER_TOKEN,
    }


def build_chembl_records(
    rows: Iterable[dict],
    accession: str,
    query: _Query,
) -> tuple[list[dict], int]:
    """Store records of one ChEMBL target's raw activity rows.

    Returns ``(records, n_contentless_dropped)``: rows with NO reported
    value, NO comment and NO pChEMBL carry no measurable/classifiable
    content at all — the store contract rejects them ("a bare
    compound/target pair with no reported content is not data"), so
    they are dropped here with a count the caller records in the shard
    meta (audited, never silently subselected); live 2026-10-31: real
    ChEMBL serves such rows.
    """

    records: list[dict] = []
    n_contentless_dropped = 0
    for row in rows:
        comment = _nonempty(row.get("activity_comment"))
        source_class = (
            "inactive" if comment and _INACTIVE_COMMENT_RE.search(comment) else None
        )
        standard_value = row.get("standard_value")
        reported_value = (
            _nonempty(standard_value)
            if standard_value is not None
            else _nonempty(row.get("value"))
        )
        reported_units = (
            _nonempty(row.get("standard_units"))
            if standard_value is not None
            else _nonempty(row.get("units"))
        )
        reported_relation = (
            _nonempty(row.get("standard_relation"))
            if standard_value is not None
            else _nonempty(row.get("relation"))
        )
        doc_ref = _nonempty(row.get("document_chembl_id"))
        journal = _nonempty(row.get("document_journal"))
        year = _nonempty(row.get("document_year"))
        if doc_ref and (journal or year):
            doc_ref = f"{doc_ref} ({' '.join(p for p in (journal, year) if p)})"
        pchembl = _nonempty(row.get("pchembl_value"))
        if reported_value is None and comment is None and pchembl is None:
            n_contentless_dropped += 1
            continue
        record = _base_record(
            "chembl",
            accession,
            query,
            source_record_id=str(row["activity_id"]),
            organism=_nonempty(row.get("target_organism")),
            target_protein_name=_nonempty(row.get("target_pref_name")),
            source_target_ref=f"chembl:{row['target_chembl_id']}",
            assay_id=str(row["assay_chembl_id"]),
            assay_type=_nonempty(row.get("assay_type")),
            assay_description=_nonempty(row.get("assay_description")),
            doc_ref=doc_ref,
            compound_ref=str(row["molecule_chembl_id"]),
            smiles=_nonempty(row.get("canonical_smiles")),
            reported_type=_nonempty(row.get("standard_type")),
            reported_value=reported_value,
            reported_relation=reported_relation,
            reported_units=reported_units,
            reported_pchembl=pchembl,
            reported_comment=comment,
            source_classification=source_class,
        )
        records.append(record)
    return records, n_contentless_dropped


def _uniquify(ids: list[str]) -> list[str]:
    """Deterministically disambiguate duplicate record ids.

    Duplicate identical ids keep their ENCOUNTER order and gain a
    ``#<n>`` suffix (the first keeps the bare id), so re-runs over the
    same fetched data stay byte-stable (idempotency of the ledger's
    provenance refs, which embed these ids).
    """
    if len(ids) == len(set(ids)):
        return ids
    counts: dict[str, int] = {}
    used: set[str] = set()
    out: list[str] = []
    for identifier in ids:
        seen = counts.get(identifier, 0) + 1
        counts[identifier] = seen
        candidate = identifier if seen == 1 else f"{identifier}#{seen}"
        while candidate in used:
            # A freshly minted suffix must not collide with a LITERAL
            # pre-suffixed id from a per-target pass (live 2026-11-01:
            # a panel-AID within-target duplicate 'aid/sid#2' alongside
            # cross-shard duplicates of 'aid/sid').
            seen += 1
            counts[identifier] = seen
            candidate = f"{identifier}#{seen}"
        used.add(candidate)
        out.append(candidate)
    return out


def build_pubchem_records(
    rows: Sequence[dict],
    accession: str,
    query: _Query,
    cid_smiles: dict[int, str],
) -> list[dict]:
    """Store records of one AID's concise rows scoped to ``accession``.

    ``cid_smiles`` maps CID → ConnectivitySMILES (``""`` means the
    source serves no structure — the record stays and the ledger
    writer audits it as ``skipped:no_smiles``).
    """
    ids = [f"{row['AID']}/{row['SID']}" for row in rows]
    ids = _uniquify(ids)
    records: list[dict] = []
    for row, source_record_id in zip(rows, ids):
        outcome = _nonempty(row.get("Activity Outcome"))
        source_class = outcome.lower() if outcome else None
        value = _nonempty(row.get("Activity Value [uM]"))
        cid = int(row["CID"]) if _nonempty(row.get("CID")) else None
        smiles = None
        if cid is not None:
            smiles = _nonempty(cid_smiles.get(cid))
        pmid = _nonempty(row.get("PubMed ID"))
        records.append(
            _base_record(
                "pubchem",
                accession,
                query,
                source_record_id=source_record_id,
                organism=None,  # filled from the seed by the miner
                target_protein_name=None,  # filled from the seed
                source_target_ref=f"pubchem:{accession}",
                assay_id=str(row["AID"]),
                assay_type=_nonempty(row.get("Assay Type")),
                assay_description=_nonempty(row.get("Assay Name")),
                doc_ref=f"pmid:{pmid}" if pmid else None,
                compound_ref=f"CID:{row['CID']}",
                smiles=smiles,
                reported_type=_nonempty(row.get("Activity Name")),
                reported_value=value,
                reported_relation=None,  # the concise table carries no relation column
                reported_units="uM" if value is not None else None,
                reported_pchembl=None,
                reported_comment=outcome,
                source_classification=source_class,
            )
        )
    return records


def build_bindingdb_records(
    rows: list[dict],
    accession: str,
    query: _Query,
) -> tuple[list[dict], int]:
    """Store records of one accession's BindingDB affinity rows.

    Returns ``(records, n_exact_duplicates_collapsed)``: rows identical
    in every served field (the source's replicate serving) collapse to
    one record, counted for the census; distinct rows sharing a
    monomerid/type/reference identity are disambiguated deterministically.
    """
    unique: list[dict] = []
    seen: set[str] = set()
    for row in rows:
        key = json.dumps(row, sort_keys=True)
        if key in seen:
            continue
        seen.add(key)
        unique.append(row)
    collapsed = len(rows) - len(unique)

    def base_id(row: dict) -> str:
        aff_type = (row["affinity_type"] or "").strip().lower() or "unspecified"
        suffix = f"BDBM{row['monomerid']}#{aff_type}"
        doi = _nonempty(row.get("doi"))
        pmid = _nonempty(row.get("pmid"))
        if doi:
            suffix += f"#doi:{doi.lower()}"
        elif pmid:
            suffix += f"#pmid:{pmid}"
        return suffix

    ids = _uniquify([base_id(row) for row in unique])
    records: list[dict] = []
    for row, source_record_id in zip(unique, ids):
        raw_affinity = _nonempty(row.get("affinity")) or ""
        match = _BDB_VALUE_RE.match(raw_affinity)
        relation = match.group(1) if match else None
        value = match.group(2) if match else (raw_affinity or None)
        doi = _nonempty(row.get("doi"))
        pmid = _nonempty(row.get("pmid"))
        records.append(
            _base_record(
                "bindingdb",
                accession,
                query,
                source_record_id=source_record_id,
                organism=None,  # filled from the seed by the miner
                target_protein_name=None,  # filled from the seed
                source_target_ref=f"bindingdb:{accession}",
                assay_id=base_id(row),
                assay_type=None,
                assay_description=None,
                doc_ref=f"doi:{doi.lower()}" if doi else (f"pmid:{pmid}" if pmid else None),
                compound_ref=f"BDBM{row['monomerid']}",
                smiles=_nonempty(row.get("smile")),
                reported_type=_nonempty(row.get("affinity_type")),
                reported_value=value,
                reported_relation=relation,
                reported_units="nM" if value is not None and match else None,
                reported_pchembl=None,
                reported_comment=None if match else f"raw affinity: {raw_affinity!r}",
                source_classification=None,
            )
        )
    return records, collapsed


# ---------------------------------------------------------------------------
# Shards (fingerprint-gated resumption, decision 2 / review H1)
# ---------------------------------------------------------------------------


def _shard_paths(work_dir: Path, source: str, accession: str) -> tuple[Path, Path]:
    shard = work_dir / "shards" / source / f"{accession}.jsonl"
    return shard, shard.with_suffix(".meta.json")


def _write_shard(records: Sequence[dict], meta: dict, work_dir: Path,
                 source: str, accession: str) -> None:
    shard, meta_path = _shard_paths(work_dir, source, accession)
    shard.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=shard.parent, prefix=f"{shard.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            for record in records:
                handle.write(json.dumps(record, sort_keys=True) + "\n")
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, shard)
        meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def _read_shard(
    work_dir: Path, source: str, accession: str
) -> tuple[list[dict], dict] | None:
    """Current-fingerprint shard records + meta, or ``None`` to re-mine."""
    shard, meta_path = _shard_paths(work_dir, source, accession)
    if not shard.exists() or not meta_path.exists():
        return None
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None
    if meta.get("miner_fingerprint") != MINER_RULE_FINGERPRINT:
        return None
    with open(shard, encoding="utf-8") as handle:
        records = [json.loads(line) for line in handle if line.strip()]
    return records, meta


# ---------------------------------------------------------------------------
# The online run
# ---------------------------------------------------------------------------


@dataclass
class _SourceRun:
    """Per-source accumulators of the run report."""

    mapped: int = 0
    unmapped: dict[str, int] = field(default_factory=dict)
    failed_queries: dict[str, str] = field(default_factory=dict)
    served_rows: int = 0
    store_rows: int = 0
    ledger: dict[str, int] = field(
        default_factory=lambda: {"written": 0, "skipped": 0, "rejected": 0}
    )
    organism_census: dict[str, int] = field(default_factory=dict)


def mine_bioactivity_dbs(
    *,
    seed: TargetSeed | None = None,
    seed_path: str | Path | None = None,
    out_root: str | Path = DEFAULT_STORE_DIR,
    work_dir: str | Path = DEFAULT_WORK_DIR,
    ledger_path: str | Path | None = None,
    registry_path: str | Path | None = None,
    sources: Sequence[str] = SOURCES,
    only_targets: set[str] | None = None,
    force: bool = False,
    write_ledger: bool = True,
    sleep_seconds: float = 0.3,
    request: Callable[[str], bytes] | None = None,
) -> dict:
    """Run the full mining pipeline; return (and persist) the run report.

    Online. ``seed``/``seed_path`` resolve the curated targets (default:
    the committed seed). ``force`` re-mines every (source, target) shard
    regardless of fingerprints. ``request`` injects the network seam
    (tests); production passes ``None`` (the clients' retry/backoff
    transport). The ledger seam (``ledger_path``/``registry_path``)
    defaults to the canonical project paths when ``write_ledger``; with
    ``write_ledger=False`` no ledger audit is attempted and freshly
    mined records are stamped ``skipped:ledger_disabled`` (review round
    1, F6 — the compile can then succeed without a ledger session).

    NORMATIVE anchors (decision 10) raise
    :class:`~.errors.AnchorMismatchError` — the report is still written
    on failure, and neither the spec nor the data is silently edited.
    """
    unknown = sorted(set(sources) - set(SOURCES))
    if unknown:
        raise ValueError(f"unknown source(s): {', '.join(unknown)}")
    seed = seed or load_seed(seed_path) if seed_path else (seed or load_seed())
    out_root = Path(out_root)
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    accessions = seed.accessions()
    if only_targets:
        accessions = [a for a in accessions if a in only_targets]
    by_accession: dict[str, list] = {}
    for record in seed.records:
        by_accession.setdefault(record.accession, []).append(record)
    human = [a for a in accessions if by_accession[a][0].organism == "Homo sapiens"]

    def polite_sleep() -> None:
        time.sleep(sleep_seconds)

    report_runs: dict[str, _SourceRun] = {s: _SourceRun() for s in sources}
    report: dict = {
        "schema_version": 1,
        "generated_at": _utcnow(),
        "targets_queried": len(accessions),
        "human_targets": len(human),
        "organisms": sorted({by_accession[a][0].organism for a in accessions}),
        "config": {
            "sources": list(sources),
            "force": force,
            "write_ledger": write_ledger,
            "call_rule": f"pActivity {DEFAULT_CALL_COMPARATOR} {DEFAULT_CALL_THRESHOLD}",
            "miner_fingerprint": MINER_RULE_FINGERPRINT,
        },
        "mapping_status": {},
        "truncation_census": [],
        "record_drop_census": [],
        "failed_aid_census": [],
        "notes": [],
        "anchors": {},
        "licences": LICENCES,
    }
    ledger_writer = None
    try:
        if write_ledger:
            from .ledger_writer import LedgerSession  # noqa: PLC0415

            ledger_writer = LedgerSession(
                ledger_path=ledger_path, registry_path=registry_path, seed=seed
            )
        # F3 (review round 1): snapshot which (source, target) shards the
        # COMMITTED store already holds — a failed query for one of them
        # must abort that source's compile, never silently delete the
        # previously committed durable evidence.
        committed_targets: dict[str, set[str]] = {}
        for source in sources:
            store_dir = out_root / source
            committed_targets[source] = (
                {p.name.split(".")[0] for p in store_dir.glob("*.jsonl")}
                if store_dir.is_dir()
                else set()
            )
        for source in sources:
            run = report_runs[source]
            compiled: list[dict] = []
            source_truncations: list[dict] = []
            source_failed_aids: list[dict] = []
            # Phase 1 (G5, review round 3): mine or resume every target
            # shard WITHOUT the ledger audit — the cross-shard panel-dup
            # disambiguation below must run BEFORE any ledger row is
            # built so the writer-visible ``store_record_id`` (and the
            # ledger infra-note token, F9) mirrors the authoritative
            # committed id; stamping at build time would name the
            # pre-disambiguation id for exactly the collided records
            # the token exists for.
            mined_targets: list[tuple[str, list[dict], dict, bool]] = []
            for accession in accessions:
                target_records: list[dict] | None = None
                meta: dict | None = None
                if not force:
                    cached = _read_shard(work_dir, source, accession)
                    if cached is not None:
                        target_records, meta = cached
                fresh = target_records is None
                if fresh:
                    query = _Query(retrieval_date=_today(), retrieved_at=_utcnow())
                    try:
                        candidate_batch = retrieve_bioactivity_candidates(
                            source, accession, by_accession[accession], seed, work_dir,
                            retrieval_date=query.retrieval_date,
                            retrieved_at=query.retrieved_at,
                            sleep=polite_sleep, request=request,
                        )
                        target_records, meta = candidate_batch.records, candidate_batch.metadata
                    except SourceError as exc:
                        run.failed_queries[accession] = str(exc)
                        report["mapping_status"].setdefault(source, {})[
                            accession
                        ] = f"failed:{type(exc).__name__}"
                        if accession in committed_targets[source]:
                            # F3: the COMMITTED store already holds a
                            # shard for this target — compiling the
                            # remainder would silently DELETE that
                            # durable evidence. Abort this source's
                            # compile loudly; the report (written by the
                            # finally block) names the preserved shards.
                            report.setdefault("compile_aborted", [])
                            abort_entry = {
                                "source": source,
                                "accession": accession,
                                "error": str(exc),
                                "preserved_targets": sorted(
                                    committed_targets[source]
                                ),
                            }
                            report["compile_aborted"].append(abort_entry)
                            raise SourceError(
                                f"{source}: query for {accession} failed"
                                f" ({exc}) while the committed store"
                                " already holds a shard for it — aborting"
                                f" the {source} compile; the previous"
                                " store stays intact (preserved targets:"
                                f" {sorted(committed_targets[source])})"
                            ) from exc
                        continue
                    mined_targets.append((accession, target_records, meta, True))
                else:
                    mined_targets.append((accession, target_records, meta, False))
                report["mapping_status"].setdefault(source, {})[accession] = (
                    meta or {}
                ).get("mapped", "unknown")
                if (meta or {}).get("mapped", "").startswith("mapped:"):
                    run.mapped += 1
                elif meta and "unmapped:" in meta.get("mapped", ""):
                    run.unmapped[meta["mapped"]] = run.unmapped.get(meta["mapped"], 0) + 1
                run.served_rows += len(target_records)
                organism = by_accession[accession][0].organism
                run.organism_census[organism] = run.organism_census.get(organism, 0) + len(
                    target_records
                )
                if source == "pubchem" and meta and meta.get("truncated_aids"):
                    truncations = [
                        {**item, "accession": accession}
                        for item in meta["truncated_aids"]
                    ]
                    report["truncation_census"].extend(truncations)
                    # F13: durable exclusion census for the committed
                    # per-source manifest (not only the gitignored report).
                    source_truncations.extend(truncations)
                if meta and meta.get("failed_aids"):
                    report["failed_aid_census"].extend(
                        {**item, "accession": accession, "source": source}
                        for item in meta["failed_aids"]
                    )
                    # G3 (review round 3): DURABLE per-AID failure census
                    # for the committed per-source manifest (the F13
                    # ``truncated_aids`` pattern) — a failed AID's rows
                    # drop out of the re-compiled store, and the manifest
                    # entries make that durable-store shrink auditable
                    # from the committed artefacts, not only from the
                    # gitignored mining report.
                    source_failed_aids.extend(
                        {
                            "aid": item["aid"],
                            "accession": accession,
                            "retrieval_date": (meta or {}).get("retrieval_date"),
                            "reason": item["error"],
                        }
                        for item in meta["failed_aids"]
                    )
                for _key in (
                    "no_reportable_content_dropped",
                    "exact_duplicates_collapsed",
                ):
                    if meta and meta.get(_key):
                        report["record_drop_census"].append(
                            {"source": source, "accession": accession, _key: meta[_key]}
                        )
            # Panel assays (e.g. PubChem AID 1794866, live 2026-11-01)
            # assay the SAME SID against several curated targets, so a
            # source_record_id unique per (source, target) shard can
            # collide across shards — disambiguate globally with the
            # deterministic encounter order (sorted accessions, stable
            # shard order). This happens BEFORE the ledger audit (G5) so
            # the writer stamps the AUTHORITATIVE store_record_id; the
            # identical deterministic function on the identical ordered
            # record set keeps the compile byte-equal.
            disambiguate_cross_shard_records([
                BioactivityCandidateBatch(source, accession, records, meta)
                for accession, records, meta, _fresh in mined_targets
            ])
            # Phase 2: ledger audit (stamps every record's factual
            # ``ledger_status``) + shard persistence, in target order.
            for accession, target_records, meta, fresh in mined_targets:
                if ledger_writer is not None:
                    # Re-audit against the ledger: idempotent replays
                    # restamp ``written`` as ``skipped:already_ledgered``
                    # so the report reflects this run, not the first
                    # ingestion. The shard is refreshed to keep shard,
                    # store and report consistent.
                    ledger_writer.write_bioactivity_rows(target_records)
                    _write_shard(
                        target_records, meta, work_dir, source, accession
                    )
                elif fresh:
                    # F6: the no-ledger run option must still produce
                    # store-contract records — stamp the audited
                    # status of records no ledger writer checked.
                    for record in target_records:
                        if record["ledger_status"] is None:
                            record["ledger_status"] = (
                                "skipped:ledger_disabled"
                            )
                    _write_shard(target_records, meta, work_dir, source, accession)
                # Statuses are factual whether just stamped or resumed
                # from a completed shard.
                run.ledger["written"] += sum(
                    1 for r in target_records if r["ledger_status"] == "written"
                )
                run.ledger["skipped"] += sum(
                    1
                    for r in target_records
                    if str(r["ledger_status"]).startswith("skipped:")
                )
                run.ledger["rejected"] += sum(
                    1
                    for r in target_records
                    if str(r["ledger_status"]).startswith("rejected:")
                )
                compiled.extend(target_records)
            run.store_rows = len(compiled)
            _check_source_anchors(source, run, report_runs, human, report)
            if compiled:
                # Committed layout: one DIRECTORY per source holding the
                # per-target shards + manifest (decision 2, amended
                # 2026-11-01 — GitHub's 100MB per-file push limit).
                compiled_path = compile_store(
                    compiled,
                    out_root / source,
                    truncated_aids=source_truncations,
                    failed_aids=source_failed_aids,
                )
                run.store_rows = compiled_path
            else:
                # An ALL-failed source must never silently leave behind a
                # previous compile: name it loudly (drift surfaces loudly).
                if run.mapped == 0 and run.failed_queries:
                    raise AnchorMismatchError(
                        f"{source}: every query failed or unmapped "
                        f"({len(run.failed_queries)} failures, {report['mapping_status'].get(source)});"
                        " refusing to compile or keep a stale store"
                    )
                if run.failed_queries:
                    # F5 anchor hardening (review round 1): an empty
                    # compile with ANY failed target query leaves the
                    # inactive-retention anchor without an evidentiary
                    # basis — HALT loudly, never a vacuous record.
                    raise AnchorMismatchError(
                        f"{source}: zero records compiled while"
                        f" {len(run.failed_queries)} curated target"
                        f" quer(ies) failed ({sorted(run.failed_queries)})"
                        " — the inactive-retention anchor (decision 10c)"
                        " has no evidentiary basis; HALT, never vacuous"
                    )
            report["anchors"][f"{source}_inactive_records"] = (
                "verified"
                if any(r["classification"] == "inactive" for r in compiled)
                else ("vacuous" if not compiled else "ABSENT")
            )
            if source == "chembl":
                n_pchembl = sum(
                    1
                    for r in compiled
                    if r["target_accession"] == "O60885"
                    and r["reported_pchembl"] is not None
                )
                # SOFT anchor (decision 10): report-only, never halts.
                report["anchors"]["brd4_pchembl_soft"] = {
                    "target": "O60885",
                    "records_with_pchembl": n_pchembl,
                    "satisfied": n_pchembl >= 1,
                }
        report["sources"] = {
            s: {
                "mapped": run.mapped,
                "unmapped": run.unmapped,
                "failed_queries": run.failed_queries,
                "served_rows": run.served_rows,
                "store_rows": run.store_rows,
                "ledger": run.ledger,
                "organism_census": run.organism_census,
            }
            for s, run in report_runs.items()
        }
        _check_global_anchors(report, compiled_count=sum(r.store_rows for r in report_runs.values()))
        return report
    finally:
        _write_report(report, out_root, ledger_writer, report_runs)


def _fill_seed_target(records: list[dict], seed_domains: list) -> None:
    """Stamp the curated seed's organism/protein name on sources whose
    payload lacks target identity (PubChem, BindingDB — the query is
    keyed by the curated accession, design decision 3/organism rule)."""
    for record in records:
        if record["organism"] is None:
            record["organism"] = seed_domains[0].organism
        if record["target_protein_name"] is None:
            record["target_protein_name"] = seed_domains[0].protein_name


def _mine_target(
    source: str,
    accession: str,
    seed_domains: list,
    query: _Query,
    seed: TargetSeed,
    work_dir: Path,
    *,
    sleep: Callable[[], None],
    request: Callable[[str], bytes] | None,
) -> tuple[list[dict], dict]:
    """Retrieve + build all store records of one (source, target)."""
    meta_base = {
        "miner_fingerprint": MINER_RULE_FINGERPRINT,
        "retrieval_date": query.retrieval_date,
        "retrieved_at": query.retrieved_at,
    }
    if source == "chembl":
        target_chembl_id = chembl.lookup_single_protein_target(
            accession, request=request
        )
        if target_chembl_id is None:
            return [], {
                **meta_base,
                "mapped": "unmapped:no_single_protein_target",
                "n_rows": 0,
            }
        rows = list(
            chembl.fetch_activities(
                target_chembl_id, request=request, polite_sleep=sleep
            )
        )
        records, n_contentless_dropped = build_chembl_records(
            rows, accession, query
        )
        if n_contentless_dropped:
            logger.info(
                "ChEMBL %s: dropped %d rows with no reported content",
                accession, n_contentless_dropped,
            )
        return records, {
            **meta_base,
            "mapped": f"mapped:{target_chembl_id}",
            "n_rows": len(records),
            **(
                {"no_reportable_content_dropped": n_contentless_dropped}
                if n_contentless_dropped
                else {}
            ),
        }
    if source == "pubchem":
        aids = pubchem.list_target_aids(accession, request=request)
        if aids is None:
            return [], {
                **meta_base,
                "mapped": "unmapped:no_target_aids",
                "n_rows": 0,
            }
        records: list[dict] = []
        truncated: list[dict] = []
        failed_aids: list[dict] = []
        concise_cache = work_dir / "pubchem_cache" / "concise"
        summary_cache = work_dir / "pubchem_cache" / "summary"
        cid_cache_path = work_dir / "pubchem_cache" / "cid_smiles.json"
        cid_cache = _load_cid_cache(cid_cache_path)
        pending_cids: set[int] = set()
        pending_rows: list[list[dict]] = []
        for aid in aids:
            try:
                summary = _cached_fetch(
                    summary_cache / f"{aid}.json", lambda: json.dumps(
                        pubchem.fetch_aid_summary(aid, request=request)
                    ).encode(),
                    sleep,
                )
            except SourceNotFoundError as exc:
                # Per-AID failure, not a target failure (live 2026-11-01:
                # PubChem's target AID list retains withdrawn/superseded
                # AIDs whose detail endpoints 404): record the entry and
                # keep mining the target.
                failed_aids.append({"aid": aid, "error": str(exc)})
                continue
            if summary["sid_count_all"] > pubchem.PUBCHEM_MAX_ROWS_PER_AID:
                truncated.append(
                    {
                        "aid": aid,
                        "name": summary["name"],
                        "sid_count_all": summary["sid_count_all"],
                        "reason": (
                            "summary SID count exceeds"
                            f" PUBCHEM_MAX_ROWS_PER_AID={pubchem.PUBCHEM_MAX_ROWS_PER_AID}"
                        ),
                    }
                )
                continue
            try:
                rows = _cached_fetch(
                    concise_cache / f"{aid}.json",
                    lambda: json.dumps(
                        pubchem.fetch_aid_rows(aid, request=request)
                    ).encode(),
                    sleep,
                )
            except SourceNotFoundError as exc:
                failed_aids.append({"aid": aid, "error": str(exc)})
                continue
            scoped = [
                row
                for row in rows
                if _nonempty(row.get("Target Accession")) in (None, accession)
            ]
            for row in scoped:
                if _nonempty(row.get("CID")):
                    pending_cids.add(int(row["CID"]))
            pending_rows.append(scoped)
        missing = [c for c in sorted(pending_cids) if c not in cid_cache]
        if missing:
            fetched = pubchem.fetch_cid_smiles(
                missing, request=request, polite_sleep=sleep
            )
            for cid, props in fetched.items():
                cid_cache[cid] = props.get("ConnectivitySMILES", "")
            _save_cid_cache(cid_cache_path, cid_cache)
        for scoped in pending_rows:
            records.extend(
                build_pubchem_records(scoped, accession, query, cid_cache)
            )
        _fill_seed_target(records, seed_domains)
        return records, {
            **meta_base,
            "mapped": f"mapped:{len(aids)}_aids",
            "n_aids": len(aids),
            "n_rows": len(records),
            **({"truncated_aids": truncated} if truncated else {}),
            **({"failed_aids": failed_aids} if failed_aids else {}),
        }
    if source == "bindingdb":
        rows = bindingdb.fetch_affinities(accession, request=request)
        if not rows:
            return [], {
                **meta_base,
                "mapped": "unmapped:no_ligand_data",
                "n_rows": 0,
            }
        records, collapsed = build_bindingdb_records(rows, accession, query)
        _fill_seed_target(records, seed_domains)
        if collapsed:
            logger.info(
                "BindingDB %s: collapsed %d exact duplicate rows", accession, collapsed
            )
        return records, {
            **meta_base,
            "mapped": "mapped:ligands",
            "n_rows": len(records),
            **({"exact_duplicates_collapsed": collapsed} if collapsed else {}),
        }
    raise ValueError(f"unknown source {source!r}")


@dataclass
class BioactivityCandidateBatch:
    """Retrieval + record-construction output; deliberately no ledger session."""

    source: str
    accession: str
    records: list[dict]
    metadata: dict


def retrieve_bioactivity_candidates(
    source: str,
    accession: str,
    seed_domains: list,
    seed: TargetSeed,
    work_dir: str | Path,
    *,
    retrieval_date: str | None = None,
    retrieved_at: str | None = None,
    sleep: Callable[[], None],
    request: Callable[[str], bytes] | None = None,
) -> BioactivityCandidateBatch:
    """Run the existing paced source retrieval and pure record builders only.

    This is the acquisition seam used by orchestration. It neither accepts nor
    opens a ledger/registry session and never uses ``write_ledger=False`` as an
    acquisition substitute. Source clients, caches, anchors and rule fingerprints
    remain those of the legacy miner.
    """
    if not isinstance(source, str) or source not in SOURCES:
        raise ValueError(f"unknown source {source!r}")
    query = _Query(
        retrieval_date=retrieval_date or _today(),
        retrieved_at=retrieved_at or _utcnow(),
    )
    records, metadata = _mine_target(
        source, accession, seed_domains, query, seed, Path(work_dir),
        sleep=sleep, request=request,
    )
    return BioactivityCandidateBatch(source, accession, records, metadata)


def disambiguate_cross_shard_records(
    batches: Sequence[BioactivityCandidateBatch],
) -> list[dict]:
    """Apply legacy deterministic global panel-ID disambiguation before writing."""
    # Preserve the caller's deterministic shard encounter order. The legacy
    # wrapper supplies its existing accession order; sorting here would change
    # which physical duplicate receives a suffixed authoritative source ID.
    ordered = list(batches)
    identifiers = _uniquify([
        str(record["source_record_id"])
        for batch in ordered for record in batch.records
    ])
    flat = iter(identifiers)
    compiled: list[dict] = []
    for batch in ordered:
        for record in batch.records:
            record["source_record_id"] = next(flat)
            compiled.append(record)
    return compiled


def _load_cid_cache(path: Path) -> dict[int, str]:
    if not path.exists():
        return {}
    try:
        return {int(k): str(v) for k, v in json.loads(path.read_text(encoding="utf-8")).items()}
    except (json.JSONDecodeError, ValueError):
        return {}


def _save_cid_cache(path: Path, cache: dict[int, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f"{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump({str(k): v for k, v in sorted(cache.items())}, handle, sort_keys=True)
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def _cached_fetch(
    path: Path,
    fetch: Callable[[], bytes],
    sleep: Callable[[], None],
):
    """AID-level fetch cache (raw payload per file), polite pacing."""
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    payload = fetch()
    sleep()
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f"{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(payload)
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise
    return json.loads(payload)


def _check_source_anchors(
    source: str,
    run: _SourceRun,
    report_runs: dict[str, _SourceRun],
    human: list[str],
    report: dict,
) -> None:
    """Normative anchors halting the affected source's run (decision 10)."""
    if source == "chembl":
        mapped_human = sum(
            1
            for accession in human
            if str(report["mapping_status"].get("chembl", {}).get(accession, "")).startswith(
                "mapped:"
            )
        )
        census = {
            "human_targets_queried": len(human),
            "human_mapped": mapped_human,
            "floor": CHEMBL_HUMAN_CENSUS_FLOOR,
        }
        report["anchors"]["chembl_human_census"] = census
        if len(human) >= CHEMBL_HUMAN_CENSUS_FLOOR and mapped_human < CHEMBL_HUMAN_CENSUS_FLOOR:
            raise AnchorMismatchError(
                "Live ChEMBL data contradicts the NORMATIVE mapping census"
                f" anchor (decision 10): {mapped_human}/{len(human)} curated"
                f" human targets mapped, expected ≥ {CHEMBL_HUMAN_CENSUS_FLOOR}"
                f"/43 — HALT and report, no silent edit (retrieved"
                f" {report['generated_at']}; mapping census:"
                f" {report['mapping_status'].get('chembl')}"
            )


def _check_global_anchors(report: dict, compiled_count: int) -> None:
    """Inactive-retention anchor per served source (decision 10 anchor (c))."""
    for source, anchor in report["anchors"].items():
        if source.endswith("_inactive_records") and anchor == "ABSENT":
            raise AnchorMismatchError(
                f"Live {source.removesuffix('_inactive_records')} data"
                " contradicts the NORMATIVE inactive-retention anchor"
                " (decision 10): the source served records for curated"
                " targets but ZERO were classified inactive from"
                " outcomes/comments — HALT and report, no silent edit"
                f" (retrieved {report['generated_at']})"
            )


def _write_report(
    report: dict,
    out_root: Path,
    ledger_writer,
    report_runs: dict[str, _SourceRun],
) -> None:
    if "sources" not in report:
        report["sources"] = {
            s: {
                "mapped": run.mapped,
                "unmapped": run.unmapped,
                "failed_queries": run.failed_queries,
                "served_rows": run.served_rows,
                "store_rows": run.store_rows,
                "ledger": run.ledger,
                "organism_census": run.organism_census,
            }
            for s, run in report_runs.items()
        }
    if ledger_writer is not None:
        report["ledger_write"] = {
            "written_rows": ledger_writer.written_rows,
            "skipped": ledger_writer.skipped_census,
        }
        ledger_writer.close()
    out_root.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
    path = out_root / f"mining_report_{stamp}.json"
    payload = json.dumps(report, indent=2, sort_keys=True) + "\n"
    fd, tmp_name = tempfile.mkstemp(dir=out_root, prefix=f"{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise
    logger.info("mining report written to %s", path)
