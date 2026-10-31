"""Miner orchestration and the ledger-writer seam (design decisions 2-9).

:func:`mine_entry` turns one PDB entry's mmCIF into mined-evidence
records — retrieve → parse → exclude → contacts → KAc-Asn → campaign —
following the normative 5R4Z/GWA anchor rule (decision 6): ``mine_5r4z
anchor verification`` halts the whole run when live data contradicts the
spec scenario anchors, exactly like the target-curation seed builder.

:func:`mine_pf00439_dataset` runs the full PF00439 set alphabetically,
idempotent per entry, compiling the committed store from per-entry JSONL
shards (decision 9) so interruptions resume for free. Per-entry failures
are recorded in the report and that entry's shard; only anchor failure
halts compilation (design risk section: RCSB drift surfaces loudly).
"""

from __future__ import annotations

import json
import logging
import os
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from datetime import date, datetime, timezone
from pathlib import Path

from bromodomain_triage.targets.model import DomainTarget, TARGET_DOMAIN_ID_RE
from bromodomain_triage.targets.seed import TargetSeed, load_seed

from . import rcsb
from .campaign import derive_campaign
from .errors import (
    AnchorMismatchError,
    RcsbError,
    StoreValidationError,
    StructureMiningError,
)
from .exclusions import ADDITIVE_LIST_VERSION, HEAVY_ATOM_FLOOR, exclusion_reason
from .kac_asn import (
    KAC_ASN_BASIS_HEURISTIC,
    KAC_ASN_TOLERANCE,
    KAC_ASN_WINDOW,
    locate_kac_asn,
)
from .mmcif import CONTACT_CUTOFF_A, ParsedEntry, compute_chain_contacts, parse_mmcif
from .store import (
    DEFAULT_STORE_PATH,
    compile_store,
    read_records,
    validate_records,
)

_logger = logging.getLogger(__name__)

#: Default shard/work directory (git-ignorable; the committed store is
#: compiled from these shards, decision 9).
DEFAULT_WORK_DIR = Path("data/structures/.work")

MINER_AGENT = "structure-evidence-mining"

#: Fingerprint of the mining rules baked into every record's ``miner``
#: token (decision 5/6, review round 1): exclusion list version, heavy-
#: atom floor, KAc-Asn window/tolerance and the contact-engine mapping
#: rule. Resumption of a shard is only granted when the shard's stored
#: ``miner`` matches this fingerprint — after any engine/rule change the
#: stale shard re-mines automatically instead of silently surviving a
#: refresh (review round 1, F6).
MINER_RULE_FINGERPRINT = (
    f"exclusions_v{ADDITIVE_LIST_VERSION}"
    f"|floor_{HEAVY_ATOM_FLOOR}"
    f"|kac_{KAC_ASN_WINDOW[0]}-{KAC_ASN_WINDOW[1]}+-{KAC_ASN_TOLERANCE}"
    f"|cutoff_{CONTACT_CUTOFF_A}"
    f"|struct_ref_auth-strand"
    f"|altloc_single"  # review round 3, H3: one conformer per instance
)


def _miner_token(record: dict) -> str:
    return str(record.get("miner") or "")


def _shard_rule_is_current(records: list[dict]) -> bool:
    """True when every shard record was mined under the CURRENT rules."""
    return all(
        MINER_RULE_FINGERPRINT in _miner_token(record) for record in records
    )

#: The normative scenario anchor of the spec (decision 6): entry 5R4Z,
#: retained ligand GWA, exactly nine contacting domain residues, and
#: contact with the conserved KAc asparagine (ATAD2 N1064 on the seeded
#: domain sequence; observed at first build on 2026-10-31).
ANCHOR_PDB_ID = "5R4Z"
ANCHOR_CCD = "GWA"
ANCHOR_EXPECTED_CONTACTS = 9
ANCHOR_EXPECTED_KAC_ASN = True


@dataclass(frozen=True)
class _DomainHit:
    """Chosen chain/domain assignment for one retained ligand."""

    chain_label: str
    chain_auth: str
    accession: str
    domain_id: str
    domain_start: int
    domain_end: int
    contacts_uniprot: tuple[int, ...]


def _overlap(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0) + 1)


def _choose_domain_hit(
    entry: ParsedEntry,
    ligand,
    by_accession: dict[str, list[DomainTarget]],
) -> tuple[_DomainHit | None, str | None]:
    """Best ``(chain, seeded domain)`` assignment for a retained ligand.

    Contacted chains are mapped through struct_ref_seq (decision 4); among
    chains mapping to a seeded accession, the seeded domain with the
    maximal span overlap carries the contacts (ties: more contacts, then
    the alphabetically first chain — deterministic). Only contacted
    residues INSIDE the resolved domain boundaries count (spec: "the
    contacting domain residues"). Returns ``(hit, skip_reason)``; a null
    domain yields exactly one recorded skip reason (decision 4), never a
    guessed mapping.
    """
    saw_contact = False
    saw_unmapped = False
    saw_insertion = False
    saw_unseeded: set[str] = set()
    best_key: tuple[int, int] | None = None
    best_hit: _DomainHit | None = None
    for chain_label in sorted(entry.chains):
        chain = entry.chains[chain_label]
        contact = compute_chain_contacts(entry, ligand, chain)
        if not contact.contacts_label:
            continue
        saw_contact = True
        if not contact.mapped:
            segments = entry.ref_seq_segments.get(chain_label, [])
            if segments and any(seg.has_insertion for seg in segments):
                saw_insertion = True
            else:
                saw_unmapped = True
            continue
        accession = contact.accession or ""
        if not accession:
            # A struct_ref_seq row with no pdbx_db_accession carries no
            # usable UniProt identity — a mapping failure, never an
            # empty-token unseeded accession (review round 1, F5).
            saw_unmapped = True
            continue
        domains = by_accession.get(accession)
        if not domains:
            saw_unseeded.add(accession)
            continue
        segments = entry.ref_seq_segments.get(chain_label, [])
        span = (
            min(seg.db_begin for seg in segments),
            max(seg.db_end for seg in segments),
        )
        for domain in domains:
            if _overlap(span[0], span[1], domain.start, domain.end) <= 0:
                continue
            inside = sorted(
                pos
                for pos in contact.contacts_uniprot.values()
                if domain.start <= pos <= domain.end
            )
            # Chains iterate in alphabetical order, so a strictly-greater
            # replacement keeps the alphabetically first chain on ties.
            key = (len(inside), len(contact.contacts_label))
            if best_key is None or key > best_key:
                best_key = key
                best_hit = _DomainHit(
                    chain_label=chain_label,
                    chain_auth=contact.auth_asym,
                    accession=accession,
                    domain_id=domain.target_domain_id,
                    domain_start=domain.start,
                    domain_end=domain.end,
                    contacts_uniprot=tuple(inside),
                )
    if best_hit is not None and best_hit.contacts_uniprot:
        return (best_hit, None)
    if best_hit is not None:
        return (None, "no_domain_contact")
    if not saw_contact:
        return (None, "no_polymer_contact")
    if saw_insertion:
        return (None, "insertion_coded_chain")
    if saw_unmapped:
        return (None, "no_uniprot_mapping")
    if saw_unseeded:
        return (None, f"unseeded_uniprot:{sorted(saw_unseeded)[0]}")
    return (None, "no_domain_contact")


def mine_entry(
    pdb_id: str,
    *,
    seed: TargetSeed,
    fetch_mmcif=rcsb.download_mmcif,
    fetch_ccd_smiles=rcsb.fetch_ccd_smiles,
    retrieval_date: str | None = None,
    retrieved_at: str | None = None,
) -> list[dict]:
    """Mine one PDB entry into validated mined-evidence records.

    Every non-polymer ligand instance of the entry yields exactly one
    record (decision 2), retained with full annotation or excluded with
    the recorded reason (decision 5). Retained ligands carry UniProt
    contacts of the resolved seeded domain (decision 4), the KAc-Asn flag
    of the heuristic detector (decision 6) and the campaign identity of
    the title rule (decision 7). ``fetch_mmcif``/``fetch_ccd_smiles`` are
    the only online seams and are injectable for offline tests.
    """
    pdb_id = pdb_id.upper()
    retrieval_date = retrieval_date or date.today().isoformat()
    retrieved_at = retrieved_at or datetime.now(timezone.utc).isoformat()
    parsed = parse_mmcif(pdb_id, fetch_mmcif(pdb_id))
    campaign, campaign_basis = derive_campaign(parsed.title)
    by_accession: dict[str, list[DomainTarget]] = {}
    for target in seed.records:
        by_accession.setdefault(target.accession, []).append(target)

    storage: list[dict] = []
    for ligand in parsed.ligands:
        reason = exclusion_reason(ligand.comp_id, ligand.heavy_atom_count)
        base: dict = {
            "schema_version": 1,
            "pdb_id": pdb_id,
            "ccd": ligand.comp_id,
            "ligand_instance": ligand.instance_id,
            "entity_id": ligand.entity_id,
            "title": parsed.title,
            "campaign": campaign,
            "campaign_basis": campaign_basis,
            "heavy_atom_count": ligand.heavy_atom_count,
            "retrieval_date": retrieval_date,
            "retrieved_at": retrieved_at,
            "miner": (
                f"bromodomain_triage.structures.miner v2"
                f" ({MINER_RULE_FINGERPRINT})"
            ),
        }
        if reason is not None:
            base.update(
                {
                    "retained": False,
                    "exclusion_reason": reason[0],
                    "smiles": None,
                    "domain_chain": None,
                    "domain_chain_label": None,
                    "uniprot_accession": None,
                    "target_domain_id": None,
                    "contact_residues": None,
                    "contact_count": None,
                    "contacts_kac_asn": None,
                    "kac_asn_position": None,
                    "kac_asn_basis": None,
                    "skip_reason": None,
                }
            )
            storage.append(base)
            continue
        hit, skip_reason = _choose_domain_hit(parsed, ligand, by_accession)
        smiles = fetch_ccd_smiles(ligand.comp_id)
        contacts = list(hit.contacts_uniprot) if hit else []
        kac_asn_position = None
        kac_asn_basis = None
        contacts_kac_asn = None
        if hit is not None:
            domain = next(
                d for d in by_accession[hit.accession] if d.target_domain_id == hit.domain_id
            )
            index, basis = locate_kac_asn(domain.domain_sequence)
            kac_asn_basis = basis
            if index is not None and basis == KAC_ASN_BASIS_HEURISTIC:
                kac_asn_position = domain.start + index
                contacts_kac_asn = kac_asn_position in contacts
        base.update(
            {
                "retained": True,
                "exclusion_reason": None,
                "smiles": smiles,
                "domain_chain": hit.chain_auth if hit else None,
                "domain_chain_label": hit.chain_label if hit else None,
                "uniprot_accession": hit.accession if hit else None,
                "target_domain_id": hit.domain_id if hit else None,
                "contact_residues": contacts,
                "contact_count": len(contacts),
                "contacts_kac_asn": contacts_kac_asn,
                "kac_asn_position": kac_asn_position,
                "kac_asn_basis": kac_asn_basis,
                "skip_reason": skip_reason,
            }
        )
        storage.append(base)
    violations = validate_records(storage)
    if violations:
        raise StoreValidationError(
            f"{pdb_id}: mined records failed validation:\n"
            + "\n".join(f"- {v}" for v in violations)
        )
    return storage


def verify_5r4z_anchor(records: list[dict], retrieval_date: str) -> None:
    """Halt the run if the mined records contradict the 5R4Z/GWA anchor.

    The spec scenario anchor is NORMATIVE (design decision 6; same
    discipline as the target-curation anchors): the exact
    expected-vs-observed mismatch, endpoint and date are reported, and
    neither the spec nor the data may be silently edited.
    """
    entry_records = [r for r in records if r["pdb_id"] == ANCHOR_PDB_ID]
    anchor_records = [
        r for r in entry_records if r["ccd"] == ANCHOR_CCD and r["retained"]
    ]
    problems: list[str] = []
    observed = {
        "retained_gwa_records": len(anchor_records),
        "contact_count": (
            anchor_records[0]["contact_count"] if len(anchor_records) == 1 else None
        ),
        "contacts_kac_asn": (
            anchor_records[0]["contacts_kac_asn"] if len(anchor_records) == 1 else None
        ),
    }
    if len(anchor_records) != 1:
        problems.append(
            f"expected exactly one retained {ANCHOR_CCD} ligand for"
            f" {ANCHOR_PDB_ID}; observed {len(anchor_records)}"
        )
    else:
        if anchor_records[0]["contact_count"] != ANCHOR_EXPECTED_CONTACTS:
            problems.append(
                f"expected {ANCHOR_EXPECTED_CONTACTS} contacting domain"
                f" residues; observed {anchor_records[0]['contact_count']}"
                f" ({anchor_records[0]['contact_residues']})"
            )
        if anchor_records[0]["contacts_kac_asn"] is not ANCHOR_EXPECTED_KAC_ASN:
            problems.append(
                f"expected contacts_kac_asn={ANCHOR_EXPECTED_KAC_ASN};"
                f" observed {anchor_records[0]['contacts_kac_asn']}"
            )
    if problems:
        raise AnchorMismatchError(
            "Live structural data contradicts the spec scenario anchor for"
            f" {ANCHOR_PDB_ID} (design decision 6 — HALT and report; do not"
            " edit the spec or the mined data):\n"
            + "\n".join(f"- {p}" for p in problems)
            + f"\nexpected one retained {ANCHOR_CCD} ligand with"
            f" {ANCHOR_EXPECTED_CONTACTS} contacting domain residues and"
            f" contacts_kac_asn={ANCHOR_EXPECTED_KAC_ASN}; observed"
            f" {observed}"
            f" (RCSB files.rcsb.org/download/{ANCHOR_PDB_ID}.cif, retrieved"
            f" {retrieval_date})"
        )


@dataclass
class MiningReport:
    """Outcome of a full/limited PF00439 mining run."""

    store_path: str = ""
    total_entries: int = 0
    mined_entries: int = 0
    resumed_entries: int = 0
    failed_entries: dict[str, str] = field(default_factory=dict)
    records: int = 0
    retained: int = 0
    excluded: int = 0
    exclusion_reasons: dict[str, int] = field(default_factory=dict)
    campaigns: dict[str, int] = field(default_factory=dict)
    kac_asn_failures: dict[str, str] = field(default_factory=dict)
    contact_coverage_records: int = 0
    #: Census of ``skip_reason`` on retained records without a resolved
    #: domain contact (review round 1, F9 — a systematic mapping
    #: regression moves a counter here instead of hiding in the counts).
    skip_reasons: dict[str, int] = field(default_factory=dict)
    anchor_verified: bool = False
    anchor_detail: str = ""


def _shard_path(work_dir: Path, pdb_id: str) -> Path:
    return work_dir / "shards" / f"{pdb_id.upper()}.jsonl"


def _write_shard(records: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f"{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            for record in records:
                handle.write(json.dumps(record, sort_keys=True) + "\n")
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def mine_pf00439_dataset(
    *,
    store_path: str | Path = DEFAULT_STORE_PATH,
    work_dir: str | Path = DEFAULT_WORK_DIR,
    seed: TargetSeed | None = None,
    client=rcsb,
    concurrency: int = 4,
    entry_ids: list[str] | None = None,
    force: bool = False,
) -> MiningReport:
    """Mine the PF00439 entry list into the committed store (online).

    Entries are processed alphabetically; per-entry shards under
    ``work_dir`` make the run idempotent per entry (re-mining replaces
    exactly that entry's records; interrupted runs resume from shards).
    The committed store is compiled from the shards and replaced
    atomically ONLY after the 5R4Z/GWA anchor verifies (decision 6);
    per-entry failures are recorded in the report, never silently dropped
    (they leave the entry out of THIS compile — the compile loop refuses
    any shard whose records carry a stale miner rule fingerprint, so a
    failed re-mine never contributes old-rule records, review round 3 H1).
    """
    seed = seed or load_seed()
    work_dir = Path(work_dir)
    retrieval_date = date.today().isoformat()
    if entry_ids is None:
        entry_ids = client.search_pfam_entries()
    entry_ids = sorted({e.upper() for e in entry_ids})
    report = MiningReport(store_path=str(store_path), total_entries=len(entry_ids))

    smiles_cache: dict[str, str | None] = {}
    cache_lock = threading.Lock()

    def cached_smiles(comp_id: str) -> str | None:
        with cache_lock:
            if comp_id in smiles_cache:
                return smiles_cache[comp_id]
        value = client.fetch_ccd_smiles(comp_id)
        with cache_lock:
            smiles_cache[comp_id] = value
        return value

    def _mine_one(pdb_id: str) -> str:
        shard = _shard_path(work_dir, pdb_id)
        if shard.exists() and not force:
            with open(shard, encoding="utf-8") as handle:
                cached = [
                    json.loads(line) for line in handle if line.strip()
                ]
            # Decision 9 / review round 1 (F6): a shard only resumes the
            # entry when it was mined under the CURRENT rule fingerprint;
            # any engine/rule change silently re-mines instead of reusing
            # stale records. An EMPTY shard (entry with no ligands) stays
            # resumed regardless of the fingerprint.
            if not cached or _shard_rule_is_current(cached):
                return "resumed"
        try:
            records = mine_entry(
                pdb_id,
                seed=seed,
                fetch_mmcif=client.download_mmcif,
                fetch_ccd_smiles=cached_smiles,
                retrieval_date=retrieval_date,
            )
        except (RcsbError, StructureMiningError) as exc:
            # Per-entry failures are recorded, never abort the whole run
            # (review round 1, F5 — parse/validation errors on one entry
            # no longer kill the full refresh).
            report.failed_entries[pdb_id] = str(exc)
            return "failed"
        _write_shard(records, shard)
        return "mined"

    with ThreadPoolExecutor(max_workers=concurrency) as pool:
        for outcome in pool.map(_mine_one, entry_ids):
            if outcome == "mined":
                report.mined_entries += 1
            elif outcome == "resumed":
                report.resumed_entries += 1
            else:
                pass

    records: list[dict] = []
    for pdb_id in entry_ids:
        shard = _shard_path(work_dir, pdb_id)
        if not shard.exists():
            continue
        with open(shard, encoding="utf-8") as handle:
            shard_records = [
                json.loads(line) for line in handle if line.strip()
            ]
        # F6/H1 invariant: the committed store NEVER contains records
        # mined under stale rules. A shard outliving a failed re-mine
        # (or any other residue of an older engine) is excluded from the
        # compile and the entry is NAMED in failed_entries — old-rule
        # records must not silently survive into the store (review
        # round 3, H1; docstring contract "leaves the entry out of THIS
        # compile").
        if shard_records and not _shard_rule_is_current(shard_records):
            # Record BOTH a prior re-mine error and the guard rejection —
            # the report must distinguish "re-mine failed" from "stale
            # shard refused at compile" (review round 4, DS-A).
            message = (
                "shard mined under stale miner rules (fingerprint"
                " mismatch) excluded from compile"
            )
            prior = report.failed_entries.get(pdb_id)
            report.failed_entries[pdb_id] = (
                f"{prior} ; {message}" if prior else message
            )
            continue
        records.extend(shard_records)

    verify_5r4z_anchor(
        records, retrieval_date=retrieval_date
    )
    report.anchor_verified = True
    anchor = next(
        r for r in records if r["pdb_id"] == ANCHOR_PDB_ID and r["ccd"] == ANCHOR_CCD and r["retained"]
    )
    report.anchor_detail = (
        f"{ANCHOR_PDB_ID}/{ANCHOR_CCD}: {anchor['contact_count']} contacts"
        f" {anchor['contact_residues']},"
        f" contacts_kac_asn={anchor['contacts_kac_asn']} (Asn"
        f" {anchor['kac_asn_position']}), retrieved {anchor['retrieval_date']}"
    )

    report.records = compile_store(records, store_path)
    for record in records:
        if record["retained"]:
            report.retained += 1
            if record["contact_count"]:
                report.contact_coverage_records += 1
            if record.get("skip_reason"):
                key = str(record["skip_reason"]).split(":")[0]
                report.skip_reasons[key] = report.skip_reasons.get(key, 0) + 1
            if record["kac_asn_position"] is None and record["target_domain_id"]:
                report.kac_asn_failures[record["target_domain_id"]] = str(
                    record["kac_asn_basis"]
                )
        else:
            report.excluded += 1
            key = str(record["exclusion_reason"]).split(":")[0]
            report.exclusion_reasons[key] = report.exclusion_reasons.get(key, 0) + 1
        campaign = record["campaign"] or "none"
        report.campaigns[campaign] = report.campaigns.get(campaign, 0) + 1
    return report
