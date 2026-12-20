"""Bounded replay of pinned public evidence into the canonical ledger."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import subprocess

from bromodomain_triage.chemistry.errors import ChemistryError
from bromodomain_triage.bioactivity import store as bio_store
from bromodomain_triage.bioactivity.ledger_writer import _attribute, write_bioactivity_rows
from bromodomain_triage.structures import store as structure_store
from bromodomain_triage.structures.ledger_writer import write_structural_pose_rows
from bromodomain_triage.targets.seed import load_seed

INPUT_ROOTS = ("data/bioactivity/chembl", "data/bioactivity/pubchem", "data/bioactivity/bindingdb", "data/structures/structure_evidence.jsonl", "data/targets/targets_seed.json")


def _hash(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def committed_input_pins(root: str | Path = ".") -> dict[str, str]:
    """Pin SHA-256s only after comparing every input byte to committed HEAD.

    This is an explicit trust-bootstrap operation, not a way to validate an
    untrusted source against a digest computed from that same source.
    """
    root = Path(root).resolve()
    result = subprocess.run(["git", "ls-tree", "-r", "HEAD", "--", *INPUT_ROOTS], cwd=root, check=True, capture_output=True, text=True)
    pins = {}
    for line in result.stdout.splitlines():
        info, name = line.split("\t", 1)
        mode, kind, expected = info.split()
        if kind != "blob" or mode not in {"100644", "100755"}:
            raise ValueError(f"unsupported committed input: {name}")
        data = (root / name).read_bytes()
        git_digest = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        if git_digest != expected:
            raise ValueError(f"input differs from committed HEAD: {name}")
        pins[name] = _hash(data)
    if not pins or any(not any(p == prefix or p.startswith(prefix + "/") for p in pins) for prefix in INPUT_ROOTS):
        raise ValueError("committed input inventory incomplete")
    return dict(sorted(pins.items()))


def verify_pins(root: str | Path, pins: dict[str, str]) -> None:
    root = Path(root).resolve()
    actual = set()
    for name in INPUT_ROOTS:
        path = root / name
        actual.update(str(p.relative_to(root)) for p in ([path] if path.is_file() else path.rglob("*") if path.is_dir() else []) if p.is_file())
    if actual != set(pins):
        raise ValueError("input inventory differs from pinned inventory")
    for name, digest in pins.items():
        if _hash((root / name).read_bytes()) != digest:
            raise ValueError(f"input digest mismatch: {name}")


@dataclass(frozen=True)
class Materialization:
    pins: dict[str, str]
    counts: dict[str, int]
    # Full upstream source record indexed by environment-local ledger row id.
    provenance: dict[str, dict]
    config: dict


def materialize_public_evidence(root, ledger, registry, *, pins, max_bioactivity_records: int, max_structure_records: int = 100, run_id="reaction-public-replay") -> Materialization:
    """Replay eligible records with canonical writers; no network calls.

    A finite cap applies after screening; excluded and omitted counts are
    retained. All committed source inventories are validated even when their
    records are excluded by conservative evidence screening.
    """
    if type(max_bioactivity_records) is not int or max_bioactivity_records < 0:
        raise ValueError("max_bioactivity_records must be a nonnegative integer")
    if type(max_structure_records) is not int or max_structure_records < 0:
        raise ValueError("max_structure_records must be a nonnegative integer")
    root = Path(root)
    verify_pins(root, pins)
    seed = load_seed(root / "data/targets/targets_seed.json")
    domains = {}
    for domain in seed.records:
        domains.setdefault(domain.accession, []).append(domain)
    counts = Counter()
    selected = []
    for source in bio_store.SOURCES:
        for rec in bio_store.read_records(root / "data/bioactivity" / source):
            counts["bioactivity_input"] += 1
            ds = domains.get(rec["target_accession"], [])
            if rec["classification"] != "active":
                reason = "not_active"
            elif source != "chembl" or rec.get("assay_type") != "B":
                reason = "binding_assay_not_established"
            elif not ds or _attribute(ds, rec.get("assay_description")).flagged:
                reason = "domain_attribution_unverified"
            elif not rec.get("smiles") or rec.get("normalised_pactivity") is None:
                reason = "missing_structure_or_measurement"
            elif len(selected) >= max_bioactivity_records:
                reason = "omitted_by_bound"
            else:
                selected.append(rec.copy())
                counts["bioactivity_selected"] += 1
                continue
            counts[reason] += 1
    report = write_bioactivity_rows(selected, ledger, registry, seed=seed, run_id=run_id)
    counts["bioactivity_writer_rejected"] = sum(s["reason"] != "skipped:already_ledgered" for s in report.skipped)
    records = structure_store.read_records(root / "data/structures/structure_evidence.jsonl")
    counts["structure_input"] = len(records)
    candidates = [r for r in records if r.get("retained") and r.get("target_domain_id") and r.get("contact_count") and r.get("smiles")]
    counts["structure_ineligible"] = len(records) - len(candidates)
    counts["structure_omitted_by_bound"] = max(0, len(candidates) - max_structure_records)
    records = candidates[:max_structure_records]
    counts["structure_selected"] = len(records)
    for record in records:
        try:
            structural = write_structural_pose_rows([record], ledger, registry, seed=seed, run_id=run_id + "-structures")
        except ChemistryError:
            counts["structure_uncuratable"] += 1
            continue
        counts["structure_writer_rejected"] += sum(s["reason"] != "already_ledgered" for s in structural.skipped)
    # Match both newly written and already present live rows; never use a
    # compound name or similarity as an identity join.
    by_ref = {(r["source"], r["source_record_id"]): r for r in selected}
    structures = {}
    for r in records:
        if r.get("domain_chain"):
            key = (f"{r['pdb_id']}/{r['ccd']}/{r['domain_chain']}", r["target_domain_id"])
            structures.setdefault(key, r)
    provenance = {}
    for row in ledger.query():
        if row["provenance_kind"] == "chembl_activity_id":
            source = by_ref.get(("chembl", row["provenance_ref"]))
            if source is not None:
                provenance[row["id"]] = {"kind": "bioactivity", "source": "chembl", "source_record_id": source["source_record_id"], "record": source}
        elif row["provenance_kind"] == "pdb_id":
            source = structures.get((row["provenance_ref"], row["target_domain_id"]))
            if source is not None:
                provenance[row["id"]] = {"kind": "structure", "source": "pdb", "source_record_id": row["provenance_ref"], "record": source}
    counts["traced_ledger_rows"] = len(provenance)
    verify_pins(root, pins)
    return Materialization(dict(sorted(pins.items())), dict(sorted(counts.items())), provenance, {"max_bioactivity_records": max_bioactivity_records, "max_structure_records": max_structure_records, "run_id": run_id})
