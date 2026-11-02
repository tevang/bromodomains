"""Committed per-source stores of the bioactivity-db-mining capability.

Per-(source, target) committed store layout (design decision 2,
amended 2026-11-01 — the single-file layout totalled 425MB and
``chembl.jsonl`` alone 293MB, over GitHub's 100MB push limit; the
AUDIT CONTENT is unchanged, only the on-disk layout is sharded):
``data/bioactivity/<source>/<accession>.jsonl`` per target, split into
deterministic ``<accession>.<NNN>.jsonl`` parts when a target file
would exceed :data:`MAX_SHARD_BYTES`, plus a small checked-in
``<source>/manifest.json`` (per-target file list, record counts,
retrieval dates — and, for PubChem, the durable ``truncated_aids``
census of scale-excluded assays, review round 1 F13, plus the durable
``failed_aids`` census of per-AID retrieval failures, review round 3
G3 — a failed AID's rows legitimately drop out of the re-compiled
store, and the manifest census is what makes that durable-store shrink
auditable from the committed artefacts). One JSONL record
per (source, source_record_id),
holding EVERY mined record: written, rejected (with reason), or
ledger-skipped (with reason). Each record carries retrieval date,
source and target/organism linkage, verbatim assay metadata and
reported value/relation/units, the source licence string (design
decision 9), the normalised pActivity or the rejection reason, the
ledger outcome (``ledger_status``), and the rule-fingerprint token
(structure-mining precedent).

Stores are compiled from per-(source, target) JSONL work shards
(per-shard idempotency; full refresh is resumable and
fingerprint-gated — the H1 lesson: a shard whose fingerprint is stale
can never silently compile) and written atomically (mkstemp +
``os.replace``, 0644 — the archived write-safety discipline). Writes
fail atomically listing every violation (the ledger's
``validate_row`` convention). Mining reports (``mining_report_*.json``)
are gitignored, as for structure mining.
"""

from __future__ import annotations

import json
import os
import re
import tempfile
from collections.abc import Iterable, Mapping
from pathlib import Path

from bromodomain_triage.targets.model import TARGET_DOMAIN_ID_RE  # noqa: F401  (shared identity re)

from .errors import StoreValidationError
from .pactivity import RELATIONS

#: Default committed store locations (paths are configurable).
DEFAULT_STORE_DIR = Path("data/bioactivity")

#: Default shard/work directory (git-ignorable; committed stores are
#: compiled from these shards, design decision 9 of structure mining).
DEFAULT_WORK_DIR = Path("data/bioactivity/.work")

#: On-disk schema version of the stores.
STORE_SCHEMA_VERSION = 1

SOURCES = ("chembl", "pubchem", "bindingdb")

#: Maximum bytes of one committed per-target shard file: a target whose
#: payload would exceed this is split into deterministic sequential
#: ``<accession>.<NNN>.jsonl`` parts (64 MiB leaves ample headroom under
#: GitHub's 100 MB per-file push limit — the rationale for the amended
#: layout, design decision 2).
MAX_SHARD_BYTES = 64 * 1024 * 1024

#: Manifest filename inside each per-source store directory.
MANIFEST_NAME = "manifest.json"


def store_path(source: str, store_dir: str | Path = DEFAULT_STORE_DIR) -> Path:
    """Committed store DIRECTORY of one source (per-target shards +
    manifest; design decision 2 as amended 2026-11-01)."""
    if source not in SOURCES:
        raise StoreValidationError(
            f"unknown source {source!r} (allowed: {', '.join(SOURCES)})"
        )
    return Path(store_dir) / source


#: Pinned per-source licence strings recorded on every store record
#: (design decision 9; source-cited per openspec/project.md).
LICENCES = {
    "chembl": (
        "ChEMBL data is made available on a Creative Commons"
        " Attribution-Share Alike 3.0 Unported License (CC-BY-SA-3.0,"
        " www.ebi.ac.uk/chembl/about)"
    ),
    "pubchem": (
        "PubChem data per NCBI/NLM policy: US Government content is in"
        " the public domain with acknowledgment requested; deposited"
        " records may carry depositor terms"
        " (www.ncbi.nlm.nih.gov/home/about/policies)"
    ),
    "bindingdb": (
        "BindingDB: data curated by BindingDB staff under CC-BY-3.0-US;"
        " ChEMBL-imported data under CC-BY-SA-3.0; cite Liu et al.,"
        " Nucleic Acids Res. 53:D1633-D1644 (2025)"
        " (www.bindingdb.org/rwd/bind/info.jsp)"
    ),
}

#: Source-organism organisms must be non-empty on every row (spec:
#: "Organism coverage" — the source organism is recorded on every row).
_ACCESSION_RE = re.compile(r"^[A-Z0-9]+(-[0-9]+)?$")
_DATE_RE = re.compile(r"^[0-9]{4}-[0-9]{2}-[0-9]{2}$")
_SOURCE_TARGET_REF_RE = re.compile(r"^(%s):.+$" % "|".join(SOURCES))
_CLASSIFICATIONS = ("active", "inactive", "inconclusive", "probe", "unspecified")
_BASES = ("molar_conversion", "pre_normalised")
_REJECTION_RE = re.compile(
    r"^(missing_value|missing_unit"
    r"|unknown_relation:.{1,60}"
    r"|non_molar_unit:.{1,60}"
    r"|conflicting_type_unit:.{1,60}/.{1,60}"
    r"|unparsable_value:.{1,60})$"
)
_SKIPPED_REASONS = (
    "classification_no_threshold",
    # F7 (review round 1): a value-carrying record whose relation bound
    # certifies no definitive call under the call rule — distinct from
    # "no stated cutoff anywhere" so the census never conflates them.
    "no_definitive_call",
    "no_smiles",
    "uncuratable_smiles",
    "already_ledgered",
    # F2 (review round 1): the assertion's ledger row(s) are superseded
    # (e.g. a human correction) — never resurrected by a routine re-run.
    "superseded",
    # F12 (review round 1): the record's accession is not in the curated
    # seed — a store-retained skip, never a pseudo-rejection (a
    # ``rejected:`` status must equal ``rejected:<rejection_reason>``).
    "unseeded_accession",
    # F6 (review round 1): the run mined with ``write_ledger=False`` —
    # the store-retained status of records no ledger writer audited.
    "ledger_disabled",
)

_RECORD_FIELDS = frozenset(
    {
        "schema_version",
        "source",
        "source_record_id",
        "retrieval_date",
        "retrieved_at",
        "licence",
        "target_accession",
        "organism",
        "target_protein_name",
        "source_target_ref",
        "assay_id",
        "assay_type",
        "assay_description",
        "doc_ref",
        "compound_ref",
        "smiles",
        "reported_type",
        "reported_value",
        "reported_relation",
        "reported_units",
        "reported_pchembl",
        "reported_comment",
        "classification",
        "normalised_pactivity",
        "pactivity_basis",
        "rejection_reason",
        "ledger_status",
        "miner",
    }
)


def validate_record(record: Mapping[str, object]) -> list[str]:
    """Write-path validation of one mined bioactivity record.

    Pure function returning human-readable violations (empty = valid);
    store writes collect violations for the whole batch and fail
    atomically (same discipline as ``structures.store.validate_record``).
    """
    violations: list[str] = []
    if not isinstance(record, Mapping):
        return ["record must be a mapping"]
    unknown = sorted(set(record) - _RECORD_FIELDS)
    if unknown:
        violations.append(f"unknown field(s): {', '.join(unknown)}")
    if record.get("schema_version") != STORE_SCHEMA_VERSION:
        violations.append(
            f"schema_version must be {STORE_SCHEMA_VERSION}, got"
            f" {record.get('schema_version')!r}"
        )
    source = record.get("source")
    if source not in SOURCES:
        violations.append(f"source must be one of {SOURCES}, got {source!r}")
        source = None
    if source is not None and record.get("licence") != LICENCES[source]:
        violations.append(
            f"licence: must be the pinned {source} licence string"
            f" (design decision 9), got {record.get('licence')!r}"
        )
    for field_ in (
        "source_record_id",
        "retrieved_at",
        "licence",
        "organism",
        "target_protein_name",
        "assay_id",
        "compound_ref",
        "miner",
    ):
        value = record.get(field_)
        if not (isinstance(value, str) and value.strip()):
            violations.append(f"{field_}: must be a non-empty string")
    retrieval_date = record.get("retrieval_date")
    if not (isinstance(retrieval_date, str) and _DATE_RE.match(retrieval_date)):
        violations.append(
            f"retrieval_date: expected YYYY-MM-DD, got {retrieval_date!r}"
        )
    accession = record.get("target_accession")
    if not (isinstance(accession, str) and _ACCESSION_RE.match(accession)):
        violations.append(
            f"target_accession: expected a UniProt accession, got {accession!r}"
        )
    source_target_ref = record.get("source_target_ref")
    if not (
        isinstance(source_target_ref, str)
        and _SOURCE_TARGET_REF_RE.match(source_target_ref)
    ):
        violations.append(
            f"source_target_ref: expected '<source>:<source id>', got"
            f" {source_target_ref!r}"
        )
    elif source is not None and not source_target_ref.startswith(f"{source}:"):
        violations.append(
            f"source_target_ref: must start with '{source}:', got"
            f" {source_target_ref!r}"
        )
    for field_ in (
        "assay_type",
        "assay_description",
        "doc_ref",
        "reported_type",
        "reported_value",
        "reported_units",
        "reported_pchembl",
        "reported_comment",
    ):
        value = record.get(field_)
        if value is not None and not isinstance(value, str):
            violations.append(
                f"{field_}: must be a string or null, got {value!r}"
            )
    smiles = record.get("smiles")
    if smiles is not None and not (isinstance(smiles, str) and smiles.strip()):
        violations.append("smiles: must be a non-empty string or null")
    relation = record.get("reported_relation")
    if relation is not None and relation not in RELATIONS:
        violations.append(
            f"reported_relation: unrecognised value {relation!r}"
            f" (allowed: {sorted(RELATIONS)} or null)"
        )
    classification = record.get("classification")
    if classification is not None and classification not in _CLASSIFICATIONS:
        violations.append(
            f"classification: unrecognised value {classification!r}"
            f" (allowed: {list(_CLASSIFICATIONS)} or null)"
        )
    pactivity = record.get("normalised_pactivity")
    if pactivity is not None and not (
        isinstance(pactivity, (int, float))
        and not isinstance(pactivity, bool)
        and pactivity == pactivity  # NaN guard
    ):
        violations.append(
            f"normalised_pactivity: must be a finite number or null,"
            f" got {pactivity!r}"
        )
    basis = record.get("pactivity_basis")
    rejection = record.get("rejection_reason")
    if pactivity is not None:
        if basis not in _BASES:
            violations.append(
                f"pactivity_basis: must be one of {_BASES} when"
                f" normalised_pactivity is set, got {basis!r}"
            )
        if rejection is not None:
            violations.append(
                "rejection_reason: must be null when normalised_pactivity"
                " is set"
            )
    else:
        if basis is not None:
            violations.append(
                "pactivity_basis: must be null when normalised_pactivity"
                " is null"
            )
        if not (isinstance(rejection, str) and _REJECTION_RE.match(rejection)):
            violations.append(
                f"rejection_reason: required (machine-readable reason)"
                f" when normalised_pactivity is null, got {rejection!r}"
            )
    ledger_status = record.get("ledger_status")
    written = ledger_status == "written"
    skipped = isinstance(ledger_status, str) and any(
        ledger_status == f"skipped:{reason}" for reason in _SKIPPED_REASONS
    )
    rejected = (
        isinstance(ledger_status, str)
        and ledger_status == f"rejected:{rejection}"
        and rejection is not None
    )
    if not (written or skipped or rejected):
        violations.append(
            f"ledger_status: must be 'written', 'skipped:<{'|'.join(_SKIPPED_REASONS)}>',"
            f" or 'rejected:<rejection_reason>', got {ledger_status!r}"
        )
    if written and (pactivity is None or smiles is None):
        violations.append(
            "ledger_status: 'written' requires a normalised pActivity and"
            " a SMILES"
        )
    # The decision-4 triad is exact: classification-only records (nothing
    # measurable — ``missing_value``) are store-retained as
    # ``skipped:classification_no_threshold``, never "rejected"; anything
    # else unresolvable is a hard rejection with its own reason.
    if rejection == "missing_value" and ledger_status != (
        "skipped:classification_no_threshold"
    ):
        violations.append(
            "classification-only records (rejection_reason="
            " 'missing_value') must be ledger_status"
            f" 'skipped:classification_no_threshold', got {ledger_status!r}"
        )
    if rejected and rejection == "missing_value":
        violations.append(
            "'rejected:missing_value' is not a valid status — classification-"
            "only records use 'skipped:classification_no_threshold'"
        )
    # Every record must assert SOMETHING measurable or classifiable —
    # a bare compound/target pair with no reported content is not data.
    if (
        record.get("reported_value") is None
        and record.get("reported_comment") is None
        and record.get("reported_pchembl") is None
    ):
        violations.append(
            "record must carry at least one of reported_value,"
            " reported_comment or reported_pchembl"
        )
    return violations


def validate_records(records: Iterable[Mapping[str, object]]) -> list[str]:
    """Violations over a batch, each prefixed with its record index."""
    violations: list[str] = []
    seen_keys: set[str] = set()
    for i, record in enumerate(records):
        violations.extend(f"record {i}: {v}" for v in validate_record(record))
        key = str(record.get("source_record_id"))
        if key in seen_keys:
            violations.append(
                f"record {i}: duplicate source_record_id {key!r}"
            )
        seen_keys.add(key)
    return violations


def _write_atomic(path: Path, payload: str) -> None:
    """Serialise ``payload`` to ``path`` atomically (0644).

    mkstemp in the target directory + ``os.replace``; the temporary file
    is normalised to the committed mode before replacing, and a failed
    write leaves no temporary file behind (archived write-safety
    discipline, review rounds 3/4 H1/J2 of earlier capabilities).
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=path.parent, prefix=f"{path.name}.", suffix=".tmp"
    )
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


def _shard_names(accession: str, n_parts: int) -> list[str]:
    """Deterministic shard filenames of one target accession."""
    if n_parts == 1:
        return [f"{accession}.jsonl"]
    return [f"{accession}.{i + 1:03d}.jsonl" for i in range(n_parts)]


def compile_store(
    records: Iterable[Mapping[str, object]],
    path: str | Path,
    *,
    truncated_aids: Iterable[Mapping[str, object]] | None = None,
    failed_aids: Iterable[Mapping[str, object]] | None = None,
) -> int:
    """Validate and atomically write one source's store DIRECTORY;
    return the record count.

    Records are sorted by ``(target_accession, assay_id,
    source_record_id)`` for a reviewable, deterministic diff and
    written as one ``<accession>.jsonl`` shard per target — split into
    sequential ``<accession>.<NNN>.jsonl`` parts (chunks over the sorted
    records, deterministically) whenever a target's payload exceeds
    :data:`MAX_SHARD_BYTES` — plus a checked-in ``manifest.json`` whose
    per-target file lists, record counts and retrieval dates are derived
    from the records alone (no wall clock: a re-compile from identical
    records is byte-identical). ANY validation violation rejects the
    whole write (nothing is replaced); stale ``*.jsonl`` files not part
    of this compile are removed, so re-compiles are idempotent.

    ``truncated_aids`` (PubChem, review round 1 F13) is the durable
    census of assays EXCLUDED by the scale policy
    (:data:`pubchem.PUBCHEM_MAX_ROWS_PER_AID`) — carried verbatim
    (``aid``, ``name``, ``sid_count_all``, ``accession``) into the
    manifest so the committed artefacts record what was NOT pulled;
    it is derived from the shard metas, so re-compiles over the same
    shards stay byte-identical.

    ``failed_aids`` (PubChem, review round 3 G3) is the durable census
    of assays whose detail endpoints FAILED per-AID (withdrawn or
    superseded AIDs retained in the target's AID list): the target is
    mined per-AID-tolerant by design (its healthy AIDs still compile),
    so the failed AID's rows drop out of the re-compiled store — the
    manifest entries (``aid``, ``accession``, ``retrieval_date``,
    ``reason``, all derived from the shard metas) are what keep that
    durable-store shrink auditable from the committed artefacts alone,
    not only from the gitignored mining report.
    """
    records = list(records)
    violations = validate_records(records)
    if violations:
        raise StoreValidationError(
            "store compile rejected; nothing written:\n"
            + "\n".join(f"- {v}" for v in violations)
        )
    records.sort(
        key=lambda r: (
            str(r["target_accession"]),
            str(r["assay_id"]),
            str(r["source_record_id"]),
        )
    )
    store_dir = Path(path)
    targets: dict[str, list[Mapping[str, object]]] = {}
    for record in records:
        targets.setdefault(str(record["target_accession"]), []).append(record)
    expected: set[str] = set()
    manifest_targets: dict[str, object] = {}
    for accession in sorted(targets):
        group = targets[accession]
        parts: list[str] = []
        current: list[str] = []
        current_bytes = 0
        for record in group:
            line = json.dumps(record, sort_keys=True) + "\n"
            line_bytes = len(line.encode("utf-8"))
            if current and current_bytes + line_bytes > MAX_SHARD_BYTES:
                parts.append("".join(current))
                current = []
                current_bytes = 0
            current.append(line)
            current_bytes += line_bytes
        if current:
            parts.append("".join(current))
        names = _shard_names(accession, len(parts))
        for name, payload in zip(names, parts):
            _write_atomic(store_dir / name, payload)
        expected.update(names)
        manifest_targets[accession] = {
            "files": names,
            "n_records": len(group),
            "retrieval_dates": sorted(
                {str(record["retrieval_date"]) for record in group}
            ),
        }
    store_dir.mkdir(parents=True, exist_ok=True)
    for stale in store_dir.glob("*.jsonl"):
        if stale.name not in expected:
            stale.unlink()
    manifest = {
        "schema_version": STORE_SCHEMA_VERSION,
        "layout": "per-target-jsonl-v1",
        "sources": sorted({str(record["source"]) for record in records}),
        "max_shard_bytes": MAX_SHARD_BYTES,
        "n_records": len(records),
        "n_targets": len(manifest_targets),
        "targets": manifest_targets,
    }
    truncations = [dict(item) for item in (truncated_aids or [])]
    if truncations:
        # Durable exclusion census (F13): sorted for byte-determinism.
        truncations.sort(
            key=lambda item: (
                int(item["aid"]), str(item.get("accession") or "")
            )
        )
        manifest["truncated_aids"] = truncations
    failures = [dict(item) for item in (failed_aids or [])]
    if failures:
        # Durable per-AID failure census (G3): sorted for byte-determinism.
        failures.sort(
            key=lambda item: (
                int(item["aid"]), str(item.get("accession") or "")
            )
        )
        manifest["failed_aids"] = failures
    _write_atomic(
        store_dir / MANIFEST_NAME,
        json.dumps(manifest, indent=1, sort_keys=True) + "\n",
    )
    return len(records)


def read_records(path: str | Path) -> list[dict]:
    """Load and validate a committed bioactivity store.

    ``path`` is either one source's store DIRECTORY (the committed
    per-(source, target) layout: every ``*.jsonl`` shard read in sorted
    filename order, cross-checked against ``manifest.json`` when
    present) or a single JSONL file (synthetic single-file stores in
    tests).
    """
    path = Path(path)
    if path.is_dir():
        files = sorted(path.glob("*.jsonl"))
        if not files:
            raise StoreValidationError(
                f"{path}: store directory holds no *.jsonl shards"
            )
    else:
        files = [path]
    records: list[dict] = []
    for file in files:
        with open(file, encoding="utf-8") as handle:
            for i, line in enumerate(handle, start=1):
                line = line.strip()
                if not line:
                    continue
                try:
                    record = json.loads(line)
                except json.JSONDecodeError as exc:
                    raise StoreValidationError(
                        f"{file}: line {i} is not valid JSON: {exc}"
                    ) from exc
                records.append(record)
    violations = validate_records(records)
    if violations:
        raise StoreValidationError(
            f"{path}: committed store failed validation:\n"
            + "\n".join(f"- {v}" for v in violations)
        )
    if path.is_dir():
        manifest_file = path / MANIFEST_NAME
        if manifest_file.exists():
            manifest = json.loads(manifest_file.read_text(encoding="utf-8"))
            violations = _verify_manifest(path, manifest, files, records)
            if violations:
                raise StoreValidationError(
                    f"{path}: committed store failed manifest"
                    " verification:\n"
                    + "\n".join(f"- {v}" for v in violations)
                )
    return records


def _verify_manifest(
    path: Path,
    manifest: Mapping[str, object],
    files: list[Path],
    records: list[dict],
) -> list[str]:
    """Cross-check one store DIRECTORY against its ``manifest.json``.

    Beyond the global record census, verify the PER-TARGET entries the
    compile wrote (review round 1, F10): the manifest's target set must
    equal the on-disk ``<accession>`` shard owners exactly, each
    target's declared file list must exist with no stale extras, and
    each target's declared ``n_records`` must equal the records actually
    read from its files — a stale extra shard can no longer pass just
    because the global total coincides.
    """
    violations: list[str] = []
    if manifest.get("n_records") != len(records):
        violations.append(
            f"manifest census {manifest.get('n_records')}"
            f" != {len(records)} records read from shards"
        )
    targets = manifest.get("targets")
    if not isinstance(targets, Mapping):
        violations.append("manifest lacks a per-target 'targets' table")
        return violations
    disk_files = {file.name for file in files}
    manifest_files: set[str] = set()
    per_target_counts: dict[str, int] = {}
    for accession, entry in sorted(targets.items()):
        names = None
        declared = None
        if isinstance(entry, Mapping):
            names = entry.get("files")
            declared = entry.get("n_records")
        if not isinstance(names, list) or not all(
            isinstance(name, str) for name in names
        ):
            violations.append(
                f"manifest target {accession}: 'files' must be a list of"
                f" shard filenames, got {names!r}"
            )
            continue
        duplicates = sorted({n for n in names if names.count(n) > 1})
        if duplicates:
            violations.append(
                f"manifest target {accession}: 'files' lists shard(s)"
                f" twice: {', '.join(duplicates)}"
            )
        missing = [name for name in names if name not in disk_files]
        if missing:
            violations.append(
                f"manifest target {accession}: shard file(s) missing on"
                f" disk: {', '.join(missing)}"
            )
        unexpected = sorted(name for name in names if not name.startswith(
            f"{accession}."
        ))
        if unexpected:
            violations.append(
                f"manifest target {accession}: shard filename(s) not in"
                f" its namespace: {', '.join(unexpected)}"
            )
        manifest_files.update(names)
    counts = {
        accession: sum(1 for r in records if r.get("target_accession") == accession)
        for accession in targets
    }
    for accession, entry in sorted(targets.items()):
        declared = entry.get("n_records") if isinstance(entry, Mapping) else None
        actual = counts[accession]
        if declared != actual:
            violations.append(
                f"manifest target {accession}: declared n_records"
                f" {declared} != {actual} records read for that target"
            )
    extra = sorted(disk_files - manifest_files)
    if extra:
        violations.append(
            f"stale shard file(s) on disk not listed in the manifest:"
            f" {', '.join(extra)}"
        )
    return violations
