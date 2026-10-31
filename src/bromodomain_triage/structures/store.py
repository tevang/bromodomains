"""Committed stores of the structure-evidence-mining capability.

Two small, text-only, committed stores (design Goals — coordinates and
mmCIF files are NEVER committed):

1. ``data/structures/structure_evidence.jsonl`` — one mined record per
   (entry, ligand instance), retained AND excluded alike, with the
   exclusion reason retained on excluded records (decision 2: exclusion
   is a flag, never a filter).
2. ``data/structures/exact_lookup_cache.json`` — graph-exact lookup
   results per standardised compound with retrieval date and egress
   provenance (decision 8), so triage and the validation harness replay
   offline.

Both are written atomically (temporary file in the target directory +
``os.replace``, mode normalised to 0644 — the same write-safety
discipline as the target seed builder) and validated on write
(fail-atomically listing every violation, the ledger's
``validate_row`` convention). The mined store is compiled from per-entry
JSONL shards (decision 9: alphabetical, idempotent per entry, resumable);
re-mining an entry replaces exactly that entry's records.
"""

from __future__ import annotations

import json
import os
import re
import tempfile
from collections.abc import Iterable, Mapping
from pathlib import Path

from bromodomain_triage.targets.model import TARGET_DOMAIN_ID_RE

from .errors import StoreValidationError

#: Default committed store locations (paths are configurable).
DEFAULT_STORE_PATH = Path("data/structures/structure_evidence.jsonl")
DEFAULT_CACHE_PATH = Path("data/structures/exact_lookup_cache.json")

#: On-disk schema versions of the two stores.
STORE_SCHEMA_VERSION = 1
CACHE_SCHEMA_VERSION = 1

_PDB_ID_RE = re.compile(r"^[0-9][A-Z0-9]{3}$")
_EXCLUSION_RE = re.compile(r"^(list|cofactor|heavy_atom_floor):")
_DATE_RE = re.compile(r"^[0-9]{4}-[0-9]{2}-[0-9]{2}$")
_INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
#: Isoform-qualified accessions from struct_ref_seq (``P51532-4``) are
#: recorded verbatim in the skip reason — they must NOT be collapsed to
#: the canonical accession (isoform numbering differs from canonical,
#: decision 4), so such chains are classified unseeded.
_SKIP_RE = re.compile(
    r"^(no_polymer_contact|no_uniprot_mapping|insertion_coded_chain"
    r"|unseeded_uniprot:[A-Z0-9]+(-[0-9]+)?|no_domain_contact)$"
)

_RECORD_FIELDS = frozenset(
    {
        "schema_version",
        "pdb_id",
        "ccd",
        "ligand_instance",
        "entity_id",
        "retained",
        "exclusion_reason",
        "heavy_atom_count",
        "smiles",
        "title",
        "campaign",
        "campaign_basis",
        "domain_chain",
        "domain_chain_label",
        "uniprot_accession",
        "target_domain_id",
        "contact_residues",
        "contact_count",
        "contacts_kac_asn",
        "kac_asn_position",
        "kac_asn_basis",
        "skip_reason",
        "retrieval_date",
        "retrieved_at",
        "miner",
    }
)

_LABEL_VALUES = ("bromodomain", "non-bromodomain")
_LABEL_BASIS = "pfam_membership"


def validate_record(record: Mapping[str, object]) -> list[str]:
    """Write-path validation of one mined-evidence record.

    Pure function returning human-readable violations (empty = valid);
    store writes collect violations for the whole batch and fail
    atomically (same discipline as ``ledger.validation.validate_row``).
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
    pdb_id = record.get("pdb_id")
    if not (isinstance(pdb_id, str) and _PDB_ID_RE.match(pdb_id)):
        violations.append(f"pdb_id: expected 4-char PDB id, got {pdb_id!r}")
    for field_ in ("ccd", "ligand_instance", "retrieval_date"):
        value = record.get(field_)
        if not (isinstance(value, str) and value.strip()):
            violations.append(f"{field_}: must be a non-empty string")
    retrieval_date = record.get("retrieval_date")
    if isinstance(retrieval_date, str) and not _DATE_RE.match(retrieval_date):
        violations.append("retrieval_date: expected YYYY-MM-DD")
    for field_ in ("entity_id", "title", "retrieved_at", "miner"):
        value = record.get(field_)
        if not isinstance(value, str):
            violations.append(f"{field_}: must be a string, got {value!r}")
    if not isinstance(record.get("heavy_atom_count"), int) or (
        isinstance(record.get("heavy_atom_count"), int)
        and record["heavy_atom_count"] < 0
    ):
        violations.append("heavy_atom_count: must be an integer >= 0")
    retained = record.get("retained")
    if not isinstance(retained, bool):
        violations.append(f"retained: must be a boolean, got {retained!r}")
        retained = False
    exclusion_reason = record.get("exclusion_reason")
    if retained:
        if exclusion_reason is not None:
            violations.append(
                "exclusion_reason: must be null on retained records"
            )
    elif not (isinstance(exclusion_reason, str) and _EXCLUSION_RE.match(exclusion_reason)):
        violations.append(
            "exclusion_reason: excluded records must record the reason as"
            " list:<CCD>, cofactor:<CCD> or heavy_atom_floor:<n>"
        )
    smiles = record.get("smiles")
    if smiles is not None and not (isinstance(smiles, str) and smiles.strip()):
        violations.append("smiles: must be a non-empty string or null")
    for field_ in ("campaign", "campaign_basis", "domain_chain",
                   "domain_chain_label", "uniprot_accession"):
        value = record.get(field_)
        if value is not None and not isinstance(value, str):
            violations.append(f"{field_}: must be a string or null, got {value!r}")
    if (record.get("campaign") is None) != (record.get("campaign_basis") is None):
        violations.append("campaign/campaign_basis: must be set together")
    target_domain_id = record.get("target_domain_id")
    if target_domain_id is not None and not (
        isinstance(target_domain_id, str) and TARGET_DOMAIN_ID_RE.match(target_domain_id)
    ):
        violations.append(
            f"target_domain_id: invalid format {target_domain_id!r}"
            " (expected <UniProt>:<start>-<end>)"
        )
    contacts = record.get("contact_residues")
    contact_count = record.get("contact_count")
    if retained:
        if not (
            isinstance(contacts, list)
            and all(isinstance(x, int) and x > 0 for x in contacts)
            and contacts == sorted(contacts)
        ):
            violations.append(
                "contact_residues: retained records must carry a sorted"
                " list of positive UniProt positions (empty when no contacts)"
            )
        if not (isinstance(contact_count, int) and contact_count == len(contacts or [])):
            violations.append("contact_count: must equal len(contact_residues)")
        if record.get("contacts_kac_asn") is not None and not isinstance(
            record.get("contacts_kac_asn"), bool
        ):
            violations.append("contacts_kac_asn: must be a boolean or null")
        if record.get("kac_asn_position") is not None and not (
            isinstance(record.get("kac_asn_position"), int)
            and record["kac_asn_position"] > 0
        ):
            violations.append("kac_asn_position: must be a positive int or null")
        if record.get("kac_asn_position") is not None and not isinstance(
            record.get("kac_asn_basis"), str
        ):
            violations.append("kac_asn_basis: required when kac_asn_position is set")
        if target_domain_id is not None:
            if record.get("uniprot_accession") is None:
                violations.append("uniprot_accession: required when a domain resolved")
        elif not record.get("skip_reason"):
            violations.append(
                "skip_reason: required on retained records without a"
                " resolved target domain"
            )
        skip_reason = record.get("skip_reason")
        if skip_reason is not None and not (
            isinstance(skip_reason, str) and _SKIP_RE.match(skip_reason)
        ):
            violations.append(
                f"skip_reason: unrecognised value {skip_reason!r}"
                " (allowed: no_polymer_contact, no_uniprot_mapping,"
                " insertion_coded_chain, unseeded_uniprot:<ACC[-N]>,"
                " no_domain_contact)"
            )
    else:
        for field_ in ("contact_residues", "contact_count", "contacts_kac_asn",
                       "kac_asn_position", "kac_asn_basis", "target_domain_id",
                       "uniprot_accession", "domain_chain", "domain_chain_label",
                       "skip_reason"):
            if record.get(field_) is not None:
                violations.append(
                    f"{field_}: must be null on excluded records"
                )
    return violations


def _write_atomic(path: Path, payload: str) -> None:
    """Serialise ``payload`` to ``path`` atomically (0644).

    mkstemp in the target directory + ``os.replace``; the temporary file
    is normalised to the committed mode before replacing, and a failed
    write leaves no temporary file behind (archived write-safety
    discipline of the target seed builder, review rounds 3/4 H1/J2).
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


def validate_records(records: Iterable[Mapping[str, object]]) -> list[str]:
    """Violations over a batch, each prefixed with its record index."""
    violations: list[str] = []
    seen_keys: set[tuple[str, str]] = set()
    for i, record in enumerate(records):
        violations.extend(f"record {i}: {v}" for v in validate_record(record))
        key = (str(record.get("pdb_id")), str(record.get("ligand_instance")))
        if key in seen_keys:
            violations.append(f"record {i}: duplicate (pdb_id, ligand_instance) {key}")
        seen_keys.add(key)
    return violations


def compile_store(
    records: Iterable[Mapping[str, object]], path: str | Path = DEFAULT_STORE_PATH
) -> int:
    """Validate and atomically write the mined store; return record count.

    Records are sorted by ``(pdb_id, ligand_instance)`` for a reviewable,
    deterministic diff; ANY validation violation rejects the whole write
    (the committed store is never partially replaced).
    """
    records = list(records)
    violations = validate_records(records)
    if violations:
        raise StoreValidationError(
            "store compile rejected; nothing written:\n"
            + "\n".join(f"- {v}" for v in violations)
        )
    records.sort(key=lambda r: (str(r["pdb_id"]), str(r["ligand_instance"])))
    payload = "".join(
        json.dumps(record, sort_keys=True) + "\n" for record in records
    )
    _write_atomic(Path(path), payload)
    return len(records)


def read_records(path: str | Path = DEFAULT_STORE_PATH) -> list[dict]:
    """Load and validate the committed mined store."""
    records: list[dict] = []
    with open(path, encoding="utf-8") as handle:
        for i, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError as exc:
                raise StoreValidationError(
                    f"{path}: line {i} is not valid JSON: {exc}"
                ) from exc
            records.append(record)
    violations = validate_records(records)
    if violations:
        raise StoreValidationError(
            f"{path}: committed store failed validation:\n"
            + "\n".join(f"- {v}" for v in violations)
        )
    return records


# --- exact-lookup cache -------------------------------------------------

_CACHE_FIELDS = ("schema_version", "lookups")
_LOOKUP_FIELDS = frozenset(
    {
        "compound_id",
        "smiles",
        "query",
        "entries",
        "label_basis",
        "pfam_entries_source",
        "pfam_entries_count",
        "egress",
        "compounds_refused",
        "retrieval_date",
        "refreshed_at",
    }
)
_ENTRY_FIELDS = frozenset({"pdb_id", "label", "label_basis"})


def validate_lookup(compound_id: str, lookup: Mapping[str, object]) -> list[str]:
    """Write-path validation of one exact-lookup cache entry."""
    violations: list[str] = []
    if not isinstance(lookup, Mapping):
        return ["lookup must be a mapping"]
    unknown = sorted(set(lookup) - _LOOKUP_FIELDS)
    if unknown:
        violations.append(f"unknown field(s): {', '.join(unknown)}")
    if not _INCHIKEY_RE.match(str(lookup.get("compound_id", ""))):
        violations.append("compound_id: invalid InChIKey format")
    if lookup.get("compound_id") != compound_id:
        violations.append("lookup key does not match its compound_id")
    if not (isinstance(lookup.get("smiles"), str) and lookup["smiles"].strip()):
        violations.append("smiles: must be a non-empty string")
    if not isinstance(lookup.get("query"), Mapping):
        violations.append("query: must record the issued query parameters")
    entries = lookup.get("entries")
    if not isinstance(entries, list):
        violations.append("entries: must be a list")
        entries = []
    for j, entry in enumerate(entries):
        if not isinstance(entry, Mapping) or set(entry) - _ENTRY_FIELDS:
            violations.append(
                f"entries[{j}]: unknown/absent fields (allowed: pdb_id,"
                " label, label_basis)"
            )
            continue
        if not _PDB_ID_RE.match(str(entry.get("pdb_id", ""))):
            violations.append(f"entries[{j}].pdb_id: expected 4-char PDB id")
        if entry.get("label") not in _LABEL_VALUES:
            violations.append(
                f"entries[{j}].label: must be one of {_LABEL_VALUES}"
            )
        if entry.get("label_basis") != _LABEL_BASIS:
            violations.append(
                f"entries[{j}].label_basis: expected {_LABEL_BASIS!r}"
                " (design decision 3)"
            )
    if lookup.get("label_basis") != _LABEL_BASIS:
        violations.append(f"label_basis: expected {_LABEL_BASIS!r}")
    retrieval_date = lookup.get("retrieval_date")
    if not (isinstance(retrieval_date, str) and _DATE_RE.match(retrieval_date)):
        violations.append("retrieval_date: expected YYYY-MM-DD")
    if not isinstance(lookup.get("refreshed_at"), str):
        violations.append("refreshed_at: must record the refresh timestamp")
    if not (isinstance(lookup.get("egress"), str) and lookup["egress"]):
        violations.append(
            "egress: provenance of the egress decision is required"
            " (design decision 8)"
        )
    refused = lookup.get("compounds_refused")
    if refused is not None and not isinstance(refused, bool):
        violations.append("compounds_refused: must be a boolean or null")
    pfam_entries_count = lookup.get("pfam_entries_count")
    if not (isinstance(pfam_entries_count, int) and pfam_entries_count >= 0):
        violations.append("pfam_entries_count: must be an integer >= 0")
    if not (isinstance(lookup.get("pfam_entries_source"), str) and lookup["pfam_entries_source"]):
        violations.append("pfam_entries_source: required")
    return violations


def load_cache(path: str | Path = DEFAULT_CACHE_PATH) -> dict:
    """Load and validate the committed exact-lookup cache."""
    with open(path, encoding="utf-8") as handle:
        document = json.load(handle)
    if document.get("schema_version") != CACHE_SCHEMA_VERSION:
        raise StoreValidationError(
            f"cache schema_version {document.get('schema_version')!r} not"
            f" supported by this reader ({CACHE_SCHEMA_VERSION})"
        )
    lookups = document.get("lookups")
    if not isinstance(lookups, dict):
        raise StoreValidationError(f"{path}: cache has no 'lookups' object")
    violations = [
        f"{key}: {v}"
        for key, lookup in lookups.items()
        for v in validate_lookup(key, lookup)
    ]
    if violations:
        raise StoreValidationError(
            f"{path}: committed cache failed validation:\n"
            + "\n".join(f"- {v}" for v in violations)
        )
    return document


def read_exact_lookup(
    compound_id: str, path: str | Path = DEFAULT_CACHE_PATH
) -> dict | None:
    """Offline read API used by triage: cached labelled entries or None.

    Never touches the network — the offline check and default pipeline
    runs read ONLY the committed cache (design decision 8).
    """
    if not Path(path).exists():
        return None
    return load_cache(path)["lookups"].get(compound_id)


def write_cache(document: Mapping[str, object], path: str | Path = DEFAULT_CACHE_PATH) -> None:
    """Validate and atomically write the exact-lookup cache document."""
    if document.get("schema_version") != CACHE_SCHEMA_VERSION:
        raise StoreValidationError(
            f"cache schema_version must be {CACHE_SCHEMA_VERSION}"
        )
    lookups = document.get("lookups")
    if not isinstance(lookups, dict):
        raise StoreValidationError("cache document must carry a 'lookups' object")
    violations = [
        f"{key}: {v}"
        for key, lookup in lookups.items()
        for v in validate_lookup(key, lookup)
    ]
    if violations:
        raise StoreValidationError(
            "cache write rejected; nothing written:\n"
            + "\n".join(f"- {v}" for v in violations)
        )
    ordered = {
        "schema_version": CACHE_SCHEMA_VERSION,
        "lookups": {key: lookups[key] for key in sorted(lookups)},
    }
    _write_atomic(
        Path(path), json.dumps(ordered, indent=1, sort_keys=False) + "\n"
    )


def update_cache(
    lookups: Mapping[str, Mapping[str, object]],
    path: str | Path = DEFAULT_CACHE_PATH,
) -> dict:
    """Merge per-compound lookups into the cache and write it atomically.

    Per-compound idempotent: an incoming lookup replaces exactly that
    compound's entry; other compounds' cached entries are preserved
    (the refresh entry point is resumable, design decisions 8-9).
    """
    document: dict
    if Path(path).exists():
        document = load_cache(path)
        merged = dict(document["lookups"])
        merged.update(lookups)
        document = {**document, "lookups": merged}
    else:
        document = {"schema_version": CACHE_SCHEMA_VERSION, "lookups": dict(lookups)}
    write_cache(document, path)
    return document
