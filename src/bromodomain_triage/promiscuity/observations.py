"""Validated, versioned public non-bromodomain observed-binding records."""

from __future__ import annotations

import json
import os
import re
import tempfile
from collections import Counter
from collections.abc import Iterable, Mapping
from pathlib import Path

from rdkit import Chem

from bromodomain_triage.chemistry.standardise import (
    INCHIKEY_RE,
    standardise_structure,
)
from bromodomain_triage.structures.store import load_cache
from bromodomain_triage.targets.model import TARGET_DOMAIN_ID_RE

from .models import PromiscuityValidationError, fingerprint, without_fields

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OBSERVATION_PATH = REPO_ROOT / "data" / "promiscuity" / "observed_binding.jsonl"
DEFAULT_EXACT_LOOKUP_PATH = REPO_ROOT / "data" / "structures" / "exact_lookup_cache.json"
OBSERVATION_SCHEMA_VERSION = 1
TARGET_TAXONOMY_VERSION = 1
RETRIEVAL_DATE = "2026-11-07"

_PDB_RE = re.compile(r"^[0-9][A-Z0-9]{3}$")
_ENTITY_RE = re.compile(r"^[0-9][A-Z0-9]{3}_[1-9][0-9]*$")
_CCD_RE = re.compile(r"^[A-Z0-9]{1,5}$")
_ACCESSION_RE = re.compile(r"^[A-Z0-9]+$")
_SEQUENCE_RE = re.compile(r"^[A-Z]+$")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_DATE_RE = re.compile(r"^[0-9]{4}-[0-9]{2}-[0-9]{2}$")

# This is deliberately a small, explicit local two-level taxonomy, not a
# universal ontology. Labels and group aliases are stable within version 1.
TARGET_CLASSES: dict[str, dict[str, str]] = {
    "viral_non_structural_protein": {
        "name": "Viral non-structural protein",
        "group_id": "viral_non_structural_protein",
        "group_name": "Viral non-structural protein",
    },
    "tubulin_tyrosine_ligase": {
        "name": "Tubulin-tyrosine ligase",
        "group_id": "tubulin_tyrosine_ligase",
        "group_name": "Tubulin-tyrosine ligase",
    },
    "rho_guanine_nucleotide_exchange_factor": {
        "name": "Rho guanine nucleotide exchange factor",
        "group_id": "rho_gef",
        "group_name": "Rho guanine nucleotide exchange factor",
    },
    "e3_ubiquitin_protein_ligase": {
        "name": "E3 ubiquitin-protein ligase",
        "group_id": "e3_ligase",
        "group_name": "E3 ubiquitin-protein ligase",
    },
    "viral_nucleoprotein": {
        "name": "Viral nucleoprotein",
        "group_id": "viral_nucleoprotein",
        "group_name": "Viral nucleoprotein",
    },
    "adp_sugar_pyrophosphatase": {
        "name": "ADP-sugar pyrophosphatase",
        "group_id": "nudix_hydrolase",
        "group_name": "NUDIX hydrolase",
    },
    "viral_2a_protease": {
        "name": "Viral 2A protease",
        "group_id": "viral_cysteine_protease",
        "group_name": "Viral cysteine protease",
    },
    "viral_rna_dependent_rna_polymerase": {
        "name": "Viral RNA-dependent RNA polymerase",
        "group_id": "viral_rna_polymerase",
        "group_name": "Viral RNA polymerase",
    },
    "parp_macrodomain": {
        "name": "PARP macrodomain",
        "group_id": "parp_macrodomain",
        "group_name": "PARP macrodomain",
    },
    "t_box_transcription_factor": {
        "name": "T-box transcription factor",
        "group_id": "t_box_transcription_factor",
        "group_name": "T-box transcription factor",
    },
    "jmjc_histone_demethylase": {
        "name": "JmjC histone demethylase",
        "group_id": "jmjc_histone_demethylase",
        "group_name": "JmjC histone demethylase",
    },
    "viral_serine_protease": {
        "name": "Viral serine protease",
        "group_id": "viral_serine_protease",
        "group_name": "Viral serine protease",
    },
    "oxoglutarate_dehydrogenase_e1": {
        "name": "2-oxoglutarate dehydrogenase E1 component",
        "group_id": "oxoglutarate_dehydrogenase_e1",
        "group_name": "2-oxoglutarate dehydrogenase E1 component",
    },
    "acyl_carrier_protein_thioesterase": {
        "name": "Acyl-carrier-protein thioesterase",
        "group_id": "acyl_carrier_protein_thioesterase",
        "group_name": "Acyl-carrier-protein thioesterase",
    },
}

DATA_USE_TERMS = {
    "pdb_ccd": {
        "licence": "CC0-1.0",
        "attribution": "RCSB Protein Data Bank and PDB Chemical Component Dictionary",
        "policy_url": "https://www.rcsb.org/pages/policies",
    },
    "sifts_uniprot": {
        "attribution": "SIFTS (EMBL-EBI) integrated RCSB polymer-entity alignment; UniProt",
        "terms": "Integrated-resource provider terms apply; integrated SIFTS metadata is not relabelled wholly CC0.",
        "provider_url": "https://www.ebi.ac.uk/pdbe/docs/sifts/",
        "terms_url": "https://www.ebi.ac.uk/about/terms-of-use",
        "uniprot_terms_url": "https://www.uniprot.org/help/license",
    },
}

_FIELDS = frozenset(
    {
        "schema_version",
        "observation_id",
        "observation_hash",
        "compound_id",
        "source_smiles",
        "pdb_id",
        "ccd",
        "ccd_name",
        "ccd_inchikey",
        "ccd_smiles",
        "title",
        "nonpolymer_entity_id",
        "polymer_entity_id",
        "nonpolymer_auth_chains",
        "polymer_auth_chains",
        "polymer_entity_description",
        "deposited_entity_sequence",
        "uniprot_accession",
        "target_start",
        "target_end",
        "target_domain_id",
        "target_sequence",
        "alignment_provenance_source",
        "reference_database_name",
        "entity_beg_seq_id",
        "ref_beg_seq_id",
        "alignment_length",
        "taxonomy_version",
        "target_class_id",
        "target_class_name",
        "unrelated_group_id",
        "unrelated_group_name",
        "selection_rationale",
        "selection_basis",
        "retrieval_date",
        "source_fingerprints",
        "data_use_terms",
    }
)


def observation_key(record: Mapping[str, object]) -> tuple[str, str, str, str, str]:
    return tuple(str(record[field]) for field in (
        "compound_id", "pdb_id", "ccd", "nonpolymer_entity_id", "polymer_entity_id"
    ))  # type: ignore[return-value]


def observation_provenance_ref(record: Mapping[str, object]) -> str:
    nonpolymer = str(record["nonpolymer_entity_id"]).rsplit("_", 1)[1]
    polymer = str(record["polymer_entity_id"]).rsplit("_", 1)[1]
    return f"{record['pdb_id']}/{record['ccd']}/{nonpolymer}/{polymer}"


def finalise_observation(record: Mapping[str, object]) -> dict:
    """Add deterministic IDs; callers supply all substantive public facts."""

    result = dict(record)
    result.pop("observation_id", None)
    result.pop("observation_hash", None)
    observation_hash = fingerprint(result)
    result["observation_id"] = f"obs-{observation_hash[:24]}"
    result["observation_hash"] = observation_hash
    return result


def expected_non_bromodomain_pairs(
    path: str | Path = DEFAULT_EXACT_LOOKUP_PATH,
) -> set[tuple[str, str]]:
    cache = load_cache(path)
    return {
        (compound_id, str(entry["pdb_id"]))
        for compound_id, lookup in cache["lookups"].items()
        for entry in lookup["entries"]
        if entry["label"] == "non-bromodomain"
    }


def validate_observation(record: Mapping[str, object]) -> list[str]:
    errors: list[str] = []
    if not isinstance(record, Mapping):
        return ["record must be a mapping"]
    unknown = sorted(set(record) - _FIELDS)
    if unknown:
        errors.append(f"unknown field(s): {', '.join(unknown)}")
    if record.get("schema_version") != OBSERVATION_SCHEMA_VERSION:
        errors.append(f"schema_version must be {OBSERVATION_SCHEMA_VERSION}")
    if not INCHIKEY_RE.match(str(record.get("compound_id", ""))):
        errors.append("compound_id: invalid InChIKey")
    pdb_id = str(record.get("pdb_id", ""))
    if not _PDB_RE.match(pdb_id):
        errors.append("pdb_id: invalid PDB identifier")
    ccd = str(record.get("ccd", ""))
    if not _CCD_RE.match(ccd):
        errors.append("ccd: invalid identifier")
    for field in ("nonpolymer_entity_id", "polymer_entity_id"):
        value = str(record.get(field, ""))
        if not _ENTITY_RE.match(value) or not value.startswith(pdb_id + "_"):
            errors.append(f"{field}: expected <PDB>_<positive entity number>")
    if record.get("ccd_inchikey") != record.get("compound_id"):
        errors.append("CCD InChIKey and standardised compound identity differ")
    for field in (
        "source_smiles", "ccd_smiles", "ccd_name", "title",
        "polymer_entity_description", "selection_rationale", "selection_basis",
        "reference_database_name",
    ):
        if not isinstance(record.get(field), str) or not str(record[field]).strip():
            errors.append(f"{field}: required non-empty string")
    if record.get("alignment_provenance_source") != "SIFTS":
        errors.append("alignment_provenance_source must be SIFTS")
    if record.get("reference_database_name") != "UniProt":
        errors.append("reference_database_name must be UniProt")
    accession = str(record.get("uniprot_accession", ""))
    if not _ACCESSION_RE.match(accession):
        errors.append("uniprot_accession: invalid accession")
    for field in ("entity_beg_seq_id", "ref_beg_seq_id", "alignment_length", "target_start", "target_end"):
        value = record.get(field)
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            errors.append(f"{field}: expected positive integer")
    integer_fields = ("entity_beg_seq_id", "ref_beg_seq_id", "alignment_length", "target_start", "target_end")
    if all(isinstance(record.get(field), int) and not isinstance(record.get(field), bool) and record[field] > 0 for field in integer_fields):
        if record["target_start"] != record["ref_beg_seq_id"]:
            errors.append("target_start must equal ref_beg_seq_id")
        if record["target_end"] != record["ref_beg_seq_id"] + record["alignment_length"] - 1:
            errors.append("target_end contradicts the contiguous SIFTS interval")
        expected_domain = f"{accession}:{record['target_start']}-{record['target_end']}"
        if record.get("target_domain_id") != expected_domain:
            errors.append(f"target_domain_id must be {expected_domain}")
    elif not TARGET_DOMAIN_ID_RE.match(str(record.get("target_domain_id", ""))):
        errors.append("target_domain_id: invalid identity")
    deposited = record.get("deposited_entity_sequence")
    target = record.get("target_sequence")
    if not isinstance(deposited, str) or not _SEQUENCE_RE.match(deposited):
        errors.append("deposited_entity_sequence: expected amino-acid letters")
    if not isinstance(target, str) or not _SEQUENCE_RE.match(target):
        errors.append("target_sequence: expected amino-acid letters")
    if isinstance(deposited, str) and isinstance(target, str) and all(isinstance(record.get(field), int) for field in ("entity_beg_seq_id", "alignment_length")):
        begin = record["entity_beg_seq_id"]
        length = record["alignment_length"]
        if begin < 1 or length < 1 or begin + length - 1 > len(deposited):
            errors.append("aligned interval extends beyond the deposited entity sequence")
        elif deposited[begin - 1 : begin - 1 + length] != target:
            errors.append("target_sequence is not the exact deposited aligned substring")
        if len(target) != length:
            errors.append("target_sequence length contradicts alignment_length")
    for field in ("nonpolymer_auth_chains", "polymer_auth_chains"):
        chains = record.get(field)
        if not isinstance(chains, list) or not chains or any(not isinstance(chain, str) or not chain for chain in chains):
            errors.append(f"{field}: expected a non-empty string list")
        elif chains != sorted(set(chains)):
            errors.append(f"{field}: expected sorted unique chains")
    if record.get("taxonomy_version") != TARGET_TAXONOMY_VERSION:
        errors.append(f"taxonomy_version must be {TARGET_TAXONOMY_VERSION}")
    taxonomy = TARGET_CLASSES.get(str(record.get("target_class_id", "")))
    if taxonomy is None:
        errors.append("target_class_id is absent from taxonomy version 1")
    else:
        expected = {
            "target_class_name": taxonomy["name"],
            "unrelated_group_id": taxonomy["group_id"],
            "unrelated_group_name": taxonomy["group_name"],
        }
        for field, value in expected.items():
            if record.get(field) != value:
                errors.append(f"{field}: contradictory taxonomy mapping")
    if record.get("retrieval_date") != RETRIEVAL_DATE or not _DATE_RE.match(str(record.get("retrieval_date", ""))):
        errors.append(f"retrieval_date must be the audited {RETRIEVAL_DATE}")
    source_hashes = record.get("source_fingerprints")
    if not isinstance(source_hashes, dict) or set(source_hashes) != {"rcsb_metadata", "rcsb_identity", "ccd_identity"}:
        errors.append("source_fingerprints must name all three audited metadata inputs")
    else:
        for name, value in source_hashes.items():
            if not isinstance(value, str) or not _SHA256_RE.match(value):
                errors.append(f"source_fingerprints.{name}: expected SHA-256")
    if record.get("data_use_terms") != DATA_USE_TERMS:
        errors.append("data_use_terms must retain PDB/CCD CC0 and integrated SIFTS/UniProt terms")
    # Compound identity is derived from the source structure, never trusted as
    # a string alone. WGD's CCD descriptor is non-isomeric while its InChIKey
    # and exact-cache source encode stereo: compare its connectivity, and the
    # CCD InChIKey/full source parent above and below, without adding stereo.
    try:
        source = standardise_structure(str(record.get("source_smiles", "")))
        if source.inchikey != record.get("compound_id"):
            errors.append("source SMILES standardised parent differs from compound_id")
        ccd_mol = Chem.MolFromSmiles(str(record.get("ccd_smiles", "")))
        if ccd_mol is None:
            errors.append("ccd_smiles: unparseable CCD descriptor")
        elif Chem.MolToInchiKey(ccd_mol).split("-", 1)[0] != source.inchikey.split("-", 1)[0]:
            errors.append("CCD SMILES connectivity differs from the selected compound")
    except Exception as exc:  # validation reports all failures as one error
        errors.append(f"structure validation failed: {exc}")
    expected_hash = fingerprint(without_fields(record, "observation_id", "observation_hash"))
    if record.get("observation_hash") != expected_hash:
        errors.append("observation_hash does not match canonical record content")
    if record.get("observation_id") != f"obs-{expected_hash[:24]}":
        errors.append("observation_id does not match observation hash")
    return errors


def validate_observations(
    records: Iterable[Mapping[str, object]],
    *,
    expected_pairs: set[tuple[str, str]] | None = None,
) -> list[str]:
    records = list(records)
    errors: list[str] = []
    keys: Counter[tuple[str, str, str, str, str]] = Counter()
    observation_ids: set[str] = set()
    for index, record in enumerate(records):
        if not isinstance(record, Mapping):
            errors.append(f"record {index}: record must be a mapping")
            continue
        errors.extend(f"record {index}: {error}" for error in validate_observation(record))
        try:
            key = observation_key(record)
        except KeyError as exc:
            errors.append(f"record {index}: missing selected observation key {exc.args[0]}")
            continue
        keys[key] += 1
        observation_id = str(record.get("observation_id"))
        if observation_id in observation_ids:
            errors.append(f"record {index}: duplicate observation_id {observation_id}")
        observation_ids.add(observation_id)
    for key, count in keys.items():
        if count != 1:
            errors.append(f"duplicate selected observation key {key}: {count}")
    if expected_pairs is not None:
        pair_counts = Counter(
            (str(r.get("compound_id")), str(r.get("pdb_id")))
            for r in records if isinstance(r, Mapping)
        )
        missing = expected_pairs - set(pair_counts)
        extra = set(pair_counts) - expected_pairs
        if missing:
            errors.append(f"missing exact-cache non-bromodomain coverage: {sorted(missing)}")
        if extra:
            errors.append(f"observations outside exact-cache coverage: {sorted(extra)}")
        for pair, count in sorted(pair_counts.items()):
            if count != 1:
                errors.append(f"ambiguous selected target for {pair}: {count} observations")
    return errors


def read_observations(
    path: str | Path = DEFAULT_OBSERVATION_PATH,
    *,
    exact_lookup_path: str | Path | None = DEFAULT_EXACT_LOOKUP_PATH,
    expected_pairs: set[tuple[str, str]] | None = None,
) -> list[dict]:
    records: list[dict] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError as exc:
                raise PromiscuityValidationError(f"{path}: line {line_number}: invalid JSON") from exc
            if not isinstance(record, dict):
                raise PromiscuityValidationError(f"{path}: line {line_number}: expected object")
            records.append(record)
    if expected_pairs is None and exact_lookup_path is not None:
        expected_pairs = expected_non_bromodomain_pairs(exact_lookup_path)
    errors = validate_observations(records, expected_pairs=expected_pairs)
    if errors:
        raise PromiscuityValidationError("observed-binding store rejected:\n" + "\n".join(f"- {e}" for e in errors))
    return records


def write_observations(
    records: Iterable[Mapping[str, object]],
    path: str | Path = DEFAULT_OBSERVATION_PATH,
    *,
    expected_pairs: set[tuple[str, str]] | None = None,
) -> list[dict]:
    records = [dict(record) for record in records]
    errors = validate_observations(records, expected_pairs=expected_pairs)
    if errors:
        raise PromiscuityValidationError("observed-binding write rejected; nothing written:\n" + "\n".join(f"- {e}" for e in errors))
    records.sort(key=observation_key)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = "".join(json.dumps(record, sort_keys=True) + "\n" for record in records)
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
        os.chmod(temporary, 0o644)
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise
    return records
