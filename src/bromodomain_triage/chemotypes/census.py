"""Prevalence census: committed derived artefact (design decision 2).

Computes ``data/chemotypes/motif_prevalence.json``: for each library motif, the
count and fraction of binder-set ligands carrying it, over the two recorded binder
sets:

- **PDB set** — retained structure-store records, contact-bearing on a seeded
  bromodomain domain (``contact_count > 0``, ``target_domain_id`` in the seeded
  domain set), distinct ligands by standardisation InChIKey;
- **ChEMBL set** — ledgered ChEMBL ``active`` rows (the call rule in force from
  bioactivity-db-mining) for seeded accessions, distinct compounds by
  standardisation InChIKey.

The census JSON carries the universe-rule definitions, per-set sizes (including
skipped-unparseable counts), the computing date derived from the input stores'
retrieval dates (never wall-clock — regeneration must be byte-identical), and a
fingerprint of library version + census rules. Consumers load with
:func:`load_census`, which REFUSES a stale fingerprint (structure-mining
precedent): any library/rule change requires re-running the census.

Offline only: every input is a committed store read via ``__file__``-anchored
default paths.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping

from rdkit import Chem

from bromodomain_triage.bioactivity import store as bioactivity_store
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, Library, load_library
from bromodomain_triage.structures import store as structure_store

CENSUS_RULES_VERSION = "1"

REPO_ROOT = Path(__file__).resolve().parents[3]
CENSUS_PATH = REPO_ROOT / "data" / "chemotypes" / "motif_prevalence.json"
DEFAULT_STRUCTURE_STORE = REPO_ROOT / "data" / "structures" / "structure_evidence.jsonl"
DEFAULT_CHEMBL_DIR = REPO_ROOT / "data" / "bioactivity" / "chembl"
DEFAULT_SEED_PATH = REPO_ROOT / "data" / "targets" / "targets_seed.json"

#: Universe definitions recorded verbatim in the artefact (design decision 2).
PDB_UNIVERSE_RULE = (
    "structure_evidence.jsonl records with retained==true, a resolved SMILES, "
    "contact_count>0, and target_domain_id in the seeded domain set "
    "(data/targets/targets_seed.json); distinct ligands by chemistry-curation "
    "standardisation InChIKey"
)
CHEMBL_UNIVERSE_RULE = (
    "chembl store records with classification=='active' (the pActivity call rule in "
    "force) and ledger_status in {'written', 'skipped:already_ledgered'} for seeded "
    "target accessions; distinct compounds by chemistry-curation standardisation "
    "InChIKey"
)
LEDGERED_STATUSES = frozenset({"written", "skipped:already_ledgered"})


class StaleFingerprintError(RuntimeError):
    """Raised when a committed census does not match the current library + rules."""


@dataclass(frozen=True)
class Universe:
    """One distinct-compound binder universe plus its provenance meta."""

    compounds: Mapping[str, "Chem.Mol"]  # standardisation InChIKey -> parent_mol
    n_records: int
    n_skipped_unparseable: int
    retrieval_dates: tuple[str, ...]


def compile_universes(
    structure_store_path: str | Path = DEFAULT_STRUCTURE_STORE,
    chembl_dir: str | Path = DEFAULT_CHEMBL_DIR,
    seed_path: str | Path = DEFAULT_SEED_PATH,
) -> dict[str, Universe]:
    """Build both binder-set universes from the committed stores (deterministic).

    This is the single definition of the universe rules, shared by the census
    (:func:`compile_census`) and the match pipeline (binder-set construction).
    """

    seed = load_seed(seed_path)
    records = structure_store.read_records(structure_store_path)
    pdb_set, pdb_records, pdb_skipped, pdb_dates = _universe_from_structure_store(
        records, seed["domains"]
    )
    chembl_set, chembl_records, chembl_skipped, chembl_dates = _universe_from_chembl_store(
        Path(chembl_dir), seed["accessions"]
    )
    return {
        "pdb": Universe(pdb_set, pdb_records, pdb_skipped, tuple(pdb_dates)),
        "chembl": Universe(chembl_set, chembl_records, chembl_skipped, tuple(chembl_dates)),
    }


def load_seed(path: str | Path = DEFAULT_SEED_PATH) -> dict:
    """Return ``{"accessions": frozenset, "domains": frozenset}`` from the seed."""

    raw = json.loads(Path(path).read_text())
    accessions = {str(r["accession"]) for r in raw["records"]}
    domains = {f"{r['accession']}:{r['start']}-{r['end']}" for r in raw["records"]}
    return {"accessions": frozenset(accessions), "domains": frozenset(domains)}


def compute_fingerprint(library: Library) -> str:
    """Fingerprint of library content + census rules (stale-refusal key)."""

    payload = {
        "census_rules_version": CENSUS_RULES_VERSION,
        "library_version": library.version,
        "motifs": sorted((m.id, m.smarts) for m in library.motifs),
        "rules": {"chembl": CHEMBL_UNIVERSE_RULE, "pdb": PDB_UNIVERSE_RULE},
    }
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True).encode("utf-8")
    ).hexdigest()


def _standardise_distinct(
    smiles_iter: Iterable[str],
) -> tuple[dict[str, "Chem.Mol"], int]:
    """Standardise each input SMILES once; return (inchikey -> parent_mol, n_skipped).

    The skip count covers inputs RDKit/standardisation cannot process (e.g. the
    CCD QIY valence case) — they are excluded from the universe and COUNTED.
    """

    cache: dict[str, tuple[str, "Chem.Mol"] | None] = {}
    for smiles in smiles_iter:
        if smiles in cache:
            continue
        try:
            result = standardise_structure(smiles)
        except Exception:
            cache[smiles] = None
            continue
        cache[smiles] = (result.inchikey, result.parent_mol)
    skipped = sum(1 for v in cache.values() if v is None)
    return {v[0]: v[1] for v in cache.values() if v is not None}, skipped


def _universe_from_structure_store(
    records: Iterable[Mapping[str, object]], seeded_domains: frozenset[str]
) -> tuple[dict[str, "Chem.Mol"], int, int, list[str]]:
    """PDB binder set: (inchikey -> mol, n_records, n_skipped, retrieval_dates)."""

    smiles: list[str] = []
    dates: list[str] = []
    n_records = 0
    for record in records:
        if not record.get("retained"):
            continue
        if not record.get("smiles"):
            continue
        contact_count = record.get("contact_count") or 0
        if not contact_count > 0:
            continue
        if record.get("target_domain_id") not in seeded_domains:
            continue
        n_records += 1
        smiles.append(str(record["smiles"]))
        dates.append(str(record["retrieval_date"]))
    compounds, skipped = _standardise_distinct(smiles)
    return compounds, n_records, skipped, dates


def _universe_from_chembl_store(
    store_dir: Path, seeded_accessions: frozenset[str]
) -> tuple[dict[str, "Chem.Mol"], int, int, list[str]]:
    """ChEMBL binder set: (inchikey -> mol, n_records, n_skipped, retrieval_dates)."""

    manifest = json.loads((store_dir / "manifest.json").read_text())
    smiles: list[str] = []
    dates: list[str] = []
    n_records = 0
    for accession in sorted(manifest["targets"]):
        if accession not in seeded_accessions:
            continue
        target_info = manifest["targets"][accession]
        dates.extend(str(d) for d in target_info["retrieval_dates"])
        for name in target_info["files"]:
            for record in bioactivity_store.read_records(store_dir / name):
                if record.get("classification") != "active":
                    continue
                if record.get("ledger_status") not in LEDGERED_STATUSES:
                    continue
                if record.get("target_accession") not in seeded_accessions:
                    continue
                smiles_field = record.get("smiles")
                if not smiles_field:
                    continue
                n_records += 1
                smiles.append(str(smiles_field))
    compounds, skipped = _standardise_distinct(smiles)
    return compounds, n_records, skipped, dates


def compile_census(
    library: Library | None = None,
    structure_store_path: str | Path = DEFAULT_STRUCTURE_STORE,
    chembl_dir: str | Path = DEFAULT_CHEMBL_DIR,
    seed_path: str | Path = DEFAULT_SEED_PATH,
) -> dict:
    """Compute the census document from the committed stores (deterministic)."""

    library = library if library is not None else load_library(LIBRARY_PATH)
    universes = compile_universes(structure_store_path, chembl_dir, seed_path)
    pdb = universes["pdb"]
    chembl = universes["chembl"]
    pdb_set, pdb_records, pdb_skipped, pdb_dates = (
        pdb.compounds,
        pdb.n_records,
        pdb.n_skipped_unparseable,
        list(pdb.retrieval_dates),
    )
    chembl_set, chembl_records, chembl_skipped, chembl_dates = (
        chembl.compounds,
        chembl.n_records,
        chembl.n_skipped_unparseable,
        list(chembl.retrieval_dates),
    )

    patterns = [(m.id, Chem.MolFromSmarts(m.smarts)) for m in library.motifs]

    def per_set(compounds: Mapping[str, "Chem.Mol"]) -> dict[str, tuple[int, float]]:
        out: dict[str, tuple[int, float]] = {}
        for motif_id, pattern in patterns:
            count = sum(
                1 for mol in compounds.values() if mol.HasSubstructMatch(pattern)
            )
            fraction = round(count / len(compounds), 6) if compounds else 0.0
            out[motif_id] = (count, fraction)
        return out

    pdb_counts = per_set(pdb_set)
    chembl_counts = per_set(chembl_set)

    all_dates = sorted(set(pdb_dates) | set(chembl_dates))
    return {
        "census_rules_version": CENSUS_RULES_VERSION,
        "library_version": library.version,
        "fingerprint": compute_fingerprint(library),
        "date": max(all_dates) if all_dates else None,
        "binder_set_universe": {
            "chembl": CHEMBL_UNIVERSE_RULE,
            "pdb": PDB_UNIVERSE_RULE,
        },
        "sets": {
            "chembl": {
                "n_records": chembl_records,
                "n_distinct_compounds": len(chembl_set),
                "n_skipped_unparseable": chembl_skipped,
            },
            "pdb": {
                "n_records": pdb_records,
                "n_distinct_compounds": len(pdb_set),
                "n_skipped_unparseable": pdb_skipped,
            },
        },
        "motifs": [
            {
                "id": motif_id,
                "pdb": {"count": pdb_counts[motif_id][0], "fraction": pdb_counts[motif_id][1]},
                "chembl": {
                    "count": chembl_counts[motif_id][0],
                    "fraction": chembl_counts[motif_id][1],
                },
            }
            for motif_id, _ in patterns
        ],
    }


def write_census(document: Mapping[str, object], path: str | Path = CENSUS_PATH) -> Path:
    """Write the census JSON atomically, byte-deterministically (sorted layout)."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(document, indent=2) + "\n"
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(payload)
    tmp.replace(path)
    return path


def load_census(
    path: str | Path = CENSUS_PATH, library: Library | None = None
) -> dict:
    """Load the committed census, REFUSING a stale fingerprint (decision 2)."""

    library = library if library is not None else load_library(LIBRARY_PATH)
    document = json.loads(Path(path).read_text())
    if document.get("library_version") != library.version:
        raise StaleFingerprintError(
            f"census library_version {document.get('library_version')!r} != "
            f"{library.version!r}: re-run compile_census"
        )
    expected = compute_fingerprint(library)
    if document.get("fingerprint") != expected:
        raise StaleFingerprintError(
            "census fingerprint mismatch (library or census rules changed): "
            "re-run compile_census"
        )
    return document


def prevalence_table(census: Mapping[str, object]) -> dict[str, dict[str, object]]:
    """Flatten the census to ``{motif_id: {"pdb": {...}, "chembl": {...}}}``.

    This is the lookup the match artefacts cite (spec: prevalence is REPORTED
    alongside every motif match).
    """

    return {m["id"]: {"pdb": m["pdb"], "chembl": m["chembl"]} for m in census["motifs"]}
