"""Match artefacts + the replay-and-match pipeline (design decisions 5 and 6;
task 5).

Artefact discipline:

- ``data/chemotypes/matches_<universe_id>.jsonl`` — one JSON row per query
  compound, keyed by registry ``compound_id`` (parent InChIKey); rows carry
  library version + census fingerprint + census date, motif matches with
  prevalence refs, containment/MMP hit lists citing binder compound ids and
  STABLE ``evidence_refs`` content keys ``{evidence_type, provenance_kind,
  provenance_ref, compound_id, target_domain_id}``, NN top-k numbers, and the
  scaffold record;
- **structure-free**: query structures never reach the artefact — the
  confidentiality convention extends to query-side MMP fragments: no ``core``,
  no query-side ``transform``/``query_variable`` SMILES, only a heavy-atom
  count and a deterministic ``transform_hash`` (design decision 5 as amended
  2026-11-03); write fails if any structure-bearing key appears in a row;
- **group placeholder**: every precedent association is keyed on the evidence
  row's ``target_domain_id`` and carries ``domain_group="ungrouped"`` (the seam
  ``pocket-homology-transfer`` will populate);
- deterministic ACROSS replays: the ledger (``data/ledger.sqlite``, gitignored,
  environment-local) assigns random row ids on each fresh replay, so citing raw
  ids would dangle every committed citation. Committed artefacts therefore cite
  ONLY the stable content keys above, each resolving to exactly one ledger row
  via :func:`resolve_evidence_refs` in ANY fresh replay (CI, another clone,
  the change-8 renderer); the full pipeline re-run twice into two FRESH
  ledgers yields byte-identical artefacts (the determinism test).

Pipeline: replay the two committed stores into the local ledger + registry via
the canonical ledger writers (structure poses for the PDB universe; active
ledgered records — the census rule — for the ChEMBL universe), curate the query
compounds (the disclosed fixture hits MUST be included — the acceptance-facing
set), build the binder sets with their citation chains, match, write.
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping

from bromodomain_triage.bioactivity import store as bioactivity_store
from bromodomain_triage.bioactivity.ledger_writer import write_bioactivity_rows
from bromodomain_triage.chemistry.errors import ChemistryError
from bromodomain_triage.chemistry.schema import init_db as init_registry_db
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.chemotypes import census as census_module
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, Library, load_library
from bromodomain_triage.chemotypes.matching import (
    BinderCompound,
    BinderEvidence,
    BinderSet,
    match_query,
)
from bromodomain_triage.ledger.schema import init_db as init_ledger_db
from bromodomain_triage.ledger.store import Ledger
from bromodomain_triage.structures import store as structure_store
from bromodomain_triage.structures.ledger_writer import write_structural_pose_rows
from bromodomain_triage.promiscuity.ledger_writer import write_observed_binding_rows
from bromodomain_triage.promiscuity.observations import (
    DEFAULT_EXACT_LOOKUP_PATH,
    DEFAULT_OBSERVATION_PATH,
    read_observations,
)
from bromodomain_triage.targets.seed import load_seed
from rdkit import Chem

REPO_ROOT = Path(__file__).resolve().parents[3]
MATCHES_DIR = REPO_ROOT / "data" / "chemotypes"
FIXTURE_HITS_CSV = (
    REPO_ROOT / "bromodomain_openspec_prompts" / "fixtures" / "fragment_hit_evidence_dossier.csv"
)
DEFAULT_LEDGER_PATH = REPO_ROOT / "data" / "ledger.sqlite"
DEFAULT_REGISTRY_PATH = REPO_ROOT / "data" / "compounds.sqlite"
FIXTURE_UNIVERSE_ID = "fragment_hit_evidence_dossier_v1"

REPLAY_STRUCTURE_RUN_ID = "replay-structure-evidence-v1"
REPLAY_BIOACTIVITY_RUN_ID = "replay-bioactivity-chembl-v1"
CODE_VERSION = "bromodomain_triage.chemotypes.matches v1"

#: Keys that must NEVER appear in a committed match row (structure-free rule):
#: query structures AND query-side MMP fragments alike (the public binder-side
#: ``binder_variable`` SMILES is allowed — design decision 5 as amended; F3).
_BLOCKED_ROW_KEYS = frozenset(
    {
        "smiles",
        "source_form",
        "parent_smiles",
        "pre_tautomer_mol",
        "core",
        "transform",
        "query_variable",
    }
)


@dataclass(frozen=True)
class QueryHit:
    """A query compound from the hit dossier fixture (the disclosed set)."""

    hit: str
    smiles: str
    plate: str
    well: str


def load_fixture_hits(path: str | Path = FIXTURE_HITS_CSV) -> list[QueryHit]:
    """Parse the dossier fixture CSV into query hits (order preserved)."""

    hits: list[QueryHit] = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            # "Plate 4 B5" -> plate "Plate 4", well "B5"
            tokens = row["hit"].split()
            plate, well = " ".join(tokens[:-1]), tokens[-1]
            hits.append(
                QueryHit(hit=row["hit"], smiles=row["smiles"], plate=plate, well=well)
            )
    return hits


def curate_queries(
    hits: Iterable[QueryHit], registry: CompoundRegistry
) -> list[tuple[str, "Chem.Mol", str]]:
    """Standardise + register each query as ``in_house``; return
    ``(compound_id, query_mol, hit_label)`` triples.

    Idempotent: re-submission of the same source form with the same provenance
    returns the existing compound id (chemistry registry contract).
    """

    curated: list[tuple[str, "Chem.Mol", str]] = []
    for hit in hits:
        compound_id = registry.curate(
            hit.smiles,
            source_kind="in_house",
            library_or_catalogue="fixture:fragment_hit_evidence_dossier.csv",
            plate=hit.plate,
            well=hit.well,
        )
        mol = standardise_structure(hit.smiles).parent_mol
        curated.append((compound_id, mol, hit.hit))
    return curated


def replay_stores_into_ledger(
    ledger: Ledger,
    registry: CompoundRegistry,
    *,
    structure_store_path: str | Path = census_module.DEFAULT_STRUCTURE_STORE,
    chembl_dir: str | Path = census_module.DEFAULT_CHEMBL_DIR,
    seed_path: str | Path = census_module.DEFAULT_SEED_PATH,
    observed_binding_path: str | Path = DEFAULT_OBSERVATION_PATH,
    exact_lookup_path: str | Path = DEFAULT_EXACT_LOOKUP_PATH,
) -> dict:
    """Replay the committed stores into the local ledger + registry.

    Idempotent by provenance (the canonical writers skip already-ledgered
    rows). Only records that can ever be evidence are offered: the structures
    writer's own filters drop excluded/contact-free/unresolvable records and
    unstandardisable SMILES are pre-filtered with the census skip rule; the
    ChEMBL replay offers ledgered active records on seeded accessions — exactly
    the census universe rule. Both replays are per-record: a record that raises
    :class:`ChemistryError` during its write is skipped and counted (F7), never
    aborting the pipeline.
    """

    seed = load_seed(seed_path)
    seed_domains = {f"{r.accession}:{r.start}-{r.end}" for r in seed.records}
    seed_accessions = set(seed.accessions())

    structure_records = structure_store.read_records(structure_store_path)
    # Per-record replay: a record whose ligand is uncuratable (unstandardisable
    # SMILES per the census skip rule, or fail-closed chemistry errors such as
    # stereo loss on tautomerisation) is counted and skipped — the canonical
    # structures writer is batch-atomic and must not lose the whole batch to one
    # uncuratable ligand.
    curatable_summary = {"structure_skipped_uncuratable": 0}
    for record in structure_records:
        if not record.get("retained"):
            continue
        if not record.get("smiles") or not record.get("contact_count"):
            continue
        if record.get("target_domain_id") not in seed_domains:
            continue
        try:
            write_structural_pose_rows(
                [record],
                ledger,
                registry,
                seed=seed,
                run_id=REPLAY_STRUCTURE_RUN_ID,
                config_hash=None,
                code_version=CODE_VERSION,
            )
        except ChemistryError:
            curatable_summary["structure_skipped_uncuratable"] += 1

    manifest = json.loads((Path(chembl_dir) / "manifest.json").read_text())

    chembl_skipped = 0
    for accession in sorted(manifest["targets"]):
        if accession not in seed_accessions:
            continue
        for name in manifest["targets"][accession]["files"]:
            records = [
                r
                for r in bioactivity_store.read_records(Path(chembl_dir) / name)
                if r.get("classification") == "active"
                and r.get("ledger_status") in census_module.LEDGERED_STATUSES
                and r.get("smiles")
            ]
            for record in records:
                # Per-record replay (F7), mirroring the structure replay above:
                # the bioactivity writer already skips uncuratable SMILES
                # internally, but any residual per-record ChemistryError must
                # skip-and-count rather than abort the whole pipeline.
                try:
                    write_bioactivity_rows(
                        [record],
                        ledger,
                        registry,
                        seed=seed,
                        run_id=REPLAY_BIOACTIVITY_RUN_ID,
                        config_hash=None,
                        code_version=CODE_VERSION,
                    )
                except ChemistryError:
                    chembl_skipped += 1
    curatable_summary["chembl_skipped_uncuratable"] = chembl_skipped

    # Public non-bromodomain context is replayed only after the ordinary
    # seeded-domain PDB/ChEMBL universes. The new rows remain outside those
    # universes and can never become direct seeded-domain tier-A poses.
    observed = read_observations(
        observed_binding_path, exact_lookup_path=exact_lookup_path
    )
    observed_report = write_observed_binding_rows(observed, ledger, registry)
    curatable_summary["promiscuity_observations_written"] = len(observed_report.written_ids)
    curatable_summary["promiscuity_observations_skipped"] = len(observed_report.skipped)
    return curatable_summary


def build_binder_sets(
    ledger: Ledger,
    *,
    structure_store_path: str | Path = census_module.DEFAULT_STRUCTURE_STORE,
    chembl_dir: str | Path = census_module.DEFAULT_CHEMBL_DIR,
    seed_path: str | Path = census_module.DEFAULT_SEED_PATH,
) -> dict[str, BinderSet]:
    """Assemble the two binder sets with their STABLE citation chains.

    Each binder's evidence is captured as content keys
    ``{evidence_type, provenance_kind, provenance_ref, compound_id,
    target_domain_id}`` — never the per-environment ledger row uuid (design
    decision 5 as amended; F1). The keys resolve to exactly one ledger row in
    any fresh replay via :func:`resolve_evidence_refs`.
    """

    universes = census_module.compile_universes(structure_store_path, chembl_dir, seed_path)
    seed_domains = {record.target_domain_id for record in load_seed(seed_path).records}

    def evidence_by_compound(evidence_type: str) -> dict[str, list[BinderEvidence]]:
        table: dict[str, list[BinderEvidence]] = {}
        for row in ledger.query({"evidence_type": evidence_type}):
            # Observed non-bromodomain recurrence shares the structural_pose
            # evidence class but is outside the seeded PDB binder universe. It
            # remains independently citable by recurrence, never as an analogue
            # or tier-support citation for the same compound.
            if (
                evidence_type == "structural_pose"
                and row["target_domain_id"] not in seed_domains
            ):
                continue
            table.setdefault(str(row["compound_id"]), []).append(
                BinderEvidence(
                    evidence_type=str(row["evidence_type"]),
                    provenance_kind=str(row["provenance_kind"]),
                    provenance_ref=str(row["provenance_ref"]),
                    compound_id=str(row["compound_id"]),
                    target_domain_id=str(row["target_domain_id"]),
                )
            )
        return table

    sets: dict[str, BinderSet] = {}
    for name, evidence_type in (("pdb", "structural_pose"), ("chembl", "direct_measurement")):
        evidence = evidence_by_compound(evidence_type)
        compounds = tuple(
            BinderCompound(
                compound_id=compound_id,
                mol=mol,
                evidence=tuple(evidence.get(compound_id, [])),
            )
            for compound_id, mol in universes[name].compounds.items()
        )
        sets[name] = BinderSet(name=name, compounds=compounds)
    return sets


def evidence_ref_key(ref: Mapping[str, object]) -> tuple[str, str, str, str, str]:
    """The canonical 5-tuple form of one committed evidence ref (F1)."""

    return (
        str(ref["evidence_type"]),
        str(ref["provenance_kind"]),
        str(ref["provenance_ref"]),
        str(ref["compound_id"]),
        str(ref["target_domain_id"]),
    )


def resolve_evidence_refs(
    ledger: Ledger, refs: Iterable[Mapping[str, object]]
) -> list[tuple[Mapping[str, object], list[str]]]:
    """Resolve committed ``evidence_refs`` content keys against a ledger.

    Returns ``(ref, [ledger_row_id, ...])`` pairs in input order. A committed
    citation is valid iff it resolves to EXACTLY one row — in ANY fresh replay
    (F1 acceptance: the content key is the citation; raw ledger uuids never
    leave the environment that made them).
    """

    refs = list(refs)
    if not refs:
        return []
    resolved: list[list[str]] = [[] for _ in refs]
    index: dict[tuple[str, str, str, str, str], list[int]] = {}
    for i, ref in enumerate(refs):
        index.setdefault(evidence_ref_key(ref), []).append(i)
    for evidence_type in sorted({key[0] for key in index}):
        for row in ledger.query({"evidence_type": evidence_type}):
            key = evidence_ref_key(row)
            for i in index.get(key, []):
                # The committed chemotype keys remain the original five fields.
                # A citation may add row selectors when several measurements
                # share plate/well provenance (the disclosed D6 NMR and KD).
                if any(
                    str(row.get(selector)) != str(value)
                    for selector in ("assay_observable", "assay_method", "run_id")
                    if (value := refs[i].get(selector)) is not None
                ):
                    continue
                resolved[i].append(str(row["id"]))
    return list(zip(refs, resolved))


def _evidence_coverage(binder_set: BinderSet) -> dict:
    """F8: the binder-set evidence-coverage block threaded into artefact rows.

    Binders whose ledger evidence failed to write (uncuratable ligands) remain
    matchable but are flagged per hit; the set-level block records their count
    and ids so the gap is measurable from the artefact alone.
    """

    missing = sorted(c.compound_id for c in binder_set.compounds if not c.evidence)
    return {
        "n_compounds": len(binder_set.compounds),
        "n_missing_evidence": len(missing),
        "missing_evidence_compound_ids": missing,
    }


def _assert_structure_free(row: Mapping[str, object], path: tuple = ()) -> None:
    for key, value in row.items():
        if key in _BLOCKED_ROW_KEYS:
            raise ValueError(
                f"match row carries blocked structure-bearing key {'.'.join(path + (key,))!r}"
            )
        if isinstance(value, Mapping):
            _assert_structure_free(value, path + (str(key),))
        elif isinstance(value, list):
            for index, item in enumerate(value):
                if isinstance(item, Mapping):
                    _assert_structure_free(item, path + (str(key), str(index)))


def write_match_rows(rows: Iterable[Mapping[str, object]], path: str | Path) -> Path:
    """Write the artefact: one row per query compound, sorted, byte-deterministic."""

    rows = sorted(rows, key=lambda r: str(r["compound_id"]))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for row in rows:
        _assert_structure_free(row)
        lines.append(json.dumps(row, sort_keys=True))
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text("\n".join(lines) + ("\n" if lines else ""))
    tmp.replace(path)
    return path


def build_match_rows(
    queries: Iterable[tuple[str, "Chem.Mol", str]],
    binder_sets: Mapping[str, BinderSet],
    library: Library,
    census: Mapping[str, object],
    universe_id: str,
) -> list[dict]:
    """Match every query against both binder sets and assemble artefact rows."""

    coverage = {name: _evidence_coverage(binder_sets[name]) for name in sorted(binder_sets)}
    rows = []
    for compound_id, query_mol, _hit in queries:
        document = match_query(query_mol, binder_sets, library, census)
        rows.append(
            {
                "compound_id": compound_id,
                "universe_id": universe_id,
                "library_version": library.version,
                "census_fingerprint": census["fingerprint"],
                "census_date": census["date"],
                # F8: set-level evidence-coverage gap, threaded per row (the
                # JSONL artefact has no header/manifest).
                "binder_coverage": coverage,
                "motifs": document["motifs"],
                "sets": document["sets"],
            }
        )
    return rows


def run_pipeline(
    *,
    universe_id: str = FIXTURE_UNIVERSE_ID,
    fixture_csv: str | Path = FIXTURE_HITS_CSV,
    ledger_path: str | Path = DEFAULT_LEDGER_PATH,
    registry_path: str | Path = DEFAULT_REGISTRY_PATH,
    structure_store_path: str | Path = census_module.DEFAULT_STRUCTURE_STORE,
    chembl_dir: str | Path = census_module.DEFAULT_CHEMBL_DIR,
    seed_path: str | Path = census_module.DEFAULT_SEED_PATH,
    library_path: str | Path = LIBRARY_PATH,
    census_path: str | Path = census_module.CENSUS_PATH,
    out_path: str | Path | None = None,
) -> Path:
    """Replay stores into the local ledger, curate the hits, match, write the artefact."""

    library = load_library(library_path)
    census = census_module.load_census(census_path, library)

    ledger_path = Path(ledger_path)
    registry_path = Path(registry_path)
    ledger_path.parent.mkdir(parents=True, exist_ok=True)
    registry_path.parent.mkdir(parents=True, exist_ok=True)
    if not ledger_path.exists():
        init_ledger_db(ledger_path)
    if not registry_path.exists():
        init_registry_db(registry_path)

    summary: dict = {}
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        summary = replay_stores_into_ledger(
            ledger,
            registry,
            structure_store_path=structure_store_path,
            chembl_dir=chembl_dir,
            seed_path=seed_path,
        )
        queries = curate_queries(load_fixture_hits(fixture_csv), registry)
        binder_sets = build_binder_sets(
            ledger,
            structure_store_path=structure_store_path,
            chembl_dir=chembl_dir,
            seed_path=seed_path,
        )
    rows = build_match_rows(queries, binder_sets, library, census, universe_id)
    if len({r["compound_id"] for r in rows}) != len(rows):
        raise ValueError("duplicate query compound ids after curation")
    path = write_match_rows(rows, out_path or MATCHES_DIR / f"matches_{universe_id}.jsonl")
    print(f"replay summary: {summary}; wrote {path} ({len(rows)} query rows)")
    return path


def main(argv: list[str] | None = None) -> int:
    """CLI entry: ``python -m bromodomain_triage.chemotypes.matches``."""

    run_pipeline()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
