"""Offline tests for the match artefacts (task 5.3; design decisions 5/6).

- artefact schema + ``group = "ungrouped"`` placeholder threaded on every
  association (spec scenario: "Group placeholder before pocket-homology-transfer");
- F1: stable content-key ``evidence_refs``; byte-identical artefacts across TWO
  FRESH-ledger replays, with every committed ref resolving to exactly one row in
  each replay (the raw row uuids differ; the refs do not);
- F3: structure-free discipline — no query SMILES anywhere in the artefact and
  no query-side MMP fragment keys (``core``/``transform``/``query_variable``);
- the committed acceptance artefact covers the 8 disclosed fixture hits and
  carries every field the dossier vocabulary needs (task 5.2 verification);
- F8: ``binder_coverage`` block + ``evidence_missing`` hit markers;
- H1 (citation-chain acceptance anchor for change 8): every evidence_ref in the
  COMMITTED artefact resolves exactly-once against a FRESH full-corpus replay;
- H2: the ChEMBL per-record ``ChemistryError`` guard skips + counts instead of
  aborting the pipeline.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from bromodomain_triage.chemotypes import census as census_module
from bromodomain_triage.chemotypes import matches as matches_module
from bromodomain_triage.bioactivity.store import LICENCES
from bromodomain_triage.chemistry.errors import ChemistryError
from bromodomain_triage.chemistry.schema import init_db as init_registry_db
from bromodomain_triage.chemistry.store import CompoundRegistry
from bromodomain_triage.chemotypes.library import LIBRARY_PATH, load_library
from bromodomain_triage.chemotypes.matches import (
    FIXTURE_HITS_CSV,
    FIXTURE_UNIVERSE_ID,
    MATCHES_DIR,
    build_binder_sets,
    build_match_rows,
    load_fixture_hits,
    replay_stores_into_ledger,
    resolve_evidence_refs,
    run_pipeline,
    write_match_rows,
)
from bromodomain_triage.chemotypes.matching import BinderSet
from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.ledger.schema import init_db as init_ledger_db
from bromodomain_triage.ledger.store import Ledger
from bromodomain_triage.targets.seed import load_seed


@pytest.fixture(scope="module")
def library():
    return load_library(LIBRARY_PATH)


@pytest.fixture(scope="module")
def census():
    return census_module.load_census(census_module.CENSUS_PATH, load_library(LIBRARY_PATH))


def _binder(compound_id, smiles, rows, evidence_type="structural_pose"):
    from bromodomain_triage.chemotypes.matching import BinderCompound, BinderEvidence

    return BinderCompound(
        compound_id=compound_id,
        mol=standardise_structure(smiles).parent_mol,
        # F1: stable content keys, never raw per-environment ledger row ids.
        evidence=tuple(
            BinderEvidence(
                evidence_type=evidence_type,
                provenance_kind=(
                    "pdbe" if evidence_type == "structural_pose" else "chembl"
                ),
                provenance_ref=ref,
                compound_id=compound_id,
                target_domain_id=domain,
            )
            for ref, domain in rows
        ),
    )


def _tiny_binder_sets():
    return {
        "pdb": BinderSet(
            name="pdb",
            compounds=(
                _binder(
                    "CMPD-GWA-LIKE",
                    "COCC(=O)Nc1cccc(NC(C)=O)c1",
                    (("row-pdb-1", "Q6PL18:980-1094"),),
                ),
            ),
        ),
        "chembl": BinderSet(
            name="chembl",
            compounds=(
                _binder(
                    "CMPD-CH",
                    "CC(=O)c1ccc(Br)nc1",
                    (("row-chembl-1", "O60885:56-166"), ("row-chembl-2", "O60885:348-459")),
                    evidence_type="direct_measurement",
                ),
            ),
        ),
    }


REF_KEYS = {
    "evidence_type",
    "provenance_kind",
    "provenance_ref",
    "compound_id",
    "target_domain_id",
}


def _associations(row: dict):
    for set_doc in row["sets"].values():
        for section in ("containment", "mmp"):
            for hit in set_doc[section]["hits"]:
                yield from hit["associations"]


def test_binder_sets_exclude_nonseeded_recurrence_from_analogue_citations(
    ledger, make_row, monkeypatch
):
    seed_record = load_seed(census_module.DEFAULT_SEED_PATH).records[0]
    curated = standardise_structure("CCO")

    def pose(target_domain_id, target_sequence, provenance_ref):
        return make_row(
            compound_id=curated.inchikey,
            target_domain_id=target_domain_id,
            target_sequence=target_sequence,
            measured_on=target_domain_id,
            assay_method="crystallographic pose",
            assay_observable="modelled ligand in selected polymer entity",
            value=None,
            units=None,
            threshold_value=None,
            threshold_comparator=None,
            evidence_type="structural_pose",
            provenance_kind="pdb_id",
            provenance_ref=provenance_ref,
        )

    ledger.append([
        pose(seed_record.target_domain_id, seed_record.domain_sequence, "SEED/LIG/A"),
        pose("P0DTD1:3-5", "AAA", "OBS/LIG/1/1"),
    ])
    universes = {
        "pdb": census_module.Universe({curated.inchikey: curated.parent_mol}, 1, 0, ()),
        "chembl": census_module.Universe({}, 0, 0, ()),
    }
    monkeypatch.setattr(
        census_module, "compile_universes", lambda *_args: universes
    )

    binder_sets = build_binder_sets(ledger)
    assert len(ledger.query({"evidence_type": "structural_pose"})) == 2
    assert [ref.provenance_ref for ref in binder_sets["pdb"].compounds[0].evidence] == [
        "SEED/LIG/A"
    ]


def test_match_row_schema_and_group_placeholder(library, census, tmp_path):
    query = ("QQCDAMDAERICSZ-UHFFFAOYSA-N", standardise_structure("COCC(=O)Nc1cccc(NC(C)=O)c1").parent_mol, "Plate 4 B5")
    rows = build_match_rows([query], _tiny_binder_sets(), library, census, "fixture_v1")
    out = write_match_rows(rows, tmp_path / "matches_fixture_v1.jsonl")
    stored = [json.loads(line) for line in out.read_text().splitlines()]
    assert len(stored) == 1
    row = stored[0]
    assert set(row) == {
        "compound_id",
        "universe_id",
        "library_version",
        "census_fingerprint",
        "census_date",
        "binder_coverage",
        "motifs",
        "sets",
    }
    assert row["universe_id"] == "fixture_v1"
    assert row["compound_id"] == "QQCDAMDAERICSZ-UHFFFAOYSA-N"
    # F8: set-level evidence coverage threaded per row
    assert row["binder_coverage"] == {
        "pdb": {
            "n_compounds": 1,
            "n_missing_evidence": 0,
            "missing_evidence_compound_ids": [],
        },
        "chembl": {
            "n_compounds": 1,
            "n_missing_evidence": 0,
            "missing_evidence_compound_ids": [],
        },
    }
    # spec scenario: every association keyed on target_domain_id + ungrouped marker
    assoc = list(_associations(row))
    assert assoc, "expected at least one precedent association"
    for association in assoc:
        assert association["domain_group"] == "ungrouped"
        assert association["target_domain_id"]
        # F1: stable content-key refs only — no per-environment uuid keys
        assert set(association) == {"target_domain_id", "domain_group", "evidence_refs"}
        assert association["evidence_refs"]
        for ref in association["evidence_refs"]:
            assert set(ref) == REF_KEYS
    # containment of the acetamido-aryl query in the GWA-like binder is cited
    hit = row["sets"]["pdb"]["containment"]["hits"][0]
    assert hit["binder_compound_id"] == "CMPD-GWA-LIKE"
    assert hit["associations"][0]["evidence_refs"] == [
        {
            "evidence_type": "structural_pose",
            "provenance_kind": "pdbe",
            "provenance_ref": "row-pdb-1",
            "compound_id": "CMPD-GWA-LIKE",
            "target_domain_id": "Q6PL18:980-1094",
        }
    ]


def test_structure_free_artefact(library, census, tmp_path):
    query_smiles = "COCC(=O)Nc1cccc(NC(C)=O)c1"
    query = ("QID-1", standardise_structure(query_smiles).parent_mol, "Plate 4 B5")
    rows = build_match_rows([query], _tiny_binder_sets(), library, census, "fixture_v1")
    out = write_match_rows(rows, tmp_path / "matches.jsonl")
    text = out.read_text()
    assert query_smiles not in text
    assert '"smiles"' not in text
    # F3: no query-side MMP fragment keys anywhere in the artefact either
    # (quoted, so "transform_hash" does not trip the "transform" check).
    assert '"core"' not in text
    assert '"transform"' not in text
    assert '"query_variable"' not in text
    # writer itself refuses structure-bearing rows — all blocked key classes
    for bad_key in ("smiles", "core", "transform", "query_variable"):
        bad = dict(rows[0], **{bad_key: "CC"})
        with pytest.raises(ValueError, match="structure-bearing"):
            write_match_rows([bad], tmp_path / f"bad-{bad_key}.jsonl")


def test_binder_coverage_marks_missing_evidence(library, census, tmp_path):
    """F8: the coverage block records binder compounds whose evidence never
    landed (ids sorted), and their hits are flagged ``evidence_missing``."""

    sets = {
        "pdb": BinderSet(
            name="pdb",
            compounds=(
                _binder("CMPD-ORPHAN-B", "CNC(C)=O", ()),
                _binder("CMPD-ORPHAN-A", "OC(=O)c1ccccc1", ()),
                _binder(
                    "CMPD-BACKED",
                    "CC(=O)N",
                    (("row-p1", "O60885:56-166"),),
                ),
            ),
        ),
        "chembl": _tiny_binder_sets()["chembl"],
    }
    query = ("QID-COV", standardise_structure("CC(=O)N").parent_mol, "Plate 9 Z9")
    rows = build_match_rows([query], sets, library, census, "cov_v1")
    out = write_match_rows(rows, tmp_path / "matches.jsonl")
    row = json.loads(out.read_text().strip())
    assert row["binder_coverage"]["pdb"] == {
        "n_compounds": 3,
        "n_missing_evidence": 2,
        "missing_evidence_compound_ids": ["CMPD-ORPHAN-A", "CMPD-ORPHAN-B"],
    }
    assert row["binder_coverage"]["chembl"]["n_missing_evidence"] == 0
    # the evidence-backed containment hit is unflagged; an orphan MMP/NN-free
    # path must never sneak an unflagged empty-association hit through
    hits = row["sets"]["pdb"]["containment"]["hits"]
    flagged = {h["binder_compound_id"]: h.get("evidence_missing", False) for h in hits}
    assert flagged.get("CMPD-BACKED") is False
    orphan_hits = [h for h in hits if h["binder_compound_id"].startswith("CMPD-ORPHAN")]
    assert all(h.get("evidence_missing") is True for h in orphan_hits)
    assert all(h["associations"] == [] for h in orphan_hits)


def test_determinism(library, census, tmp_path):
    queries = [
        ("QID-2", standardise_structure("CC(=O)Nc1ccccc1").parent_mol, "Plate 1 A1"),
        ("QID-1", standardise_structure("Cc1ccncc1").parent_mol, "Plate 1 A2"),
    ]
    first = write_match_rows(
        build_match_rows(queries, _tiny_binder_sets(), library, census, "u"), tmp_path / "a.jsonl"
    )
    second = write_match_rows(
        build_match_rows(queries, _tiny_binder_sets(), library, census, "u"), tmp_path / "b.jsonl"
    )
    assert first.read_bytes() == second.read_bytes()
    # rows keyed + sorted by compound_id regardless of input order
    assert [json.loads(l)["compound_id"] for l in first.read_text().splitlines()] == [
        "QID-1",
        "QID-2",
    ]


# -- mini-pipeline over the real replay writers --------------------------------

def _write_fixture_chembl(tmp_path: Path) -> Path:
    record = {
        "schema_version": 1,
        "source": "chembl",
        "source_record_id": "1",
        "retrieval_date": "2026-10-31",
        "retrieved_at": "2026-10-31T00:00:00+00:00",
        "licence": LICENCES["chembl"],
        "target_accession": "O15164",
        "organism": "Homo sapiens",
        "target_protein_name": "Tripartite motif-containing protein 24",
        "source_target_ref": "chembl:CHEMBL4523582",
        "assay_id": "CHEMBL321",
        "assay_type": "B",
        "assay_description": "fixture assay",
        "doc_ref": "10.0000/fixture",
        "compound_ref": "CHEMBL1",
        "smiles": "CNC(C)=O",
        "reported_type": "IC50",
        "reported_value": "1.0",
        "reported_relation": "=",
        "reported_units": "uM",
        "reported_pchembl": "6.0",
        "reported_comment": None,
        "classification": "active",
        "normalised_pactivity": 6.0,
        "pactivity_basis": "molar_conversion",
        "rejection_reason": None,
        "ledger_status": "skipped:already_ledgered",
        "miner": "fixture",
    }
    chembl_dir = tmp_path / "chembl"
    chembl_dir.mkdir()
    (chembl_dir / "O15164.jsonl").write_text(json.dumps(record) + "\n")
    (chembl_dir / "manifest.json").write_text(
        json.dumps(
            {
                "layout": "per-target-jsonl-v1",
                "max_shard_bytes": 67108864,
                "n_records": 1,
                "n_targets": 1,
                "schema_version": 1,
                "sources": ["chembl"],
                "targets": {
                    "O15164": {
                        "files": ["O15164.jsonl"],
                        "n_records": 1,
                        "retrieval_dates": ["2026-10-31"],
                    }
                },
            }
        )
    )
    return chembl_dir


def _write_fixture_structures(tmp_path: Path) -> Path:
    record = {
        "schema_version": 1,
        "pdb_id": "9AAA",
        "ccd": "TST",
        "ligand_instance": "A/TST",
        "entity_id": "2",
        "retained": True,
        "exclusion_reason": None,
        "heavy_atom_count": 6,
        "smiles": "CNC(C)=O",
        "title": "'fixture structure'",
        "campaign": None,
        "campaign_basis": None,
        "domain_chain": "A",
        "domain_chain_label": "bromodomain",
        "uniprot_accession": "O15164",
        "target_domain_id": "O15164:899-1006",
        "contact_residues": [980],
        "contact_count": 1,
        "contacts_kac_asn": True,
        "kac_asn_position": 980,
        "kac_asn_basis": "fixture",
        "skip_reason": None,
        "retrieval_date": "2026-10-31",
        "retrieved_at": "2026-10-31T00:00:00+00:00",
        "miner": "fixture",
    }
    path = tmp_path / "structure_evidence.jsonl"
    path.write_text(json.dumps(record) + "\n")
    return path


def _write_fixture_csv(tmp_path: Path) -> Path:
    path = tmp_path / "hits.csv"
    path.write_text("hit,smiles\nPlate 9 A1,CC(=O)Nc1ccccc1\nPlate 9 A2,CNC(C)=O\n")
    return path


def test_mini_pipeline_fresh_replay_determinism_and_ref_resolution(tmp_path, library, census):
    """F1 acceptance: the full pipeline run TWICE into two INDEPENDENT fresh
    ledgers (different random row uuids) yields byte-identical artefacts, and
    every committed evidence ref resolves to exactly one row in EACH replay."""

    structure_path = _write_fixture_structures(tmp_path)
    chembl_dir = _write_fixture_chembl(tmp_path)
    fixture_csv = _write_fixture_csv(tmp_path)

    def run(tag: str, *, ledger_tag: str | None = None) -> Path:
        return run_pipeline(
            universe_id="mini_v1",
            fixture_csv=fixture_csv,
            ledger_path=tmp_path / f"ledger_{ledger_tag or tag}.sqlite",
            registry_path=tmp_path / f"compounds_{ledger_tag or tag}.sqlite",
            structure_store_path=structure_path,
            chembl_dir=chembl_dir,
            seed_path=census_module.DEFAULT_SEED_PATH,
            library_path=LIBRARY_PATH,
            census_path=census_module.CENSUS_PATH,
            out_path=tmp_path / f"out_{tag}.jsonl",
        )

    first = run("a")
    second = run("b")  # entirely fresh ledger + registry — new random row uuids
    assert first.read_bytes() == second.read_bytes()

    rows = [json.loads(line) for line in first.read_text().splitlines()]
    assert {r["universe_id"] for r in rows} == {"mini_v1"}
    assert len(rows) == 2
    # the N-methylacetamide query is contained in both fixture binders, cited via
    # stable content-key evidence refs (the canonical writers' provenance chain)
    nmaced = standardise_structure("CNC(C)=O").inchikey
    row = next(r for r in rows if r["compound_id"] == nmaced)
    resolved_uuid_sets: dict[str, dict[str, str]] = {}
    for set_name, evidence_type in (("pdb", "structural_pose"), ("chembl", "direct_measurement")):
        containment = row["sets"][set_name]["containment"]
        assert containment["n_total"] == 1
        assoc = containment["hits"][0]["associations"][0]
        assert assoc["domain_group"] == "ungrouped"
        assert assoc["target_domain_id"] == "O15164:899-1006"
        refs = assoc["evidence_refs"]
        assert len(refs) == 1
        ref = refs[0]
        assert set(ref) == REF_KEYS
        assert ref["evidence_type"] == evidence_type
        # the SAME committed ref resolves to EXACTLY ONE row in each fresh replay
        for tag in ("a", "b"):
            with Ledger(tmp_path / f"ledger_{tag}.sqlite") as led:
                resolution = resolve_evidence_refs(led, [ref])
            assert len(resolution) == 1
            assert len(resolution[0][1]) == 1
            resolved_uuid_sets.setdefault(set_name, {})[tag] = resolution[0][1][0]
    # the underlying raw row ids genuinely differ across replays — the artefact
    # is byte-identical BECAUSE it cites content keys, not uuids.
    for set_name in ("pdb", "chembl"):
        ids = resolved_uuid_sets[set_name]
        assert ids["a"] != ids["b"]
    # replay-idempotent: re-running against the FIRST ledger is a provenance
    # no-op and still reproduces the artefact byte-for-byte.
    again = run("a2", ledger_tag="a")
    assert again.read_bytes() == first.read_bytes()


# -- committed acceptance artefact (task 5.2 verification) ---------------------

@pytest.fixture(scope="module")
def committed_rows():
    path = MATCHES_DIR / f"matches_{FIXTURE_UNIVERSE_ID}.jsonl"
    if not path.exists():
        pytest.skip("committed matches artefact not built", allow_module_level=False)
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def test_committed_artefact_covers_disclosed_hits(committed_rows, census):
    hits = load_fixture_hits(FIXTURE_HITS_CSV)
    expected_ids = {standardise_structure(h.smiles).inchikey for h in hits}
    assert len(hits) == 8
    assert {r["compound_id"] for r in committed_rows} == expected_ids
    assert {r["universe_id"] for r in committed_rows} == {FIXTURE_UNIVERSE_ID}


MMP_HIT_KEYS = {
    "binder_compound_id",
    "transform_hash",
    "query_variable_heavy_atoms",
    "binder_variable",
    "binder_variable_heavy_atoms",
    "associations",
}


def test_committed_artefact_supports_dossier_vocabulary(committed_rows, library, census):
    """Every field hit-triage-report (change 8) renders must be present."""

    for row in committed_rows:
        # motifs (+ per-set prevalence refs)
        for motif in row["motifs"]:
            assert motif["motif_id"] in library.by_id
            assert set(motif["prevalence"]) == {"pdb", "chembl"}
        # F8: coverage block present and internally consistent
        coverage = row["binder_coverage"]
        assert set(coverage) == {"pdb", "chembl"}
        for set_name in ("pdb", "chembl"):
            block = coverage[set_name]
            assert block["n_missing_evidence"] == len(block["missing_evidence_compound_ids"])
            assert block["missing_evidence_compound_ids"] == sorted(
                block["missing_evidence_compound_ids"]
            )
            assert block["n_compounds"] >= block["n_missing_evidence"]
        # the known committed-store gap (13 uncuratable PDB records -> 4 compounds)
        assert coverage["pdb"]["n_missing_evidence"] == 4
        assert coverage["chembl"]["n_missing_evidence"] == 0
        for set_name in ("pdb", "chembl"):
            set_doc = row["sets"][set_name]
            missing_ids = set(coverage[set_name]["missing_evidence_compound_ids"])
            # nn_tanimoto_PDB / nn_tanimoto_ChEMBL: numbers, non-gating
            neighbours = set_doc["nearest_neighbours"]
            assert len(neighbours) >= 1
            assert all(0.0 <= n["tanimoto"] <= 1.0 for n in neighbours)
            # is_substructure_of_PDB_BRD / is_substructure_of_ChEMBL_BRD
            assert isinstance(set_doc["containment"]["n_total"], int)
            for hit in set_doc["containment"]["hits"]:
                assert {"binder_compound_id", "associations"} <= set(hit) <= {
                    "binder_compound_id",
                    "associations",
                    "evidence_missing",
                }
                # F8 marker <=> the binder is in the coverage gap
                assert hit.get("evidence_missing", False) == (
                    hit["binder_compound_id"] in missing_ids
                )
            # F3/F5: MMP hits are non-structural (hash + counts only) and the
            # pre-cap considered count is measurable
            assert set_doc["mmp"]["n_pairs_considered"] >= set_doc["mmp"]["n_total"]
            for hit in set_doc["mmp"]["hits"]:
                assert MMP_HIT_KEYS <= set(hit) <= MMP_HIT_KEYS | {"evidence_missing"}
                assert len(hit["transform_hash"]) == 16
                assert hit.get("evidence_missing", False) == (
                    hit["binder_compound_id"] in missing_ids
                )
            # scaffold record present + sub-300 suppression shape
            scaffold = set_doc["scaffold"]
            assert set(scaffold) == {
                "scaffold_match",
                "informative",
                "reason",
                "n_binder_scaffold_matches",
            }
        # every precedent association threads the group placeholder and cites
        # ONLY stable content-key evidence refs (F1)
        for association in _associations(row):
            assert association["domain_group"] == "ungrouped"
            assert set(association) == {"target_domain_id", "domain_group", "evidence_refs"}
            for ref in association["evidence_refs"]:
                assert set(ref) == REF_KEYS
        # refs are sorted + unique per association (deterministic content keys)
        for association in _associations(row):
            keys = [
                (
                    r["evidence_type"],
                    r["provenance_kind"],
                    r["provenance_ref"],
                    r["compound_id"],
                    r["target_domain_id"],
                )
                for r in association["evidence_refs"]
            ]
            assert len(keys) == len(set(keys))
            assert keys == sorted(keys, key=lambda k: (k[0], k[1], k[2]))


def test_committed_artefact_refs_resolve_in_fresh_ledger_replay(tmp_path):
    """H1 — the change-8 citation-chain acceptance anchor on the REAL corpus.

    Replay the COMMITTED stores into a FRESH ledger + registry, load the
    COMMITTED artefact ``data/chemotypes/matches_<universe>.jsonl``, and assert
    EVERY evidence_ref in EVERY row resolves to exactly one ledger row via
    ``resolve_evidence_refs``. Fail hard if the artefact or stores are missing
    (all paths are ``__file__``-anchored).

    Intentionally the slow offline acceptance test: a full-corpus replay is the
    point (registry curation dominates, ~15 min wall). Cheap-fixture variants
    would not prove the committed citations survive an independent replay of
    the real stores.
    """

    artefact = MATCHES_DIR / f"matches_{FIXTURE_UNIVERSE_ID}.jsonl"
    assert artefact.exists(), f"committed matches artefact missing: {artefact}"
    for required in (
        census_module.DEFAULT_STRUCTURE_STORE,
        Path(census_module.DEFAULT_CHEMBL_DIR) / "manifest.json",
        census_module.DEFAULT_SEED_PATH,
    ):
        assert Path(required).exists(), f"committed store missing: {required}"

    rows = [
        json.loads(line) for line in artefact.read_text().splitlines() if line.strip()
    ]
    assert len(rows) == 8  # the acceptance-facing disclosed fixture set
    refs: list[dict] = []
    by_type: dict[str, int] = {}
    by_set_section: dict[tuple[str, str], int] = {}
    for row in rows:
        for set_name, set_doc in row["sets"].items():
            for section in ("containment", "mmp"):
                for hit in set_doc[section]["hits"]:
                    for association in hit["associations"]:
                        for ref in association["evidence_refs"]:
                            assert set(ref) == REF_KEYS
                            refs.append(ref)
                            by_type[ref["evidence_type"]] = (
                                by_type.get(ref["evidence_type"], 0) + 1
                            )
                            key = (set_name, section)
                            by_set_section[key] = by_set_section.get(key, 0) + 1
    # pin the full citation volume AND structurally-meaningful per-class
    # volumes of the committed artefact: a NON-empty-only check would let a
    # partial loss of citations pass unnoticed (review H1-tail finding).
    assert len(refs) == 80
    assert by_type == {"direct_measurement": 69, "structural_pose": 11}
    assert by_set_section == {
        ("chembl", "containment"): 39,
        ("chembl", "mmp"): 30,
        ("pdb", "containment"): 3,
        ("pdb", "mmp"): 8,
    }

    ledger_path = tmp_path / "ledger.sqlite"
    registry_path = tmp_path / "compounds.sqlite"
    init_ledger_db(ledger_path)
    init_registry_db(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        # fresh full replay of the committed stores (default __file__-anchored paths)
        summary = replay_stores_into_ledger(ledger, registry)
        assert summary["structure_skipped_uncuratable"] == 13
        assert summary["chembl_skipped_uncuratable"] == 0
        resolved = resolve_evidence_refs(ledger, refs)
    # every committed citation resolves to EXACTLY ONE row in the fresh replay
    bad = [(ref, ids) for ref, ids in resolved if len(ids) != 1]
    assert not bad, f"{len(bad)}/{len(refs)} refs did not resolve exactly-once: {bad[:3]}"


def test_chembl_replay_record_level_chemistry_error_skips_and_counts(
    tmp_path, monkeypatch
):
    """H2 (F7): a record-level ``ChemistryError`` escaping the ChEMBL write
    path must skip-and-count at the replay site (matches.py guard) — the
    pipeline completes, the count is reported, remaining records are written.

    The bioactivity writer already skips uncuratable SMILES internally
    (``ledger_writer.py`` per-row guard), so no real input exercises the outer
    guard today; the raise is simulated AT THE WRITER SEAM via monkeypatch —
    precisely the contract the replay-site guard guarantees.
    """

    structure_store_path = _write_fixture_structures(tmp_path)
    chembl_dir = _write_fixture_chembl(tmp_path)
    # a second, poisoned ChEMBL active in the same shard: it passes every
    # replay pre-filter, so it reaches the per-record write call.
    good = json.loads((chembl_dir / "O15164.jsonl").read_text().strip())
    poison = dict(
        good, source_record_id="poison-1", assay_id="CHEMBL999", smiles="c1ccccc1"
    )
    (chembl_dir / "O15164.jsonl").write_text(
        json.dumps(good) + "\n" + json.dumps(poison) + "\n"
    )
    manifest = json.loads((chembl_dir / "manifest.json").read_text())
    manifest["n_records"] = 2
    manifest["targets"]["O15164"]["n_records"] = 2
    (chembl_dir / "manifest.json").write_text(json.dumps(manifest))

    real_write = matches_module.write_bioactivity_rows

    def guarded(records, *args, **kwargs):
        if any(r.get("source_record_id") == "poison-1" for r in records):
            raise ChemistryError("simulated record-level write failure (H2)")
        return real_write(records, *args, **kwargs)

    monkeypatch.setattr(matches_module, "write_bioactivity_rows", guarded)

    ledger_path = tmp_path / "ledger.sqlite"
    registry_path = tmp_path / "compounds.sqlite"
    init_ledger_db(ledger_path)
    init_registry_db(registry_path)
    with Ledger(ledger_path) as ledger, CompoundRegistry(registry_path) as registry:
        # completes WITHOUT raising despite the poisoned record
        summary = replay_stores_into_ledger(
            ledger,
            registry,
            structure_store_path=structure_store_path,
            chembl_dir=chembl_dir,
        )
        # the poisoned record is counted, not fatal
        assert summary["chembl_skipped_uncuratable"] == 1
        # the good record is written normally (plus the fixture structure pose)
        measurements = ledger.query({"evidence_type": "direct_measurement"})
    assert [m["provenance_ref"] for m in measurements] == ["1"]
    assert measurements[0]["provenance_kind"] == "chembl_activity_id"
