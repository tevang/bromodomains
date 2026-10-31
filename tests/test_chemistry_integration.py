"""End-to-end test for the chemistry-curation capability (task 4.1).

Vendor salt + PDB free base + in-house plate/well registration of the same
fragment resolve to one compound_id with three aliases and correct
provenance; the registry survives close/re-open. Offline throughout.
"""

from __future__ import annotations

from bromodomain_triage.chemistry import CompoundRegistry, curate_structure, init_db

#: 1-methylpiperazine, one fragment arriving via three realistic routes.
VENDOR_SALT = "CN1CCNCC1.Cl"
PDB_FREE_BASE = "CN1CCNCC1"
INHOUSE_PROTONATED = "C[NH+]1CCNCC1.[Cl-]"


def test_end_to_end_one_fragment_three_sources(tmp_path):
    db_path = tmp_path / "compounds.sqlite"
    init_db(db_path)

    vendor_id = curate_structure(
        VENDOR_SALT,
        source_kind="vendor",
        library_or_catalogue="Enamine building blocks",
        registry_path=db_path,
    )
    pdb_id = curate_structure(
        PDB_FREE_BASE,
        source_kind="pdb",
        library_or_catalogue="PDB 5ABC ligand",
        registry_path=db_path,
    )
    inhouse_id = curate_structure(
        INHOUSE_PROTONATED,
        source_kind="in_house",
        library_or_catalogue="in-house DSI-poised library",
        plate="P7",
        well="E6",
        note="NMR fragment screen batch 12",
        registry_path=db_path,
    )

    assert vendor_id == pdb_id == inhouse_id
    compound_id = vendor_id

    with CompoundRegistry(db_path) as registry:
        assert registry.count_compounds() == 1
        compound = registry.get_compound(compound_id)
        assert compound is not None
        assert compound["parent_smiles"] == "CN1CCNCC1"
        aliases = registry.get_aliases(compound_id)
        assert len(aliases) == 3
        by_form = {a["source_form"]: a for a in aliases}
        assert set(by_form) == {VENDOR_SALT, PDB_FREE_BASE, INHOUSE_PROTONATED}
        assert by_form[VENDOR_SALT]["source_kind"] == "vendor"
        assert (
            by_form[VENDOR_SALT]["library_or_catalogue"]
            == "Enamine building blocks"
        )
        assert by_form[PDB_FREE_BASE]["source_kind"] == "pdb"
        inhouse = by_form[INHOUSE_PROTONATED]
        assert inhouse["source_kind"] == "in_house"
        assert inhouse["plate"] == "P7"
        assert inhouse["well"] == "E6"
        assert inhouse["note"] == "NMR fragment screen batch 12"

    # Registry re-open preserves everything.
    with CompoundRegistry(db_path) as registry:
        assert registry.count_compounds() == 1
        assert registry.get_compound(compound_id)["parent_smiles"] == "CN1CCNCC1"
        assert len(registry.get_aliases(compound_id)) == 3
        assert registry.get_alerts(compound_id) == []
