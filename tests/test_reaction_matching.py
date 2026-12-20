from dataclasses import replace
from hashlib import sha256

import pytest

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.orchestration.models import canonical_json, fingerprint
from bromodomain_triage.reactions import matching
from bromodomain_triage.reactions.adapters import AdapterEvent, CorpusRecord
from bromodomain_triage.reactions.matching import LigandMatcher, ReactionStandardizer, iter_normalized
from bromodomain_triage.reactions.product_index import ProductIndex
from bromodomain_triage.reactions.sources import LICENCE_REGISTRY
from bromodomain_triage.reactions.universe import UniverseSnapshot


def snapshot(tmp_path, *ligands):
    members = []
    for smiles, ledger_id in ligands:
        parent = standardise_structure(smiles)
        members.append({"compound_id": parent.inchikey, "parent_smiles": parent.parent_smiles,
                        "ledger_row_id": ledger_id})
    document = {"members": members}
    digest = fingerprint(document)
    return UniverseSnapshot(digest, tmp_path / (digest + ".json"), canonical_json(document))


def lowe(smiles, ordinal=1):
    location = f"archive.rsmi:{ordinal}"
    sides = smiles.split()[0].split(">")
    roles = dict(zip(("reactants", "agents", "products"), sides))
    return CorpusRecord("uspto", location, LICENCE_REGISTRY["uspto"], location, {"ReactionSmiles": smiles},
                        {"reaction_smiles": smiles, "source_roles": roles})


def test_entry_standardizes_map_free_chemistry_once_and_preserves_every_hash(tmp_path, monkeypatch):
    universe = snapshot(tmp_path, ("CO", "ref"))
    calls = []

    def spy(value):
        calls.append(value)
        return standardise_structure(value)

    monkeypatch.setattr(matching, "standardise_structure", spy)
    standardizer = ReactionStandardizer(universe.digest)
    source = lowe("[CH3:1][OH:2]>O>[CH3:3][OH:4].[CH3:5][OH:6]")
    reaction = standardizer.standardize(source)
    assert reaction.status == "standardized"
    assert reaction.source_record == source
    assert calls == ["[CH3][OH]", "O"]
    assert len({p.before_sha256 for p in reaction.participants}) == 4
    for part in reaction.participants:
        assert part.before_sha256 == sha256(part.source_structure.encode()).hexdigest()
        assert len(part.after_sha256) == 64
    assert reaction.participants[0].after_sha256 == reaction.participants[2].after_sha256
    with pytest.raises(TypeError, match="entry"):
        standardizer.standardize(reaction)
    found = LigandMatcher(universe).match(reaction)
    assert [(match.participant_index, match.comparison) for match in found] == [
        (2, "full_inchikey"), (3, "full_inchikey")]
    assert found[0].after_sha256 == reaction.participants[2].after_sha256
    assert found[0].before_sha256 == reaction.participants[2].before_sha256
    assert calls == ["[CH3][OH]", "O"]


@pytest.mark.parametrize("product", ["C[C@@H](O)F", "CC(O)F", "[13CH3][C@H](O)F"])
def test_stereo_or_isotope_difference_leaves_binding_on_ledger_identity(tmp_path, product):
    universe = snapshot(tmp_path, ("C[C@H](O)F", "ledger:b"), ("C[C@H](O)F", "ledger:a"))
    reaction = ReactionStandardizer(universe.digest).standardize(lowe(f"C>>{product}"))
    (hit,) = LigandMatcher(universe).match(reaction)
    assert hit.comparison == "inchikey_block" and hit.is_candidate
    assert hit.product_inchikey[:14] == hit.ligand_inchikey[:14]
    assert hit.product_inchikey != hit.ligand_inchikey == hit.binding_subject_inchikey
    assert hit.ledger_row_ids == ("ledger:a", "ledger:b")


def test_same_first_block_still_requires_the_allowed_parent_graph(tmp_path):
    # Force a synthetic block collision to exercise the graph qualification.
    universe = snapshot(tmp_path, ("CCO", "ledger"))
    normalized = ReactionStandardizer(universe.digest).standardize(lowe("C>>C[C@H](O)F"))
    product = normalized.participants[-1]
    ligand_key = universe.document["members"][0]["compound_id"]
    forced_collision = replace(product, inchikey=ligand_key[:-1] + ("M" if ligand_key[-1] == "N" else "N"))
    assert LigandMatcher(universe).match(replace(normalized, participants=(forced_collision,))) == ()


def test_product_similarity_scaffold_names_and_reactant_identity_cannot_admit(tmp_path):
    universe = snapshot(tmp_path, ("Cc1ccc(O)cc1", "ledger"))
    standardizer = ReactionStandardizer(universe.digest)
    matcher = LigandMatcher(universe)
    assert not matcher.match(standardizer.standardize(lowe("Cc1ccc(O)cc1>O>CCc1ccc(F)cc1")))
    ordinal = {"outcomes": [{"products": [{"identifiers": [{"type": "NAME", "value": "p-Cresol"}]}]}]}
    source = CorpusRecord("ord", "ord-1", LICENCE_REGISTRY["ord"], "shard.parquet:1", b"record", ordinal)
    name_only = standardizer.standardize(source)
    assert name_only.status == "missing_product_structure"
    assert name_only.participants[0].status == "missing_structure"
    assert not matcher.match(name_only)


def test_cx_grouping_retains_source_form_and_relative_stereo_never_becomes_exact(tmp_path):
    universe = snapshot(tmp_path, ("C[C@H](O)F", "ledger"))
    standardizer = ReactionStandardizer(universe.digest)
    source = lowe("C>>C[C@H](O)F.[Cl-] |f:1.2,&1:2|")
    reaction = standardizer.standardize(source)
    assert reaction.cx_fragment_groups == ((1, 2),)
    assert reaction.source_record.fields["source_roles"]["products"] == "C[C@H](O)F.[Cl-]"
    assert reaction.source_record.raw == {"ReactionSmiles": "C>>C[C@H](O)F.[Cl-] |f:1.2,&1:2|"}
    product = reaction.participants[-1]
    assert product.source_locations == ("fragment[1]", "fragment[2]")
    assert product.parent_smiles == "CC(O)F"
    assert LigandMatcher(universe).match(reaction)[0].is_candidate
    cross = standardizer.standardize(lowe("C.O>N>CO |f:1.2|"))
    assert cross.cx_fragment_groups == ((1, 2),)
    assert [part.source_role for part in cross.participants] == ["reactants", "reactants", "agents", "products"]
    assert standardizer.standardize(lowe("C>>CC |f:1.7|")).status == "parse_failure"


def test_ord_records_exact_structures_roles_and_explicit_missing_structures(tmp_path):
    universe = snapshot(tmp_path, ("CO", "ref"))
    data = {"inputs": {"feed": {"components": [
        {"reaction_role": "REACTANT", "identifiers": [{"type": "INCHI", "value": "InChI=1S/CH4/h1H4"}]},
        {"reaction_role": "SOLVENT", "amount": {"volume": {"value": 10.0}}},
    ]}}, "outcomes": [{"products": [{"identifiers": [{"type": "SMILES", "value": "CO"}]}]}]}
    source = CorpusRecord("ord", "ord-1", LICENCE_REGISTRY["ord"], "shard.parquet:1", b"\x00\x82", data)
    normalized = ReactionStandardizer(universe.digest).standardize(source)
    assert normalized.status == "partial"
    reactant, solvent, product = normalized.participants
    assert (reactant.parent_smiles, reactant.source_role) == ("C", "REACTANT")
    assert (solvent.role, solvent.source_role, solvent.status) == ("agents", "SOLVENT", "missing_structure")
    assert solvent.before_sha256 is solvent.after_sha256 is None
    assert product.source_role is None and product.role == "products"
    assert "conditions" not in normalized.source_record.fields and normalized.source_record.fields == data
    assert len(LigandMatcher(universe).match(normalized)) == 1


def test_lazy_stream_counts_parse_missing_and_adapter_failures_explicitly(tmp_path):
    universe = snapshot(tmp_path, ("CO", "ref"))
    source = lowe("C>>J")
    normalized = iter_normalized((
        AdapterEvent("record", source.source_location, source),
        AdapterEvent("source_unavailable", "archive.rsmi", reason="unfinished shard"),
    ), ReactionStandardizer(universe.digest), LigandMatcher(universe))
    first = next(normalized)
    assert first.record.status == "parse_failure" and not first.matches
    failure = first.record.participants[-1]
    assert failure.status == "parse_failure" and len(failure.before_sha256) == 64
    assert failure.after_sha256 is None and failure.reason
    second = next(normalized)
    assert second.adapter_event.status == "source_unavailable" and second.record is None
    with pytest.raises(StopIteration):
        next(normalized)


def test_product_index_roundtrips_occurrences_and_provenance_without_chemistry(tmp_path, monkeypatch):
    universe = snapshot(tmp_path, ("CO", "ref"))
    standardizer = ReactionStandardizer(universe.digest)
    lowe_record = standardizer.standardize(lowe("[CH4:7]>>[CH3:7]O.CO"))
    lookup_key = lowe_record.participants[-1].inchikey
    ord_record = standardizer.standardize(CorpusRecord("ord", "ord-1", LICENCE_REGISTRY["ord"],
        "shard.parquet:1", b"\x08\x82", {"outcomes": [{"products": [{"identifiers": [
            {"type": "SMILES", "value": "CO"},
        ]}]}]},))

    def forbidden(*_args):
        pytest.fail("downstream lookup attempted to standardize a participant")

    monkeypatch.setattr(matching, "standardise_structure", forbidden)
    with ProductIndex(tmp_path / "products.sqlite", universe.digest) as index:
        assert index.add(iter((lowe_record, ord_record)), batch_size=1) == 2
        assert index.add(iter((lowe_record, ord_record))) == 0
        assert index.get(lowe_record.record_id) == lowe_record
        assert index.get(ord_record.record_id) == ord_record
        assert index.get("missing") is None
    with ProductIndex(tmp_path / "products.sqlite", universe.digest) as index:
        expected = sorted(((lowe_record.record_id, 1), (lowe_record.record_id, 2), (ord_record.record_id, 0)))
        assert [(record.record_id, part) for record, part in index.producers(lookup_key)] == expected
        assert list(index.producers(lowe_record.participants[0].inchikey)) == []
    with pytest.raises(ValueError, match="different universe"):
        ProductIndex(tmp_path / "products.sqlite", "different")
