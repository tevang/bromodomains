"""Route traversal preserves source facts and reports every termination."""
from bromodomain_triage.reactions.adapters import CorpusRecord
from bromodomain_triage.reactions.matching import LigandMatch, ReactionStandardizer
from bromodomain_triage.reactions.models import Licence
from bromodomain_triage.reactions.product_index import ProductIndex
from bromodomain_triage.reactions.routes import DocumentedLink, reconstruct_routes


LICENCE = Licence("fixture", "fixture terms", "fixture attribution")


def reaction(number, smiles):
    record = CorpusRecord("fixture", number, LICENCE, number, smiles,
                          {"reaction_smiles": smiles})
    return ReactionStandardizer("universe").standardize(record)


def match(record, comparison="full_inchikey"):
    index, product = next((i, p) for i, p in enumerate(record.participants)
                          if p.role == "products")
    ligand = product.inchikey if comparison == "full_inchikey" else product.inchikey[:15] + "ABCDEFGHIJ-A"
    return LigandMatch(record.record_id, record.universe_digest, index,
                       product.inchikey, ligand, comparison, ("ligand",),
                       product.before_sha256, product.after_sha256)


def test_cycle_and_source_provenance(tmp_path):
    root = reaction("root", "CC>>CCC")
    upstream = reaction("upstream", "CCC>>CC")
    with ProductIndex(tmp_path / "products.sqlite", "universe") as index:
        index.add([root, upstream])
        result = reconstruct_routes(index, match(root), max_depth=5)
    route = result.routes[0]
    assert len({step.record.record_id for step in route.steps}) == len(route.steps) == 2
    assert [step.position for step in route.steps] == [1, 2]
    assert route.steps[1].parent_product == root.participants[0].inchikey
    assert route.links[0].basis == "corpus_derived"
    assert {route.links[0].downstream_record_id, route.links[0].upstream_record_id} == {root.record_id, upstream.record_id}
    assert "cycle_detected" in route.notes
    assert any(gap.state == "cycle_detected" for gap in route.termini)


def test_documented_link_requires_explicit_evidence(tmp_path):
    root = reaction("root", "CC>>CCC")
    upstream = reaction("upstream", "C>>CC")
    with ProductIndex(tmp_path / "products.sqlite", "universe") as index:
        index.add([root, upstream])
        result = reconstruct_routes(index, match(root), max_depth=3,
            documented_links=(DocumentedLink(root.record_id, upstream.record_id,
                                             "primary evidence, scheme 1"),))
    assert result.routes[0].links[0].basis == "documented_route_order"
    assert result.routes[0].links[0].evidence == "primary evidence, scheme 1"


def test_unresolved_and_depth_termini_are_explicit(tmp_path):
    root = reaction("root", "CC>>CCC")
    upstream = reaction("upstream", "C>>CC")
    with ProductIndex(tmp_path / "products.sqlite", "universe") as index:
        index.add([root, upstream])
        unresolved = reconstruct_routes(index, match(root), max_depth=3)
        limited = reconstruct_routes(index, match(root), max_depth=1)
    assert any(gap.state == "precursor_unresolved" for gap in unresolved.routes[0].termini)
    assert unresolved.gap_count >= 1
    assert any(gap.state == "depth_limited" for gap in limited.routes[0].termini)
    assert len(limited.routes[0].steps) == 1
    assert unresolved.routes[0].steps[-1].record == upstream
    assert upstream.source_record.fields == {"reaction_smiles": "C>>CC"}


def test_alternatives_and_stable_ids_with_explicit_branch_cap(tmp_path):
    root = reaction("root", "CC>>CCC")
    first = reaction("first", "C>>CC")
    second = reaction("second", "O>>CC")
    with ProductIndex(tmp_path / "products.sqlite", "universe") as index:
        index.add([root, second, first])
        a = reconstruct_routes(index, match(root, "inchikey_block"), max_depth=2, max_routes=1)
        b = reconstruct_routes(index, match(root, "inchikey_block"), max_depth=2, max_routes=1)
    assert a == b
    assert a.routes[0].match.comparison == "inchikey_block"
    assert a.routes[0].route_id
    assert a.truncated is True
    assert any(gap.state == "branch_limited" for gap in a.routes[0].termini)


def test_reactant_branches_are_combinations_and_agents_never_expand(tmp_path):
    root = reaction("root", "CC.O>N>CCC")
    first = reaction("first", "C>>CC")
    second = reaction("second", "F>>O")
    agent_producer = reaction("agent", "Cl>>N")
    with ProductIndex(tmp_path / "products.sqlite", "universe") as index:
        index.add([root, first, second, agent_producer])
        result = reconstruct_routes(index, match(root), max_depth=3)
    assert len(result.routes) == 1
    assert {s.record.record_id for s in result.routes[0].steps} == {
        root.record_id, first.record_id, second.record_id}
    assert len(result.routes[0].links) == 2


def test_ord_binary_source_is_safe_in_route_identifier(tmp_path):
    record = CorpusRecord("fixture", "binary", LICENCE, "binary", b"source bytes",
                          {"reaction_smiles": "CC>>CCC"})
    root = ReactionStandardizer("universe").standardize(record)
    with ProductIndex(tmp_path / "products.sqlite", "universe") as index:
        index.add([root])
        route = reconstruct_routes(index, match(root), max_depth=2).routes[0]
    assert route.steps[0].record.source_record.raw == b"source bytes"
    assert route.route_id
