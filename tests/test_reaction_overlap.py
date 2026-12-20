from dataclasses import replace
from hashlib import sha256
from types import SimpleNamespace as NS

import pytest

from bromodomain_triage.reactions.overlap import TrainingInput, compare_overlap, disjoint_split

A = "AAAAAAAAAAAAAA-BBBBBBBBBB-C"
B = "CCCCCCCCCCCCCC-DDDDDDDDDD-E"
C = "FFFFFFFFFFFFFF-GGGGGGGGGG-H"


def participant(role, key):
    return NS(role=role, inchikey=key, status="standardized")


def row(identifier, source, source_id, participants=None, kind="reported"):
    return NS(record_id=identifier, record_type=kind, source=source, source_record_id=source_id,
              participants=tuple(participants or (participant("reactants", A), participant("products", B))),
              standardization_version="parent-v1", rdkit_version="rdkit-1", generator=None)


def training(rows, content=b"pinned", decoder=None):
    return TrainingInput("model-train", sha256(content).hexdigest(), content,
                         decoder or (lambda data: iter(rows)))


def compare(candidates, inputs, **kwargs):
    return compare_overlap(candidates, inputs, record_type="reported", **kwargs)


def test_original_and_cross_corpus_matches_with_provenance_and_disjoint_split():
    same_source = row("one", "uspto", "123")
    same_reaction = row("two", "other", "456", [participant("reactants", C), participant("products", B)])
    unique = row("three", "other", "789", [participant("reactants", B), participant("products", C)])
    inputs = training([row("train1", "uspto", "123", [participant("reactants", B), participant("products", A)]),
                       row("train2", "different", "x", [participant("products", B), participant("reactants", C)])])
    results = compare([same_source, same_reaction, unique], [inputs])
    assert [r.status for r in results] == ["overlap", "overlap", "disjoint"]
    assert [(m.training_input, m.source, m.source_record_id, m.basis) for m in results[0].matches] == [("model-train", "uspto", "123", "source_record")]
    assert [(m.record_id, m.basis) for m in results[1].matches] == [("train2", "overall_reaction")]
    assert disjoint_split([same_source, same_reaction, unique], results, record_type="reported") == (unique,)


def test_incomplete_or_unverified_training_is_unresolved_but_positive_match_wins():
    candidate = row("c", "source", "123")
    absent = TrainingInput("missing", sha256(b"data").hexdigest(), None, lambda _: ())
    corrupt = TrainingInput("corrupt", sha256(b"data").hexdigest(), b"other", lambda _: ())
    def partial(_):
        yield row("match", "source", "123")
        raise ValueError("bad record")
    incomplete = training([], decoder=partial)
    results = compare([candidate], [absent, corrupt, incomplete])
    assert results[0].status == "overlap"
    assert len(results[0].reasons) == 3
    unresolved = compare([candidate], [absent, corrupt])
    assert unresolved[0].status == "unresolved"
    assert disjoint_split([candidate], unresolved, record_type="reported") == ()


def test_identity_completeness_versions_roles_and_multiplicity():
    candidate = row("c", "x", "1", [participant("reactants", A), participant("reactants", A), participant("products", B)])
    changed = row("t", "y", "2", [participant("reactants", A), participant("products", B)])
    assert compare([candidate], [training([changed])])[0].status == "disjoint"
    changed.participants = (participant("reactants", A), participant("agents", A), participant("products", B))
    assert compare([candidate], [training([changed])])[0].status == "disjoint"
    changed.rdkit_version = "other"
    assert compare([candidate], [training([changed])])[0].status == "unresolved"
    changed.rdkit_version = "rdkit-1"
    changed.participants = (NS(role="reactants", inchikey=None, status="parse_failure"), participant("products", B))
    assert compare([candidate], [training([changed])])[0].status == "unresolved"


def test_generated_uses_original_overall_record_and_type_is_enforced():
    parent = row("parent", "uspto", "original")
    generated = row("generated", "generated", "step", kind="generated")
    generated.generator = NS(overall_record_id="parent")
    inputs = training([row("t", "uspto", "original")])
    assert compare_overlap([generated], [inputs], record_type="generated", overall_records=[parent])[0].status == "overlap"
    assert compare_overlap([generated], [inputs], record_type="generated")[0].status == "unresolved"
    with pytest.raises(ValueError):
        compare([generated], [inputs])
    with pytest.raises(ValueError):
        compare([parent], [])
    with pytest.raises(ValueError):
        disjoint_split([parent], (), record_type="reported")


def test_failed_digest_never_decodes_and_duplicate_inputs_refused():
    calls = []
    bad = TrainingInput("bad", sha256(b"expected").hexdigest(), b"different", lambda data: calls.append(data))
    candidate = row("c", "x", "1")
    assert compare([candidate], [bad])[0].status == "unresolved"
    assert calls == []
    with pytest.raises(ValueError):
        compare([candidate], [bad, bad])


def test_generated_training_steps_are_not_mistaken_for_overall_reactions():
    candidate = row("c", "x", "1")
    generated = row("g", "y", "2", kind="generated")
    assert compare([candidate], [training([generated])])[0].status == "unresolved"


def test_explicit_original_mapping_detects_renumbered_mirror():
    candidate = row("c", "original", "123")
    mirror = row("t", "mirror", "renumbered", [participant("reactants", B), participant("products", A)])
    def origin(record):
        if record.source == "mirror":
            return ("original", "123")
        return (record.source, record.source_record_id)
    result = compare_overlap([candidate], [training([mirror])], record_type="reported", original_identity=origin)[0]
    assert result.status == "overlap"
    assert (result.matches[0].source, result.matches[0].source_record_id, result.matches[0].basis) == ("mirror", "renumbered", "source_record")
