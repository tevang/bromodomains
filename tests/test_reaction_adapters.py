from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path

import pytest

from bromodomain_triage.reactions.adapters import AdapterInput, iter_cleaned, iter_lowe, iter_ord
from bromodomain_triage.reactions.models import SourceManifest
from bromodomain_triage.reactions.sources import LICENCE_REGISTRY


def digest(data):
    return sha256(data).hexdigest()


def manifest(data, source="uspto", revision="v1"):
    return SourceManifest(source, source, revision, "2026-01-01", "https://example.org/data",
                          digest(data), LICENCE_REGISTRY[source], source, True, True)


def lowe_item(tmp_path, text):
    archive = tmp_path / "archive.7z"
    archive.write_bytes(b"verified archive")
    member = tmp_path / "reactions.rsmi"
    member.write_text(text)
    return AdapterInput(manifest(archive.read_bytes()), member, archive, member.name,
                        digest(member.read_bytes()), "verified extraction by operator")


def test_lowe_stream_roles_cxsmiles_yield_and_failures(tmp_path):
    item = lowe_item(tmp_path, "ReactionSmiles\tPatentNumber\tParagraphNum\tYear\tTextMinedYield\tCalculatedYield\n"
                     "C.O>N>CO |f:1.2|\tUS1\tp2\t2001\t60\t99\n"
                     "broken\tUS2\t\t\t\t\n")
    events = list(iter_lowe(item))
    assert [e.status for e in events] == ["record", "parse_failure", "completed"]
    fields = events[0].record.fields
    assert fields["reaction_smiles"] == "C.O>N>CO |f:1.2|"
    assert fields["source_roles"] == {"reactants": "C.O", "agents": "N", "products": "CO"}
    assert fields["normalized_roles"] is None
    assert fields["reported_yield"] == "60" and fields["calculated_yield"] == "99"
    assert events[0].record.licence == item.manifest.licence


def test_no_records_when_input_tampered_or_refused(tmp_path):
    item = lowe_item(tmp_path, "bad")
    item.path.write_text("tampered")
    assert [e.status for e in iter_lowe(item)] == ["source_integrity_failed"]
    assert [e.status for e in iter_lowe(replace(item, manifest=replace(item.manifest, origin="Reaxys")))] == ["source_refused"]


@pytest.mark.parametrize("revision", ["latest", "main", "abcd1234"])
def test_cleaned_redistribution_rejects_floating_revisions(tmp_path, revision):
    item = lowe_item(tmp_path, "unused")
    item = replace(item, manifest=replace(item.manifest, revision=revision))
    assert [event.status for event in iter_cleaned(item, format="lowe")] == ["source_refused"]


def test_ord_stream_preserves_present_and_absent_fields(tmp_path):
    pytest.importorskip("ord_schema")
    from ord_schema.proto import dataset_pb2
    from ord_schema.proto import reaction_pb2
    from ord_schema.parquet import save_dataset

    dataset = dataset_pb2.Dataset(name="test", description="test")
    reaction = dataset.reactions.add(reaction_id="ord-123")
    reagent = reaction.inputs["reagent"].components.add(reaction_role=reaction_pb2.ReactionRole.REAGENT)
    reagent.amount.moles.value = 0.125
    reagent.amount.moles.units = reagent.amount.moles.MILLIMOLE
    solvent = reaction.inputs["solvent"].components.add(reaction_role=reaction_pb2.ReactionRole.SOLVENT)
    solvent.identifiers.add(type=reaction_pb2.CompoundIdentifier.NAME, value="ethanol")
    reaction.conditions.details = "under ambient pressure"
    reaction.provenance.is_mined = True
    dataset.reactions.add(reaction_id="ord-124")
    path = tmp_path / "ord.parquet"
    save_dataset(dataset, path)
    item = AdapterInput(manifest(path.read_bytes(), "ord", "a" * 40), path)
    events = list(iter_ord(item))
    assert [e.status for e in events] == ["record", "record", "completed"]
    record, sparse = (event.record for event in events[:2])
    assert record.source_record_id == "ord-123"
    inputs = record.fields["inputs"]
    assert inputs["reagent"]["components"][0] == {
        "reaction_role": "REAGENT", "amount": {"moles": {"value": 0.125, "units": "MILLIMOLE"}}
    }
    assert inputs["solvent"]["components"][0] == {
        "reaction_role": "SOLVENT", "identifiers": [{"type": "NAME", "value": "ethanol"}]
    }
    assert record.fields["conditions"] == {"details": "under ambient pressure"}
    assert set(sparse.fields) == {"reaction_id"}
    assert record.licence == LICENCE_REGISTRY["ord"]
    assert record.record_type == "text_mined"
    assert sparse.record_type == "unclassified"


_EXCERPTS = Path(__file__).parent / "fixtures" / "reaction_corpora"


@pytest.mark.parametrize("source,pinned", [("uspto", False), ("uspto", True), ("ord", False), ("ord", True)])
def test_original_corpus_excerpts_preserve_record_locations_and_attribution(source, pinned):
    observed = json.loads((_EXCERPTS / "manifest.json").read_bytes())[source]
    excerpt = _EXCERPTS / observed["excerpt_member"]
    if source == "ord":
        pytest.importorskip("ord_schema")
        pin = manifest(excerpt.read_bytes(), source, observed["revision"])
        assert pin.sha256 == observed["excerpt_sha256"]
        item = AdapterInput(pin, excerpt)
        expected = observed["reaction_ids"]
        direct_adapter = iter_ord
    else:
        archive = _EXCERPTS / observed["excerpt_archive"]
        pin = manifest(archive.read_bytes(), source, observed["revision"])
        assert pin.sha256 == observed["excerpt_archive_sha256"]
        item = AdapterInput(pin, excerpt, archive, excerpt.name, observed["excerpt_member_sha256"],
                            "First three original source lines packaged as an offline test excerpt")
        expected = [f"{excerpt.name}:{line}" for line in (2, 3, 4)]
        direct_adapter = iter_lowe
    events = list(iter_cleaned(item, format="lowe" if source == "uspto" else "ord")
                  if pinned else direct_adapter(item))
    assert events[-1].status == "completed"
    assert [event.record.source_record_id for event in events[:-1]] == expected
    assert all(event.record.licence.token == observed["licence_token"] for event in events[:-1])
