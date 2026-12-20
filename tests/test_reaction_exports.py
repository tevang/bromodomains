import csv
import json
from dataclasses import replace

import pytest

from bromodomain_triage.reactions.annotations import LigandAnnotation
from bromodomain_triage.reactions.exports import GeneratedInput, _step, export_dataset, export_model_inputs
from bromodomain_triage.reactions.store import ReactionStore, StoredReaction
from test_reaction_store import _acquire, _lowe_fixture


def annotation(record, accession="P12345", taxon=9606):
    return LigandAnnotation(record.match.ligand_inchikey, record.universe_digest, accession + ":1-10",
                            accession, 1, 10, "ABCDEFGHIJ", "protein", taxon, None,
                            "scientific_name_unavailable", None, "direct_measurement", ("row",))


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return [{k: json.loads(v) for k, v in row.items()} for row in csv.DictReader(handle)]


def test_dataset_round_trip_and_separate_organisms(tmp_path):
    item = _lowe_fixture(tmp_path)
    record, source = _acquire(tmp_path, item)
    store = ReactionStore(tmp_path / "store")
    store.append([record], sources=[source])
    annotations = [annotation(record), annotation(record, "Q12345", 123)]
    out = tmp_path / "export"
    metadata = {"links": [], "termini": [{"state": "precursor_unresolved"}], "notes": []}
    manifest = export_dataset(store, "text_mined", annotations, out,
                              route_metadata={record.route_id: metadata})
    (row,) = read_csv(out / "steps.csv")
    expected = json.loads((__import__("pathlib").Path(__file__).parent / "fixtures/reaction_exports/expected_mined_step.json").read_text())
    assert {key: row[key] for key in expected} == expected
    assert StoredReaction.from_dict(row["record"]) == record
    route = json.loads((out / "routes.json").read_text())[0]
    assert route["steps"] == [row]
    assert route["termini"] == metadata["termini"]
    assert {a["ncbi_taxon_id"] for a in read_csv(out / "annotations.csv")} == {9606, 123}
    assert row["licence_token"] == source.licence.token
    assert row["attribution"] == source.licence.attribution
    assert manifest["licences"][0]["attribution"] == source.licence.attribution
    assert manifest["counts"] == {"steps": 1, "routes": 1, "annotation_rows": 2}
    with pytest.raises(ValueError):
        export_dataset(store, "all", annotations, out)
    with pytest.raises(ValueError, match="annotations"):
        export_dataset(store, "text_mined", [], out)


def test_generator_output_and_failure_provenance(tmp_path):
    item = _lowe_fixture(tmp_path)
    first, source = _acquire(tmp_path, item)
    second, other = _acquire(tmp_path, item, reported=True, suffix="reported")
    store = ReactionStore(tmp_path / "store")
    store.append([first, second], sources=[source, other])
    out = tmp_path / "model"
    result = export_model_inputs(store, "reported", out, target_format="FlowER elementary steps",
                                 generator_identity="fixture", generator_version="1",
                                 generate=lambda _: [GeneratedInput("[C:1]>>[C:1]|1", "rule-1")])
    assert (out / "model_input.txt").read_text() == "[C:1]>>[C:1]|1\n"
    (line,) = json.loads((out / "model_input_records.json").read_text())
    assert line["template"] == "rule-1" and line["licence_token"] == other.licence.token
    assert result["generator"] == {"identity": "fixture", "version": "1"}
    assert result["failures"] == []
    assert all(term not in json.dumps(result).lower() for term in ("accuracy", "benchmark", "coverage"))
    failure = export_model_inputs(store, "reported", out, target_format="FlowER", generator_identity="fixture",
                                  generator_version="1", generate=lambda _: [])
    (failed_record,) = failure["failures"]
    assert failed_record["record_id"] == second.record_id
    assert failed_record["licence_token"] == other.licence.token
    assert failed_record["reason"] == "ValueError: generator produced no input"
    assert (out / "model_input.txt").read_text() == ""
    with pytest.raises(ValueError):
        export_model_inputs(store, "generated", out, target_format="FlowER", generator_identity="fixture",
                            generator_version="1", generate=lambda _: [])


@pytest.mark.parametrize("line", [
    "[C:1].[H:1]>>[C:1].[H:1]|1",
    "[CH3:1]>>[CH3:1]|1",
    "[C:2]>>[C:2]|1",
    "[C:1]>>[N:1]|1",
    "[C:1]>>[C+:1]|1",
    "[C:1]>>[C:1]|invalid",
])
def test_invalid_mapped_steps_are_reported_as_generation_failures(tmp_path, line):
    record, source = _acquire(tmp_path, _lowe_fixture(tmp_path))
    store = ReactionStore(tmp_path / "store")
    store.append([record], sources=[source])
    out = tmp_path / "model"
    result = export_model_inputs(store, "text_mined", out, target_format="AFM",
                                 generator_identity="fixture", generator_version="1",
                                 generate=lambda _: [GeneratedInput(line, "rule")])
    assert result["failures"][0]["record_id"] == record.record_id
    assert (out / "model_input.txt").read_text() == ""


def test_ord_projection_retains_source_reported_components_and_product_yield(tmp_path):
    record, _ = _acquire(tmp_path, _lowe_fixture(tmp_path))
    reagent = {"reaction_role": "CATALYST", "amount": {"moles": {"value": 2, "units": "MILLIMOLE"}}}
    solvent = {"reaction_role": "SOLVENT", "identifiers": [{"type": "SMILES", "value": "O"}]}
    measurement = {"type": "YIELD", "percentage": {"value": 48}}
    identifiers = [{"type": "SMILES", "value": "CO"}]
    fields = {
        "inputs": {"a": {"components": [reagent, solvent, {"reaction_role": "REACTANT"}]}},
        "outcomes": [{"products": [{"identifiers": identifiers, "measurements": [
            measurement, {"type": "PURITY", "percentage": {"value": 99}},
        ]}]}],
    }
    row = _step(replace(record, source_fields=fields))
    assert row["reagents"] == [reagent] and row["solvent"] == [solvent]
    assert row["reported_yield"] == [{"outcome_index": 0, "product_index": 0,
                                     "product_identifiers": identifiers, "measurement": measurement}]
    assert row["conditions"] is None


def test_manifest_retains_distinct_source_licences(tmp_path):
    from bromodomain_triage.reactions.models import Licence
    from test_reaction_store import _pin

    item = _lowe_fixture(tmp_path)
    first, source = _acquire(tmp_path, item, reported=True)
    other = _pin("other_public", b"other", Licence("CC-BY-SA-4.0", "terms", "other citation"))
    identifier = StoredReaction._id_for(first.record_type, other.fingerprint, first.standardized_record_id,
                                        first.universe_digest, first.route_id, first.route_position, None)
    second = replace(first, record_id=identifier, source=other.source, source_origin=other.origin,
                     source_manifest_digest=other.fingerprint, licence=other.licence)
    store = ReactionStore(tmp_path / "store")
    store.append([first, second], sources=[source, other])
    manifest = export_dataset(store, "reported", [annotation(first)], tmp_path / "out")
    rows = read_csv(tmp_path / "out/steps.csv")
    assert {(row["licence_token"], row["attribution"]) for row in rows} == {
        (source.licence.token, source.licence.attribution), ("CC-BY-SA-4.0", "other citation")}
    assert {(entry["token"], entry["attribution"]) for entry in manifest["licences"]} == {
        (source.licence.token, source.licence.attribution), ("CC-BY-SA-4.0", "other citation")}
