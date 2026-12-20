import json
from pathlib import Path

import pytest

from bromodomain_triage.reactions.materialize import Materialization, verify_pins
from bromodomain_triage.reactions.universe import EvidenceFilter, _satisfies_threshold, freeze_universe, load_universe
from bromodomain_triage.targets.seed import load_seed


@pytest.mark.parametrize("basis,relation,expected", [
    ("molar_conversion", "<", True), ("molar_conversion", ">", False),
    ("pre_normalised", ">", True), ("pre_normalised", "<", False),
    ("pre_normalised", "≥", True), ("pre_normalised", "≤", False),
])
def test_bound_direction_depends_on_observable(basis, relation, expected):
    assert _satisfies_threshold({"normalised_pactivity": 7.0, "pactivity_basis": basis, "reported_relation": relation}, 6.0) is expected


def test_pins_reject_modified_and_extra_files(tmp_path, monkeypatch):
    from bromodomain_triage.reactions import materialize
    import hashlib
    monkeypatch.setattr(materialize, "INPUT_ROOTS", ("input",))
    (tmp_path / "input").mkdir()
    p = tmp_path / "input" / "a"
    p.write_bytes(b"abc")
    pins = {"input/a": hashlib.sha256(b"abc").hexdigest()}
    verify_pins(tmp_path, pins)
    p.write_bytes(b"def")
    with pytest.raises(ValueError, match="digest mismatch"):
        verify_pins(tmp_path, pins)
    p.write_bytes(b"abc")
    (p.parent / "extra").write_text("extra")
    with pytest.raises(ValueError, match="inventory"):
        verify_pins(tmp_path, pins)


def test_snapshot_is_frozen_and_rejects_nonbinding_evidence(tmp_path, monkeypatch):
    monkeypatch.setattr("bromodomain_triage.reactions.universe.verify_pins", lambda *args: None)
    domain = load_seed().records[0]
    class Ledger:
        rows = []
        def query(self): return list(self.rows)
    class Registry:
        def get_compound(self, compound_id): return {"parent_smiles": "CC"}
        def inhouse_compound_ids_on_skeleton(self, skeleton): return []
    ledger = Ledger()
    row = {"id": "one", "compound_id": "OTMSDBZUPAUEDD-UHFFFAOYSA-N", "target_domain_id": domain.target_domain_id, "target_sequence": domain.domain_sequence, "measured_on": domain.target_domain_id, "evidence_type": "direct_measurement", "outcome": "active", "infra_note": ""}
    ledger.rows.append(row)
    record = {"assay_type": "B", "reported_type": "Ki", "normalised_pactivity": 7., "pactivity_basis": "molar_conversion", "reported_relation": "="}
    trace = {"kind": "bioactivity", "source": "chembl", "source_record_id": "CHEMBL:1", "record": record}
    materialization = Materialization({"input": "digest"}, {}, {"one": trace}, {})
    one = freeze_universe('.', ledger, Registry(), materialization, evidence_filter=EvidenceFilter(), snapshot_dir=tmp_path)
    assert len(one.document["members"]) == 1
    assert load_universe(tmp_path, one.digest).document["evidence_filter"]["minimum_pactivity"] == 6.0
    frozen = one.path.read_bytes()
    ledger.rows.append({**row, "id": "two", "infra_note": "domain_attribution_unverified"})
    two = freeze_universe('.', ledger, Registry(), materialization, evidence_filter=EvidenceFilter(), snapshot_dir=tmp_path)
    assert one.path.read_bytes() == frozen and one.digest != two.digest
    assert two.document["counts"]["domain_attribution_unverified"] == 1
    three = freeze_universe('.', ledger, Registry(), materialization, evidence_filter=EvidenceFilter(minimum_pactivity=8), snapshot_dir=tmp_path)
    assert three.digest != two.digest and three.document["counts"]["potency_not_certified"] == 1
    assert json.loads(three.path.read_text())["evidence_filter"]["minimum_pactivity"] == 8
    record["reported_type"] = "EC50"
    four = freeze_universe('.', ledger, Registry(), materialization, evidence_filter=EvidenceFilter(), snapshot_dir=tmp_path)
    assert four.document["counts"]["binding_assay_not_established"] == 1
    one.path.write_text("{}")
    with pytest.raises(ValueError, match="integrity"):
        load_universe(tmp_path, one.digest)


@pytest.mark.parametrize("kind", ["similarity", "scaffold", "synonym", "vendor_analogue", "curator_asserted"])
def test_nonbinding_evidence_cannot_be_enabled(kind):
    with pytest.raises(ValueError, match="unsupported evidence types"):
        EvidenceFilter(evidence_types=(kind,))


def test_committed_sources_materialize_and_replay(tmp_path):
    from bromodomain_triage.chemistry import CompoundRegistry
    from bromodomain_triage.chemistry.schema import init_db as init_registry
    from bromodomain_triage.ledger import Ledger, init_db
    from bromodomain_triage.reactions.materialize import committed_input_pins, materialize_public_evidence

    init_db(tmp_path / "ledger.sqlite")
    init_registry(tmp_path / "registry.sqlite")
    pins = committed_input_pins('.')
    with Ledger(tmp_path / "ledger.sqlite") as ledger, CompoundRegistry(tmp_path / "registry.sqlite") as registry:
        m = materialize_public_evidence('.', ledger, registry, pins=pins, max_bioactivity_records=2, max_structure_records=3)
        snapshot = freeze_universe('.', ledger, registry, m, evidence_filter=EvidenceFilter(), snapshot_dir=tmp_path / 'snapshots')
        members = snapshot.document['members']
        assert {member['evidence_type'] for member in members} == {'direct_measurement', 'structural_pose'}
        for member in members:
            record = m.provenance[member['ledger_row_id']]
            assert member['source_record_id'] == record['source_record_id']
            if record['kind'] == 'structure':
                assert record['record']['target_domain_id'] == member['target_domain_id']
            assert record['record']['source_record_id'] == record['source_record_id'] if record['kind'] == 'bioactivity' else record['record']['retained']
        assert m.counts['omitted_by_bound'] > 0 and m.counts['structure_omitted_by_bound'] > 0
        replay = materialize_public_evidence('.', ledger, registry, pins=pins, max_bioactivity_records=2, max_structure_records=3)
        again = freeze_universe('.', ledger, registry, replay, evidence_filter=EvidenceFilter(), snapshot_dir=tmp_path / 'snapshots')
        assert again.digest == snapshot.digest


def test_new_binding_changes_snapshot_and_inhouse_skeleton_takes_precedence(tmp_path, monkeypatch):
    monkeypatch.setattr("bromodomain_triage.reactions.universe.verify_pins", lambda *args: None)
    domain = load_seed().records[0]
    class Ledger:
        rows = []
        def query(self): return list(self.rows)
    class Registry:
        def get_compound(self, compound_id): return {"parent_smiles": "CC"}
        def inhouse_compound_ids_on_skeleton(self, skeleton): return ["confidential"]
    row = {"id": "one", "compound_id": "OTMSDBZUPAUEDD-UHFFFAOYSA-N", "target_domain_id": domain.target_domain_id, "target_sequence": domain.domain_sequence, "measured_on": domain.target_domain_id, "evidence_type": "direct_measurement", "outcome": "active", "infra_note": ""}
    record = {"assay_type": "B", "reported_type": "Ki", "normalised_pactivity": 7., "pactivity_basis": "molar_conversion", "reported_relation": "="}
    trace = {"kind": "bioactivity", "source": "chembl", "source_record_id": "1", "record": record}
    ledger = Ledger()
    ledger.rows.append(row)
    m = Materialization({}, {}, {"one": trace}, {})
    before = freeze_universe('.', ledger, Registry(), m, evidence_filter=EvidenceFilter(), snapshot_dir=tmp_path)
    assert not before.public_compound_ids
    assert before.document["members"][0]["egress_classification"] == "confidential"
    ledger.rows.append({**row, "id": "two"})
    m.provenance["two"] = {**trace, "source_record_id": "2"}
    after = freeze_universe('.', ledger, Registry(), m, evidence_filter=EvidenceFilter(), snapshot_dir=tmp_path)
    assert len(before.document['members']) == 1
    assert len(after.document['members']) == 2 and after.digest != before.digest


def test_freeze_cli_replays_the_same_committed_evidence(tmp_path, capsys):
    from bromodomain_triage.reactions.cli import main

    digests = []
    for name in ("first", "second"):
        assert main(["freeze", "--snapshots", str(tmp_path / name),
                     "--max-bioactivity-records", "2", "--max-structure-records", "3"]) == 0
        result = json.loads(capsys.readouterr().out)
        assert result["public_ligands"] > 0
        digests.append(result["digest"])
    assert digests[0] == digests[1]
