"""Integration checks for source failures in the public corpus scan."""

from hashlib import sha256
import json
from pathlib import Path

import pytest

from bromodomain_triage.orchestration.models import canonical_json, fingerprint
from bromodomain_triage.reactions.scan import scan_inventory


@pytest.mark.parametrize(('supply_lowe', 'failure'), [
    (False, 'source_unavailable'),
    (True, 'source_integrity_failed'),
])
def test_scan_receipts_preserve_independent_sources(tmp_path, supply_lowe, failure):
    lowe_member = '1976_Sep2016_USPTOgrants_smiles.rsmi'
    if supply_lowe:
        (tmp_path / 'lowe-grants.7z').write_bytes(b'tampered archive')
        (tmp_path / lowe_member).write_bytes(b'tampered member')
    ord_member = 'data/ord-first-3.parquet'
    ord_path = tmp_path / 'ord-data' / ord_member
    ord_path.parent.mkdir(parents=True)
    excerpt = Path(__file__).parent / 'fixtures' / 'reaction_corpora' / ord_path.name
    ord_path.write_bytes(excerpt.read_bytes())
    inventory = tmp_path / 'inventory.json'
    inventory.write_text(json.dumps([
        {'source': 'uspto', 'member': lowe_member, 'distribution': 'fixture Lowe',
         'revision': 'v1', 'url': 'https://example.org/uspto',
         'archive_sha256': 'a' * 64, 'member_sha256': 'b' * 64},
        {'source': 'ord', 'member': ord_member, 'distribution': 'fixture ORD',
         'revision': 'd' * 40, 'url': 'https://example.org/ord',
         'sha256': sha256(ord_path.read_bytes()).hexdigest()},
    ]))
    document = {'schema_version': 1, 'members': []}
    snapshot = tmp_path / f'{fingerprint(document)}.json'
    snapshot.write_text(canonical_json(document))
    output = tmp_path / 'scan'

    scan_inventory(inventory, tmp_path, snapshot, output, workers=1)

    receipt = json.loads((output / 'scan-run.json').read_bytes())
    assert receipt['complete'] is False
    assert receipt['processed'] == [ord_member]
    assert receipt['failed'] == [[lowe_member, 0, {failure: 1}]]
    assert receipt['failure_details'][0]['status'] == failure
    if supply_lowe:
        assert receipt['failure_details'][0]['expected_sha256'] == 'a' * 64
