"""Public patent index and document boundary tests."""
from dataclasses import replace
from datetime import date
from hashlib import sha256
import json

import pytest

from bromodomain_triage.reactions.adapters import AdapterEvent, AdapterInput
from bromodomain_triage.reactions.egress import ReactionEgressPolicy
from bromodomain_triage.reactions.models import Licence, SourceManifest
from bromodomain_triage.reactions.patents import (
    PatentDisclosure,
    PatentTextSnapshot,
    acquire_patent_text,
    lookup_surechembl,
    lookup_surechembl_bulk,
)
from bromodomain_triage.reactions.sources import LICENCE_REGISTRY

INDEX_URI = "https://ftp.ebi.ac.uk/example/pinned-index"
TEXT_URI = "https://patents.example.org/US1234567A1"
PUBLIC = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
OTHER_STEREO = "RYYVLZVUVIJVGH-JASMDRFOSA-N"
LEGACY_BODY = b"<article>Fixture patent disclosure.</article>"
INDEX = json.dumps({
    "schema": "reactions.surechembl-index.v1",
    "records": [
        {"compound_id": PUBLIC, "publication_id": "US1234567A1", "family_id": "F1",
         "source_record_id": "fixture:1"},
        {"compound_id": PUBLIC, "publication_id": "EP9876543A1", "family_id": "F1",
         "source_record_id": "fixture:2"},
    ],
}).encode()


def manifest(source, uri, content):
    return SourceManifest(
        source=source, distribution="Synthetic fixture", revision="v1",
        retrieved_at="2026-12-20T11:00:00Z", source_uri=uri, sha256=sha256(content).hexdigest(),
        licence=Licence("fixture-terms", "Synthetic input may be used in tests.", "Fixture authors"),
        origin=source, redistribution_allowed=True, automated_extraction_allowed=True,
    )


def test_index_pins_source_attribution_and_returns_unresolved_exact_identity(tmp_path):
    path = tmp_path / "index.json"
    path.write_bytes(INDEX)
    source = manifest("surechembl", INDEX_URI, INDEX)
    first, second, unresolved, completed = lookup_surechembl(source, [PUBLIC, OTHER_STEREO], path=path)
    assert isinstance(first, PatentDisclosure) and isinstance(second, PatentDisclosure)
    assert {first.publication_id, second.publication_id} == {"US1234567A1", "EP9876543A1"}
    assert first.family_id == second.family_id == "F1"
    assert first.index_manifest.sha256 == sha256(INDEX).hexdigest()
    assert first.index_manifest.licence.attribution == "Fixture authors"
    assert unresolved.status == "ligand_unresolved"
    assert completed.status == "completed"
    assert all(not isinstance(entry, AdapterEvent) or entry.record is None
               for entry in (first, second, unresolved, completed))


def test_normalized_index_accepts_a_canonical_release_date():
    source = replace(manifest("surechembl", INDEX_URI, INDEX), revision="2026-11-03")
    *leads, completed = lookup_surechembl(source, [PUBLIC], content=INDEX)
    assert len(leads) == 2 and completed.status == "completed"
    invalid_date = replace(source, revision="2026-02-31")
    assert lookup_surechembl(invalid_date, [PUBLIC], content=INDEX)[0].status == "source_refused"


def test_unpinned_terms_and_content_mismatch_never_resolve_index_lead():
    source = manifest("surechembl", INDEX_URI, INDEX)
    assert lookup_surechembl(replace(source, revision="latest"), [PUBLIC], content=INDEX)[0].status == "source_refused"
    terms = replace(source, licence=LICENCE_REGISTRY["surechembl"])
    assert lookup_surechembl(terms, [PUBLIC], content=INDEX)[0].status == "source_refused"
    bad = lookup_surechembl(source, [PUBLIC], content=INDEX+b" ")[0]
    assert bad.status == "source_integrity_failed"
    assert bad.expected_sha256 == source.sha256


def test_configured_live_index_fetch_does_not_send_ligand_id():
    source = manifest("surechembl", INDEX_URI, INDEX)
    calls = []

    def spy(url, timeout, bound):
        calls.append(url)
        return 200, INDEX

    blocked = lookup_surechembl(source, [PUBLIC], egress=ReactionEgressPolicy(), sender=spy)
    assert blocked[0].status == "source_refused" and calls == []
    policy = ReactionEgressPolicy(
        allow_external_egress=True, allowed_public_hosts={"ftp.ebi.ac.uk"}, public_urls={INDEX_URI},
    )
    accepted = lookup_surechembl(source, [PUBLIC], egress=policy, sender=spy)
    assert isinstance(accepted[0], PatentDisclosure)
    assert calls == [INDEX_URI]


def test_full_text_has_its_own_terms_verified_bytes_and_candidate_type():
    index = manifest("surechembl", INDEX_URI, INDEX)
    (_, lead, _) = lookup_surechembl(index, [PUBLIC], content=INDEX)
    calls = []

    def spy(url, timeout, bound):
        calls.append(url)
        return 200, LEGACY_BODY

    policy = ReactionEgressPolicy(
        allow_external_egress=True, allowed_public_hosts={"patents.example.org"}, public_urls={TEXT_URI},
    )
    publication = lead.publication_id
    source = replace(
        manifest("patent-fixture", TEXT_URI, LEGACY_BODY),
        licence=Licence("fixture-document-terms", "Synthetic patent text may be used in tests.", "Fixture patent authors"),
    )
    assert acquire_patent_text(lead, publication, None, egress=policy, sender=spy).status == "terms_unavailable"
    assert acquire_patent_text(lead, publication, index, egress=policy, sender=spy).status == "terms_unavailable"
    copied_terms = replace(source, licence=index.licence)
    assert acquire_patent_text(lead, publication, copied_terms, egress=policy, sender=spy).status == "terms_unavailable"
    assert acquire_patent_text(lead, "WO123", source, egress=policy, sender=spy).status == "source_refused"
    assert acquire_patent_text(lead, publication, source, content=b"other").status == "source_integrity_failed"
    assert calls == []
    snapshot = acquire_patent_text(lead, publication, source, egress=policy, sender=spy)
    assert isinstance(snapshot, PatentTextSnapshot)
    assert snapshot.content == LEGACY_BODY and snapshot.manifest == source
    assert calls == [TEXT_URI]


def bulk_inputs(tmp_path, *, unresolved_references=False):
    pa = pytest.importorskip("pyarrow")
    pq = pytest.importorskip("pyarrow.parquet")
    tables = {
        "compounds": {"id": [1, 2, 3], "inchi_key": [PUBLIC, OTHER_STEREO, PUBLIC]},
        "patent_compound_map": {"patent_id": [20, 20, 21], "compound_id": [1, 1, 3], "field_id": [1, 5, 6]},
        "patents": {
            "id": [20, 21], "patent_number": ["WO-2011161255-A2", "US-RE47908-E1"],
            "family_id": [1003, -1], "publication_date": [date(2011, 1, 1), None],
        },
    }
    if unresolved_references:
        tables["patent_compound_map"] = {"patent_id": [20, 22, 23], "compound_id": [1, 2, 2], "field_id": [1, 5, 6]}
        tables["patents"] = {
            "id": [20, 23], "patent_number": ["WO-2011161255-A2", None],
            "family_id": [1003, -1], "publication_date": [date(2011, 1, 1), None],
        }
    inputs = []
    for name, rows in tables.items():
        path = tmp_path / f"{name}.parquet"
        pq.write_table(pa.table(rows), path, row_group_size=1)
        uri = f"https://ftp.ebi.ac.uk/pub/databases/chembl/SureChEMBL/bulk_data/2026-11-03/{path.name}"
        inputs.append(AdapterInput(replace(
            manifest("surechembl", uri, path.read_bytes()), revision="2026-11-03",
            licence=LICENCE_REGISTRY["surechembl_ebi_bulk"],
        ), path))
    return inputs


def test_released_bulk_schema_joins_exact_keys_fields_and_patent_families(tmp_path):
    inputs = bulk_inputs(tmp_path)
    *leads, unresolved, completed = lookup_surechembl_bulk(*inputs, [PUBLIC, OTHER_STEREO])
    assert len(leads) == 3 and all(isinstance(lead, PatentDisclosure) for lead in leads)
    assert {lead.compound_id for lead in leads} == {PUBLIC}
    assert [lead.publication_id for lead in leads] == ["WO-2011161255-A2", "WO-2011161255-A2", "US-RE47908-E1"]
    assert [lead.family_id for lead in leads] == ["1003", "1003", None]
    assert [lead.source_field_id for lead in leads] == [1, 5, 6]
    assert [lead.source_record_id for lead in leads] == ["20:1:1", "20:1:5", "21:3:6"]
    assert [lead.publication_date for lead in leads] == ["2011-01-01", "2011-01-01", None]
    assert leads[0].index_manifest == inputs[1].manifest
    assert leads[0].companion_manifests == (inputs[0].manifest, inputs[2].manifest)
    assert leads[0].index_manifest.licence.token == "CC-BY-4.0"
    assert unresolved.status == "ligand_unresolved" and unresolved.source_location == OTHER_STEREO
    assert completed.status == "completed"


def test_bulk_rejects_mixed_release_and_tampered_asset_without_leads(tmp_path):
    compounds, mapping, patents = bulk_inputs(tmp_path)
    mixed = replace(compounds, manifest=replace(compounds.manifest, revision="2026-11-04"))
    result, = lookup_surechembl_bulk(mixed, mapping, patents, [PUBLIC])
    assert result.status == "source_refused"
    mapping.path.write_bytes(mapping.path.read_bytes() + b"x")
    result, = lookup_surechembl_bulk(compounds, mapping, patents, [PUBLIC])
    assert result.status == "source_integrity_failed"
    assert result.expected_sha256 == mapping.manifest.sha256


def test_bulk_reports_unresolved_patent_associations_alongside_verified_leads(tmp_path):
    inputs = bulk_inputs(tmp_path, unresolved_references=True)
    lead, missing, invalid, unresolved, completed = lookup_surechembl_bulk(*inputs, [PUBLIC, OTHER_STEREO])
    assert lead.publication_id == "WO-2011161255-A2" and lead.compound_id == PUBLIC
    assert missing.status == invalid.status == "parse_failure"
    assert missing.source_location == inputs[1].manifest.source_uri + "#association=22:2:5"
    assert "missing document" in missing.reason
    assert invalid.source_location == inputs[1].manifest.source_uri + "#association=23:2:6"
    assert "invalid source publication identifier" in invalid.reason
    assert unresolved.status == "ligand_unresolved" and unresolved.source_location == OTHER_STEREO
    assert "without a verified publication record" in unresolved.reason
    assert completed.status == "completed"
