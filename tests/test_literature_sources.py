"""Retrieved full-text admission and byte-exact offline snapshot replay."""
from __future__ import annotations

import hashlib
import json

import pytest

from bromodomain_triage.literature.network import EgressPolicy, ServiceUnavailable
from bromodomain_triage.literature.sources import (
    EuropePMCSourceAdapter,
    LicensedLocalSourceAdapter,
    SourceSnapshotStore,
    sha256_bytes,
)
from bromodomain_triage.orchestration.errors import ContractError
from tests.test_literature_models import candidate


def metadata(doi="10.1234/Public.Synthetic"):
    return {
        "resultList": {
            "result": [{
                "id": "synthetic-1",
                "doi": doi,
                "pmid": "SYNTH1",
                "pmcid": "PMC1",
                "title": "Synthetic public fixture",
                "journalTitle": "Fixture journal",
                "isOpenAccess": "Y",
                "version": "v1",
            }]
        }
    }


def admit(content=b"<article><body>v1</body></article>", version="v1"):
    return EuropePMCSourceAdapter().admit_cached(
        "10.1234/public.synthetic", metadata(), content,
        content_uri="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC1/fullTextXML",
        retrieved_at="2026-01-05T12:00:00+00:00",
        licence="CC BY 4.0", terms="fixture; processing permitted",
        request_sha256=hashlib.sha256(b"request").hexdigest(), version=version,
    )


def test_exact_version_and_source_hash_bind_candidate_not_other_version(tmp_path):
    content_v1 = b"<article><body>v1</body></article>"
    content_v2 = b"<article><body>v2 changed</body></article>"
    first = admit(content_v1, "v1")
    second = admit(content_v2, "v2")
    store = SourceSnapshotStore(tmp_path / "snapshots")
    store.save(first, content_v1)
    store.save(second, content_v2)
    extracted = candidate(first)
    assert extracted.binds_source(first)
    assert not extracted.binds_source(second)
    loaded = store.load(first.doi, first.content_sha256)
    assert loaded.snapshot_fingerprint == first.snapshot_fingerprint
    assert store.content(loaded) == content_v1
    assert loaded.content_sha256 == sha256_bytes(content_v1)


def test_snapshot_tampering_cross_version_request_and_cache_miss_fail(tmp_path):
    content = b"<article><body>v1</body></article>"
    doc = admit(content)
    store = SourceSnapshotStore(tmp_path)
    store.save(doc, content)
    (tmp_path / doc.content_sha256 / "content.bin").write_bytes(b"tampered")
    with pytest.raises(ContractError, match="digest/byte length"):
        store.load(doc.doi, doc.content_sha256)
    with pytest.raises((ContractError, ServiceUnavailable)):
        store.load(doc.doi, "0" * 64)


def test_abstract_non_open_access_and_missing_terms_are_not_full_text():
    with pytest.raises(ContractError, match="abstract|full-text"):
        admit(b"abstract only")
    denied = metadata()
    denied["resultList"]["result"][0]["isOpenAccess"] = "N"
    with pytest.raises(ContractError, match="open access"):
        EuropePMCSourceAdapter().admit_cached(
            "10.1234/public.synthetic", denied, b"<article/>",
            content_uri="cached", retrieved_at="2026-01-05T12:00:00+00:00",
            licence="CC BY", terms="allowed", request_sha256="0" * 64,
        )
    with pytest.raises(ContractError, match="licence|terms"):
        EuropePMCSourceAdapter().admit_cached(
            "10.1234/public.synthetic", metadata(), b"<article/>",
            content_uri="cached", retrieved_at="2026-01-05T12:00:00+00:00",
            licence="", terms="", request_sha256="0" * 64,
        )


def test_licensed_local_requires_separately_retrieved_matching_metadata_and_authorization():
    adapter = LicensedLocalSourceAdapter()
    local = b"%PDF-1.4\n% tiny synthetic fixture\n%%EOF"
    document = adapter.admit(
        "10.1234/public.synthetic", metadata(), local,
        local_source_uri="file:///local/synthetic.pdf",
        metadata_retrieved_at="2026-01-05T12:00:00+00:00",
        licence="publisher licence recorded separately", terms="local model processing permitted",
        local_processing_authorized=True, media_type="application/pdf", content_form="pdf",
        request_sha256="1" * 64,
    )
    assert document.content_form == "pdf"
    with pytest.raises(ContractError, match="authorized"):
        adapter.admit(
            "10.1234/public.synthetic", metadata(), local,
            local_source_uri="file:///local/synthetic.pdf",
            metadata_retrieved_at="2026-01-05T12:00:00+00:00",
            licence="terms", terms="not authorized", local_processing_authorized=False,
            media_type="application/pdf", content_form="pdf", request_sha256="1" * 64,
        )
    with pytest.raises(ContractError):
        adapter.admit(
            "10.1234/public.synthetic", metadata("10.9999/different"), local,
            local_source_uri="file:///local/synthetic.pdf",
            metadata_retrieved_at="2026-01-05T12:00:00+00:00",
            licence="terms", terms="authorized", local_processing_authorized=True,
            media_type="application/pdf", content_form="pdf", request_sha256="1" * 64,
        )


def test_fetch_returns_exact_admitted_bytes_and_preserves_legacy_source_contract():
    content = b"<article><body>exact admitted bytes</body></article>"
    metadata_bytes = json.dumps(metadata()).encode()
    responses = {
        "fullTextXML": (200, {}, content),
        "format=json": (200, {}, metadata_bytes),
    }
    calls = []

    def sender(url, timeout, output_bound):
        calls.append((url, timeout, output_bound))
        key = "fullTextXML" if url.endswith("/fullTextXML") else "format=json"
        return responses[key]

    adapter = EuropePMCSourceAdapter(EgressPolicy(
        allow_external_egress=True, allowed_public_hosts=("www.ebi.ac.uk",),
    ))
    source, admitted_bytes = adapter.fetch_with_content(
        "10.1234/Public.Synthetic", retrieved_at="2026-01-05T12:00:00+00:00",
        licence="CC BY 4.0", terms="fixture; processing permitted", sender=sender,
    )
    legacy_source = adapter.fetch(
        "10.1234/Public.Synthetic", retrieved_at="2026-01-05T12:00:00+00:00",
        licence="CC BY 4.0", terms="fixture; processing permitted", sender=sender,
    )
    assert admitted_bytes is content
    assert source.content_sha256 == sha256_bytes(content)
    assert source.retrieval.response_sha256 == sha256_bytes(content)
    assert legacy_source.to_dict() == source.to_dict()
    assert len(calls) == 4


def test_offline_replay_reproduces_manifest_and_candidate_keys(tmp_path):
    content = b"<article><body>same bytes</body></article>"
    doc = admit(content)
    store = SourceSnapshotStore(tmp_path)
    store.save(doc, content)
    again = admit(content)
    assert store.save(again, content).to_dict() == doc.to_dict()
    assert candidate(doc).content_key == candidate(store.load(doc.doi, doc.content_sha256)).content_key
