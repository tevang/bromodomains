from dataclasses import replace
from hashlib import sha256

import pytest

from bromodomain_triage.reactions import (
    LICENCE_REGISTRY, Licence, ReactionRecord, SourceManifest, admit_source,
    licence_for_source,
)


@pytest.fixture
def manifest():
    return SourceManifest(source="uspto", distribution="Lowe grant archive", revision="v1",
                          retrieved_at="2026-01-01T00:00:00Z", source_uri="https://example.org/archive",
                          sha256=sha256(b"archive").hexdigest(), licence=LICENCE_REGISTRY["uspto"],
                          origin="Lowe USPTO", redistribution_allowed=True,
                          automated_extraction_allowed=True)


@pytest.mark.parametrize("field", ["distribution", "revision", "retrieved_at", "source_uri", "origin", "sha256", "licence"])
def test_required_manifest_fields(manifest, field):
    with pytest.raises((TypeError, ValueError)):
        replace(manifest, **{field: None})


def test_fingerprint_stable_and_integrity_fails_closed(manifest):
    assert manifest.fingerprint == replace(manifest).fingerprint
    result = admit_source(manifest, b"tampered")
    assert result.status == "source_integrity_failed"
    assert result.expected_sha256 == manifest.sha256
    assert result.observed_sha256 == sha256(b"tampered").hexdigest()
    assert admit_source(manifest, b"archive").status == "admitted"


@pytest.mark.parametrize("origin", ["Reaxys", "CAS SciFinder", "Pistachio"])
@pytest.mark.parametrize("form", ["mirror", "partial scrape", "generated substitute"])
def test_refused_origin_never_retrieved(manifest, origin, form):
    calls = []
    result = admit_source(replace(manifest, source=form, origin=origin),
                          transport=lambda uri: calls.append(uri))
    assert result.status == "source_refused"
    assert result.reason
    assert calls == []


def test_licence_refusal_and_unavailable_are_distinct(manifest):
    calls = []
    result = admit_source(replace(manifest, redistribution_allowed=False),
                          transport=lambda uri: calls.append(uri))
    assert result.status == "source_refused"
    assert calls == []
    assert admit_source(manifest).status == "source_unavailable"


def test_record_level_attribution_and_article_terms(manifest):
    record = ReactionRecord("r1", "text_mined", "uspto", "source-1", manifest.licence, "universe")
    assert record.licence.token == "CC0-1.0"
    assert record.licence.terms == "https://creativecommons.org/publicdomain/zero/1.0/legalcode"
    assert "https://doi.org/10.6084/m9.figshare.5104873.v1" in record.licence.attribution
    with pytest.raises(ValueError):
        licence_for_source("europe_pmc")
    article = Licence("CC-BY-4.0", "https://creativecommons.org/licenses/by/4.0/", "Article authors")
    assert licence_for_source("europe_pmc", article_licence=article) == article
    assert LICENCE_REGISTRY["ord"].attribution
    assert LICENCE_REGISTRY["surechembl"].attribution


def test_surechembl_registry_placeholder_does_not_grant_permissions(manifest):
    unresolved = replace(manifest, source="surechembl", licence=LICENCE_REGISTRY["surechembl"])
    calls = []
    assert admit_source(unresolved, transport=lambda uri: calls.append(uri)).status == "source_refused"
    assert calls == []
