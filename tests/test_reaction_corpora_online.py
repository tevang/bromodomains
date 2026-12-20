"""Verify narrow live contracts against immutable public source records."""

import json
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import subprocess
from urllib.parse import quote

import pytest

from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.queue import ReviewQueue
from bromodomain_triage.literature.sources import SourceSnapshotStore
from bromodomain_triage.reactions.adapters import AdapterInput, iter_ord
from bromodomain_triage.reactions.articles import EuropePMCReactionAdapter, ExperimentalArticle
from bromodomain_triage.reactions.egress import PublicResource, ReactionEgressPolicy
from bromodomain_triage.reactions.models import Licence, SourceManifest
from bromodomain_triage.reactions.sources import LICENCE_REGISTRY

pytestmark = pytest.mark.online


def _read(url: str, host: str, bound: int) -> bytes:
    policy = ReactionEgressPolicy(allow_external_egress=True, allowed_public_hosts={host},
                                  public_urls={url}, max_response_bytes=bound, timeout_seconds=45)
    (content,), audit = policy.send_batch([PublicResource(url)])
    assert audit.status == "authorized" and audit.excluded_count == 0
    return content


def test_lowe_immutable_release_licence():
    url = "https://api.datacite.org/dois/10.6084/m9.figshare.5104873.v1"
    attributes = json.loads(_read(url, "api.datacite.org", 250_000))["data"]["attributes"]
    assert attributes["doi"].casefold() == "10.6084/m9.figshare.5104873.v1"
    assert any("creativecommons.org/publicdomain/zero/1.0" in item.get("rightsUri", "")
               for item in attributes["rightsList"])


def test_ord_original_shard_bytes_and_excerpt_identifiers(tmp_path):
    pytest.importorskip("ord_schema")
    fixture = Path(__file__).parent / "fixtures" / "reaction_corpora" / "manifest.json"
    pin = json.loads(fixture.read_bytes())["ord"]
    host = "media.githubusercontent.com"
    uri = f"https://{host}/media/open-reaction-database/ord-data/{pin['revision']}/{pin['member']}"
    content = _read(uri, host, pin["member_bytes"])
    assert sha256(content).hexdigest() == pin["sha256"]
    path = tmp_path / Path(pin["member"]).name
    path.write_bytes(content)
    source = SourceManifest("ord", pin["distribution"], pin["revision"], datetime.now(timezone.utc).isoformat(),
                            uri, pin["sha256"],
                            LICENCE_REGISTRY["ord"], "ord", True, True)
    events = list(iter_ord(AdapterInput(source, path)))
    assert events[-1].status == "completed"
    assert [event.record.source_record_id for event in events[:3]] == pin["reaction_ids"]


def test_surechembl_release_field_definitions_and_terms(tmp_path):
    parquet = pytest.importorskip("pyarrow.parquet")
    host = "ftp.ebi.ac.uk"
    base = f"https://{host}/pub/databases/chembl/SureChEMBL/bulk_data"
    terms = _read(f"{base}/README.txt", host, 100_000)
    assert b"CC BY 4.0" in terms
    content = _read(f"{base}/2026-11-03/fields.parquet", host, 100_000)
    assert sha256(content).hexdigest() == "4ca5b062eafd1ee41614530c145026189512242251c25e17e6f185c99300d610"
    path = tmp_path / "fields.parquet"
    path.write_bytes(content)
    fields = {row["id"]: row["field_name"] for row in parquet.read_table(path).to_pylist()}
    assert fields == {1: "desc", 2: "clms", 3: "abst", 4: "ttl", 5: "image", 6: "molattachment"}


def test_patent_full_text_publication_matches_review_pin(tmp_path):
    host = "image-ppubs.uspto.gov"
    uri = f"https://{host}/dirsearch-public/print/downloadPdf/10266536"
    content = _read(uri, host, 3_300_000)
    assert content.startswith(b"%PDF-")
    # USPTO regenerates the PDF container metadata on download.
    path = tmp_path / "patent.pdf"
    path.write_bytes(content)
    subprocess.run(["pdfimages", "-all", str(path), str(tmp_path / "page")], check=True)
    pages = sorted(tmp_path.glob("page-*.ccitt"))
    assert len(pages) == 96
    page_hashes = b"".join(sha256(page.read_bytes()).digest() for page in pages)
    assert sha256(page_hashes).hexdigest() == "1108026f499b2c8998e035f3c7f96657d0d8d27f40aaa40da747ba3816df59d9"


def test_europe_pmc_review_of_public_gsk2801_article(tmp_path):
    doi, pmcid = "10.1021/acs.jmedchem.5b00209", "PMC4770311"
    host = "www.ebi.ac.uk"
    endpoint = f"https://{host}/europepmc/webservices/rest/search"
    metadata = _read(f"{endpoint}?query=DOI:{quote(doi, safe='')}&format=json", host, 100_000)
    retraction_query = quote(f"DOI:{doi}", safe="")
    retraction = _read(f"{endpoint}?query={retraction_query}&format=json&resultType=core", host, 100_000)
    archive_host = "pmc.ncbi.nlm.nih.gov"
    uri = (f"https://{archive_host}/api/oai/v1/mh/?verb=GetRecord"
           f"&identifier=oai:pubmedcentral.nih.gov:{pmcid[3:]}&metadataPrefix=pmc")
    content = _read(uri, archive_host, 2_000_000)
    assert b"Creative Commons Attribution (CC-BY)" in content
    retrieved = datetime.now(timezone.utc).isoformat()
    licence = Licence("CC-BY", "http://pubs.acs.org/page/policy/authorchoice_ccby_termsofuse.html",
                      "Chen et al., J. Med. Chem., doi:10.1021/acs.jmedchem.5b00209")
    source = SourceManifest("europe_pmc", "PMC archived article", pmcid, retrieved, uri,
                            sha256(content).hexdigest(), licence, "PMC", True, True)
    snapshots = SourceSnapshotStore(tmp_path / "sources")
    adapter = EuropePMCReactionAdapter(snapshots, PaperAdmissionBudget(ReviewQueue(tmp_path / "queue.jsonl")))
    article = adapter.admit_cached(doi, source, metadata=metadata, content=content, retraction_response=retraction,
                                   checked_at=retrieved)
    assert isinstance(article, ExperimentalArticle)
    assert article.source.publication_ids["pmcid"] == pmcid
    assert article.retraction.publication_eligible
    assert snapshots.content(article.source) == content
