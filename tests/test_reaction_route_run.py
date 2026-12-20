"""Combine completed normalization indexes without scanning or changing them."""

from dataclasses import asdict, replace
from gzip import compress
from hashlib import sha256
import json

import pytest

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.literature.admission import PaperAdmissionBudget
from bromodomain_triage.literature.queue import ReviewQueue
from bromodomain_triage.literature.sources import SourceSnapshotStore
from bromodomain_triage.orchestration.models import canonical_json, fingerprint
from bromodomain_triage.reactions.adapters import CorpusRecord
from bromodomain_triage.reactions.articles import EuropePMCReactionAdapter, ReviewedProcedure
from bromodomain_triage.reactions.matching import LigandMatcher, ReactionStandardizer
from bromodomain_triage.reactions.models import Licence, SourceManifest
from bromodomain_triage.reactions.product_index import ProductIndex
from bromodomain_triage.reactions.publication import publish_run, verify_publication
from bromodomain_triage.reactions.reported import load_reported_inputs
from bromodomain_triage.reactions.route_run import load_coverage_plan, run_routes
from bromodomain_triage.reactions.routes import DocumentedLink
from bromodomain_triage.reactions.sources import LICENCE_REGISTRY
from bromodomain_triage.reactions.store import ReactionStore
from bromodomain_triage.reactions.universe import UniverseSnapshot
from bromodomain_triage.targets.seed import load_seed

IMPLEMENTATION = "c" * 64


def _write(path, value):
    path.write_text(canonical_json(value) + "\n", encoding="utf-8")


def _partition(root, snapshot, spec, record, *, offset=0, sample_limit=None):
    source, member = spec["source"], spec["member"]
    lowe = source == "uspto"
    split = lowe and sample_limit is None
    name = f"{member}:{offset}" if split else member
    manifest = SourceManifest(source, spec["distribution"], spec["revision"], "2026-12-20T12:00:00Z",
                              spec["url"], spec["archive_sha256" if lowe else "sha256"],
                              LICENCE_REGISTRY[source], source, True, True)
    part_sha = fingerprint(name) if split else None
    member_sha = spec.get("member_sha256")
    context = (snapshot.digest, IMPLEMENTATION, manifest.fingerprint, name, part_sha or member_sha, sample_limit)
    directory = root / sha256(repr(context).encode()).hexdigest()
    directory.mkdir(parents=True)
    index_path = directory / "product-index.sqlite"
    match_path = directory / "matches.jsonl"
    with ProductIndex(index_path, snapshot.digest) as index:
        index.add([record])
    matches = LigandMatcher(snapshot).match(record)
    match_path.write_text("".join(canonical_json(match) + "\n" for match in matches), encoding="utf-8")
    (directory / "unclassified-matches.jsonl").write_bytes(b"")
    receipt = {"input": name, "source": source, "member": member, "manifest": asdict(manifest),
               "universe_digest": snapshot.digest, "implementation_sha256": IMPLEMENTATION,
               "sample_limit": sample_limit, "complete": sample_limit is None, "line_offset": offset,
               "partition_rows": 1 if split else None, "coverage_scope": "partition" if split else "source_input",
               "partition_sha256": part_sha, "member_sha256": member_sha,
               "adapter": {"record": 1} | ({"completed": 1} if sample_limit is None else {}),
               "normalized": {"standardized": 1}, "matches": {"full_inchikey": len(matches)} if matches else {},
               "unclassified_matches": {}, "index": str(index_path), "match_path": str(match_path)}
    _write(directory / "summary.json", receipt)
    return directory, manifest


@pytest.fixture
def production(tmp_path):
    inventory = tmp_path / "inventory.json"
    census = tmp_path / "census.json"
    uspto = {"source": "uspto", "member": "grants.rsmi", "distribution": "fixture Lowe", "revision": "v1",
             "url": "https://example.org/uspto", "archive_sha256": "a" * 64, "member_sha256": "b" * 64}
    ord_input = {"source": "ord", "member": "data/ord.parquet", "distribution": "fixture ORD", "revision": "d" * 40,
                 "url": "https://example.org/ord", "sha256": "e" * 64}
    _write(inventory, [uspto, ord_input])
    _write(census, [{"source": "uspto", "name": "grants.rsmi", "counts": {"record": 2, "completed": 1}},
                    {"source": "ord", "name": "ord.parquet", "counts": {"record": 1, "completed": 1}}])
    ligand = standardise_structure("CCC")
    document = {"schema_version": 1, "members": [{"compound_id": ligand.inchikey, "parent_smiles": ligand.parent_smiles,
                                                  "ledger_row_id": "ledger:one"}]}
    digest = fingerprint(document)
    snapshot = UniverseSnapshot(digest, tmp_path / f"{digest}.json", canonical_json(document))
    standardizer = ReactionStandardizer(digest)

    def record(source, name, smiles):
        return standardizer.standardize(CorpusRecord(source, name, LICENCE_REGISTRY[source], name, smiles,
                                                      {"reaction_smiles": smiles}))

    return (load_coverage_plan(inventory, census, partition_size=1), snapshot, uspto, ord_input,
            record("uspto", "grants.rsmi:2", "CC>>CCC"), record("uspto", "grants.rsmi:3", "O>>CCC"),
            record("ord", "ord.parquet:1", "C>>CC"))


def _run(production, receipts, output, **kwargs):
    plan, snapshot, *_ = production
    return run_routes(snapshot, receipts, output, coverage=plan, implementation_sha256=IMPLEMENTATION,
                      max_depth=3, max_routes_per_match=2, **kwargs)


def test_routes_cross_partitions_and_reuse_immutable_outputs(tmp_path, production):
    _, snapshot, uspto, ord_input, root, another, upstream = production
    receipts, output = tmp_path / "normalized", tmp_path / "routed"
    first, uspto_manifest = _partition(receipts, snapshot, uspto, root)
    second, _ = _partition(receipts, snapshot, uspto, another, offset=1)
    third, ord_manifest = _partition(receipts, snapshot, ord_input, upstream)
    before = {path: path.read_bytes() for path in receipts.rglob("*") if path.is_file()}

    links = (DocumentedLink(root.record_id, upstream.record_id, "fixture scheme/order evidence"),)
    result = _run(production, receipts, output, documented_links=links)
    assert result["coverage_scope"] == "complete_named_inputs"
    assert result["root_matches_by_type"]["text_mined"] == {"full_inchikey": 2}
    assert result["routes_by_root_type"]["text_mined"] == 2
    assert result["gaps_by_root_type"]["text_mined"] == {"precursor_unresolved": 2}
    rows = ReactionStore(output / "store").records("text_mined")
    assert len(rows) == 3
    assert {row.source_manifest_digest for row in rows if row.source == "ord"} == {ord_manifest.fingerprint}
    assert {row.source_manifest_digest for row in rows if row.source == "uspto"} == {uspto_manifest.fingerprint}
    assert {row.source_record_id for row in rows} == {root.source_record.source_record_id,
           another.source_record.source_record_id, upstream.source_record.source_record_id}
    metadata = json.loads((output / "route-metadata.json").read_bytes())
    assert set(metadata) == {row.route_id for row in rows}
    documented = [link for route in metadata.values() for link in route["links"]]
    assert len(documented) == 1 and documented[0]["basis"] == "documented_route_order"
    assert documented[0]["evidence"] == links[0].evidence
    assert all(path.is_dir() for path in (first, second, third))
    assert _run(production, receipts, output, documented_links=links) == result
    assert {path: path.read_bytes() for path in receipts.rglob("*") if path.is_file()} == before


@pytest.mark.parametrize("failure", ["missing", "wrong_counts", "stale", "forged_match", "incomplete"])
def test_invalid_or_incomplete_normalization_leaves_no_curated_output(tmp_path, production, failure):
    _, snapshot, uspto, ord_input, root, another, upstream = production
    receipts, output = tmp_path / "normalized", tmp_path / "routed"
    first, _ = _partition(receipts, snapshot, uspto, root)
    _partition(receipts, snapshot, uspto, another, offset=1)
    if failure != "missing":
        _partition(receipts, snapshot, ord_input, upstream)
    if failure in {"wrong_counts", "stale", "incomplete"}:
        path = first / "summary.json"
        receipt = json.loads(path.read_bytes())
        if failure == "wrong_counts":
            receipt["matches"]["full_inchikey"] = 0
        elif failure == "stale":
            receipt["implementation_sha256"] = "0" * 64
        else:
            receipt["complete"] = False
        _write(path, receipt)
    elif failure == "forged_match":
        path = first / "matches.jsonl"
        match = json.loads(path.read_bytes())
        match["ledger_row_ids"] = ["fabricated:binding"]
        _write(path, match)
    with pytest.raises(ValueError):
        _run(production, receipts, output)
    assert not output.exists()


def test_sample_requires_explicit_bound_and_retains_pilot_scope(tmp_path, production):
    _, snapshot, uspto, _, root, _, _ = production
    receipts, output = tmp_path / "normalized", tmp_path / "routed"
    _partition(receipts, snapshot, uspto, root, sample_limit=1)
    with pytest.raises(ValueError, match="unexpected or duplicate"):
        _run(production, receipts, output)
    result = _run(production, receipts, output, sample_limit=1)
    assert result["coverage_scope"] == "pilot_excerpt" and result["sample_limit"] == 1
    assert result["inputs"][0]["complete"] is False


def test_route_caps_report_depth_and_branch_termini(tmp_path, production):
    plan, snapshot, uspto, ord_input, root, another, upstream = production
    receipts = tmp_path / "normalized"
    _partition(receipts, snapshot, uspto, root)
    raw = "O>>CC.CCC"
    standardizer = ReactionStandardizer(snapshot.digest)
    second = standardizer.standardize(CorpusRecord("uspto", another.source_record.source_record_id,
        LICENCE_REGISTRY["uspto"], another.source_record.source_location, raw, {"reaction_smiles": raw}))
    _partition(receipts, snapshot, uspto, second, offset=1)
    _partition(receipts, snapshot, ord_input, upstream)
    limited = run_routes(snapshot, receipts, tmp_path / "branch", coverage=plan, implementation_sha256=IMPLEMENTATION,
                         max_depth=3, max_routes_per_match=1)
    assert limited["truncated_matches_by_root_type"]["text_mined"] == 1
    assert limited["gaps_by_root_type"]["text_mined"]["branch_limited"] == 1
    shallow = run_routes(snapshot, receipts, tmp_path / "depth", coverage=plan, implementation_sha256=IMPLEMENTATION,
                         max_depth=1, max_routes_per_match=2)
    assert shallow["gaps_by_root_type"]["text_mined"] == {"depth_limited": 2}
    assert shallow["record_counts"]["text_mined"] == 2


def test_published_pilot_keeps_type_coverage_and_rejects_modified_exports(tmp_path, production):
    plan, snapshot, uspto, _, root, _, _ = production
    target = load_seed().records[0]
    member = snapshot.document["members"][0] | {
        "target": target.to_dict(), "target_domain_id": target.target_domain_id,
        "evidence_type": "structural_pose", "egress_classification": "public",
    }
    document = snapshot.document | {"members": [member], "evidence_filter": {"minimum_pactivity": 6.0}}
    digest = fingerprint(document)
    snapshot = UniverseSnapshot(digest, tmp_path / f"{digest}.json", canonical_json(document))
    _write(snapshot.path, document)
    receipts = tmp_path / "normalized"
    _partition(receipts, snapshot, uspto, replace(root, universe_digest=digest), sample_limit=1)
    content = b"<article><body>Fixture experimental procedure</body></article>"
    pin = sha256(content).hexdigest()
    at = "2026-12-20T12:00:00Z"
    doi = "10.1234/fixture"
    licence = Licence("CC-BY-4.0", "https://creativecommons.org/licenses/by/4.0/", "Fixture article")
    source = SourceManifest("europe_pmc", "Fixture article v1", "v1", at,
                            "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC1/fullTextXML",
                            pin, licence, "Fixture article", True, True)
    response = tmp_path / "response.json"
    _write(response, {"resultList": {"result": [{"doi": doi, "pmcid": "PMC1", "title": "Fixture article",
                                                  "journalTitle": "Fixture journal", "isOpenAccess": "Y"}]}})
    queue = tmp_path / "queue.jsonl"
    acquirer = EuropePMCReactionAdapter(SourceSnapshotStore(tmp_path / "sources"),
                                       PaperAdmissionBudget(ReviewQueue(queue)))
    article = acquirer.admit_cached(doi, source, metadata=response.read_bytes(), content=content,
                                    retraction_response=response.read_bytes(), checked_at=at)

    def curator(document, _content):
        return [ReviewedProcedure(pin, document.snapshot_fingerprint, "fixture:1", "section 4.1",
                                  "fixture-curator", "O>>CCC", "experimental_procedure")]

    record, = (event.record for event in acquirer.read_reviewed([article], curator, at=at, run_id="fixture")
               if event.status == "record")
    review = tmp_path / "review.json"
    _write(review, {"queue_file": queue.name, "queue_sha256": sha256(queue.read_bytes()).hexdigest(),
                    "sources": {source.fingerprint: {
                        "snapshot_file": f"sources/{pin}/source.json", "retraction_response_file": response.name,
                        "checked_at": at, "endpoint": article.retraction.endpoint,
                    }}})
    content_path = tmp_path / "article.txt"
    content_path.write_bytes(content)
    reviewed = tmp_path / "reported.json"
    _write(reviewed, [{"manifest": asdict(source), "content_file": content_path.name, "records": [asdict(record)]}])
    fabricated = tmp_path / "fabricated.json"
    forged = asdict(replace(record, fields=record.fields | {"paper_admission_id": "queue:admission"}))
    _write(fabricated, [{"manifest": asdict(source), "content_file": content_path.name, "records": [forged]}])
    with pytest.raises(ValueError, match="unverified paper admission"):
        load_reported_inputs(fabricated, review=review)
    run = tmp_path / "routed"
    run_routes(snapshot, receipts, run, coverage=plan, implementation_sha256=IMPLEMENTATION,
               max_depth=1, max_routes_per_match=1, sample_limit=1, reported_inputs=load_reported_inputs(reviewed, review=review))
    taxonomy = tmp_path / "taxonomy"
    taxonomy.mkdir()
    _write(taxonomy / "inventory.json", [])
    output = tmp_path / "published"
    disclosures = tmp_path / "surechembl.jsonl.gz"
    disclosures.write_bytes(compress(b'{"publication_id":"US1234567A1"}\n', mtime=0))
    coverage_notes = {"scope": "fixture", "surechembl": {"joined_artifact": {
        "path": str(disclosures), "sha256": sha256(disclosures.read_bytes()).hexdigest(),
    }}}
    options = {"coverage_notes": coverage_notes, "patent_disclosures_path": disclosures}
    manifest = publish_run(run, snapshot.path, taxonomy, output, **options)
    assert manifest["coverage_scope"] == "pilot_excerpt"
    assert manifest["record_counts"] == {"reported": 1, "text_mined": 1, "generated": 0}
    reported, = ReactionStore(output / "store").records("reported")
    assert reported.source_manifest_digest == source.fingerprint
    assert reported.match.comparison == "full_inchikey"
    artifact = manifest["additional_coverage"]["surechembl"]["joined_artifact"]
    assert artifact["path"] == "disclosures/surechembl.jsonl.gz"
    assert (output / artifact["path"]).read_bytes() == disclosures.read_bytes()
    assert verify_publication(output) == manifest
    assert publish_run(run, snapshot.path, taxonomy, output, **options) == manifest
    coverage = json.loads((output / "exports/text_mined/ligand-coverage.json").read_bytes())
    assert coverage["ligands"][0]["exact_root_source_records"] == 1
    content_path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="source_integrity_failed"):
        load_reported_inputs(reviewed, review=review)
    (output / "exports/text_mined/steps.csv").write_text("truncated")
    with pytest.raises(ValueError, match="changed publication file"):
        verify_publication(output)
