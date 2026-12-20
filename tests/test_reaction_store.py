"""Replay, integrity and record partition checks for curated reaction history."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from hashlib import sha256

import pytest

from bromodomain_triage.chemistry.standardise import standardise_structure
from bromodomain_triage.orchestration.models import canonical_json, fingerprint
from bromodomain_triage.reactions import store as storage
from bromodomain_triage.reactions.adapters import AdapterInput, CorpusRecord, iter_lowe
from bromodomain_triage.reactions.matching import LigandMatcher, ReactionStandardizer, iter_normalized
from bromodomain_triage.reactions.models import Licence, SourceManifest
from bromodomain_triage.reactions.product_index import ProductIndex
from bromodomain_triage.reactions.routes import reconstruct_routes
from bromodomain_triage.reactions.sources import LICENCE_REGISTRY
from bromodomain_triage.reactions.store import ReactionStore, ReactionStoreError, RecordTypeError
from bromodomain_triage.reactions.universe import UniverseSnapshot


def _pin(source, content, licence):
    return SourceManifest(source, f"{source} distribution", "v1", "2026-12-20T12:00:00Z",
                          f"https://example.org/{source}/v1", sha256(content).hexdigest(),
                          licence, f"{source} original corpus", True, True)


def _lowe_fixture(tmp_path):
    archive_path = tmp_path / "grants.zip"
    archive_path.write_bytes(b"mock pinned archive")
    path = tmp_path / "grants.rsmi"
    path.write_text("ReactionSmiles\tPatentNumber\tParagraphNum\tYear\tTextMinedYield\tCalculatedYield\n"
                    "CC>>CO\tUS100A\t3\t2005\t\t25\n", encoding="utf-8")
    manifest = _pin("uspto", archive_path.read_bytes(), LICENCE_REGISTRY["uspto"])
    return AdapterInput(manifest, path, archive_path=archive_path, member_name=path.name,
                        member_sha256=sha256(path.read_bytes()).hexdigest(), extraction_attestation="test extraction")


def _acquire(tmp_path, item, *, reported=False, suffix="one"):
    ligand = standardise_structure("CO")
    universe = {"members": [{"compound_id": ligand.inchikey, "parent_smiles": ligand.parent_smiles,
                              "ledger_row_id": "ledger:one"}]}
    digest = fingerprint(universe)
    snapshot = UniverseSnapshot(digest, tmp_path / f"{digest}.json", canonical_json(universe))
    standardizer = ReactionStandardizer(digest)
    matcher = LigandMatcher(snapshot)
    if reported:
        smiles = "C>>CO"
        licence = Licence("fixture-data", "fixture terms", "fixture attribution")
        source = _pin("europe_pmc", smiles.encode(), licence)
        corpus = CorpusRecord(source.source, "scheme:1", source.licence, "Scheme 1", smiles,
                              {"reaction_smiles": smiles, "evidence_kind": "reported_scheme",
                               "publication_id": "fixture:scheme", "reported_yield": None}, "reported")
        record = standardizer.standardize(corpus)
        (match,) = matcher.match(record)
    else:
        source = item.manifest
        resolved = tuple(iter_normalized(iter_lowe(item), standardizer, matcher))
        (matched,) = tuple(event for event in resolved if event.matches)
        assert resolved[-1].adapter_event.status == "completed"
        record, (match,) = matched.record, matched.matches
    with ProductIndex(tmp_path / f"products-{suffix}.sqlite", digest) as index:
        index.add([record])
        (route,) = reconstruct_routes(index, match, max_depth=1).routes
    (entry,) = storage.entries_from_route(route, {record.record_id: source})
    return entry, source


def test_pinned_acquisition_replay_preserves_committed_bytes(tmp_path):
    item = _lowe_fixture(tmp_path)
    first, source = _acquire(tmp_path, item)
    store = ReactionStore(tmp_path / "store")
    committed = store.append([first], sources=[source])
    payloads = {path: path.read_bytes() for path in store.path.rglob("*") if path.is_file()}

    replayed, replay_source = _acquire(tmp_path, item, suffix="replay")
    assert replayed.record_id == first.record_id
    assert store.append([replayed, replayed], sources=[replay_source]) == committed
    assert store.manifest() == committed
    assert {path: path.read_bytes() for path in store.path.rglob("*") if path.is_file()} == payloads
    assert store.records("text_mined") == (first,)
    assert store.counts() == {"reported": 0, "text_mined": 1, "generated": 0}
    assert committed["sources"][source.fingerprint]["retrieved_at"] == source.retrieved_at
    assert committed["sources"][source.fingerprint]["sha256"] == source.sha256
    assert committed["licences"][fingerprint(source.licence)]["attribution"] == source.licence.attribution
    assert first.publication_id == "US100A" and first.year == 2005
    assert first.match.ligand_inchikey == first.match.product_inchikey
    assert first.source_fields["reported_yield"] is None
    assert first.source_fields["calculated_yield"] == "25"


def test_generated_steps_have_provenance_and_an_independent_partition(tmp_path):
    item = _lowe_fixture(tmp_path)
    mined, source = _acquire(tmp_path, item)
    reported, publication = _acquire(tmp_path, item, reported=True, suffix="reported")
    generated = storage.StoredReaction.generated_from(
        reported, identity="example", version="1.2", template="rule-a", step_index=0,
        reaction_smiles="[CH4:1]>>[CH3:1][OH:2]",
    )
    store = ReactionStore(tmp_path / "store")
    with pytest.raises(ReactionStoreError, match="matching overall reaction"):
        store.append([generated], sources=[publication])
    assert not (store.path / "manifest.json").exists()
    manifest = store.append([generated, reported, mined], sources=[publication, source])
    assert store.counts() == {"reported": 1, "text_mined": 1, "generated": 1}
    assert store.count("generated") == 1
    assert store.records("reported") == (reported,)
    (stored_step,) = store.records("generated")
    assert stored_step.generator == storage.GeneratorProvenance("example", "1.2", "rule-a", reported.record_id, 0)
    assert stored_step.source_fields == {} and stored_step.evidence_kind is None
    assert reported.year is None and reported.evidence_kind == "reported_scheme"
    assert reported.source_fields["reported_yield"] is None
    assert {entry["record_type"] for entry in manifest["shards"]} == set(storage.RECORD_TYPES)
    for operation in (store.count, store.records, storage.require_record_type):
        with pytest.raises(RecordTypeError, match="pooled counts, statistics and splits"):
            operation(("reported", "generated"))


@pytest.mark.parametrize("corruption", ["truncate", "modify", "remove", "manifest", "manifest_missing"])
def test_corrupt_history_is_neither_read_nor_appended(tmp_path, corruption):
    item = _lowe_fixture(tmp_path)
    row, source = _acquire(tmp_path, item)
    store = ReactionStore(tmp_path / "store")
    manifest = store.append([row], sources=[source])
    shard = store.path / manifest["shards"][0]["path"]
    manifest_path = store.path / "manifest.json"
    if corruption == "truncate":
        shard.write_bytes(shard.read_bytes()[:-1])
    elif corruption == "modify":
        shard.write_bytes(shard.read_bytes().replace(b"US100A", b"US200A"))
    elif corruption == "remove":
        shard.unlink()
    elif corruption == "manifest":
        manifest_path.write_bytes(manifest_path.read_bytes().replace(b'"text_mined":1', b'"text_mined":2'))
    else:
        manifest_path.unlink()
    with pytest.raises(ReactionStoreError, match="history"):
        store.records("text_mined")
    with pytest.raises(ReactionStoreError, match="history"):
        store.append([row], sources=[source])


def test_failed_manifest_publish_keeps_previous_view_and_retries(tmp_path, monkeypatch):
    item = _lowe_fixture(tmp_path)
    mined, source = _acquire(tmp_path, item)
    reported, publication = _acquire(tmp_path, item, reported=True, suffix="reported")
    store = ReactionStore(tmp_path / "store")
    initial = store.append([mined], sources=[source])
    write = storage.atomic_write_bytes

    def fail_manifest(path, payload, **kwargs):
        if path.name == "manifest.json":
            raise OSError("simulated manifest failure")
        return write(path, payload, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(storage, "atomic_write_bytes", fail_manifest)
        with pytest.raises(OSError, match="simulated manifest failure"):
            store.append([reported], sources=[publication])
    assert store.manifest() == initial
    assert store.records("reported") == ()
    (orphan,) = (store.path / "reported").glob("*.jsonl")
    old_mtime = orphan.stat().st_mtime_ns
    committed = store.append([reported], sources=[publication])
    assert store.records("reported") == (reported,)
    assert store.records("text_mined") == (mined,)
    assert orphan.stat().st_mtime_ns == old_mtime
    assert initial["shards"][0] in committed["shards"]


def test_competing_appends_do_not_rewrite_or_lose_history(tmp_path):
    item = _lowe_fixture(tmp_path)
    mined, source = _acquire(tmp_path, item)
    reported, publication = _acquire(tmp_path, item, reported=True, suffix="reported")
    path = tmp_path / "new" / "store"
    with ThreadPoolExecutor(2) as pool:
        first = pool.submit(ReactionStore(path).append, [mined], sources=[source])
        second = pool.submit(ReactionStore(path).append, [reported], sources=[publication])
        first.result()
        second.result()
    store = ReactionStore(path)
    assert store.counts() == {"reported": 1, "text_mined": 1, "generated": 0}
    assert len(store.manifest()["shards"]) == 2
    with pytest.raises(ReactionStoreError, match="conflicting contents"):
        store.append([replace(mined, source_fields=mined.source_fields | {"reported_yield": "90"})])
    assert store.records("text_mined") == (mined,)
