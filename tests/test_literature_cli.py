"""CLI parser, safe status and explicit literature operation contracts."""
from __future__ import annotations

import json
import re
import shlex
from dataclasses import asdict
from pathlib import Path

import pytest

from bromodomain_triage.ledger.store import Ledger
from bromodomain_triage.literature.cli import build_parser, main
from bromodomain_triage.literature.engines import BioMinerEngine
from bromodomain_triage.literature.evidence import RetrievedEvidenceStore
from bromodomain_triage.literature.models import AcquisitionBatch, RetractionCheck, ReviewBudget
from bromodomain_triage.literature.queue import ReviewQueue
from bromodomain_triage.literature.sources import SourceSnapshotStore
from bromodomain_triage.literature.structures import StructureVerification
from bromodomain_triage.literature.targets import TargetAssayBinding
from bromodomain_triage.targets.model import DomainTarget
from tests.literature_helpers import TSV_FIELDS, manifest_for, pdf_source_from, receipt_for
from tests.test_literature_models import sha, source
from tests.test_literature_publication import (
    database_response, make_item, retraction_response,
)
from tests.test_literature_targets import domain, seed

AT = "2026-01-05T12:00:00+00:00"


def invoke(capsys: pytest.CaptureFixture[str], argv: list[str]) -> tuple[int, dict[str, object]]:
    result = main(argv)
    captured = capsys.readouterr()
    assert captured.err == ""
    lines = captured.out.splitlines()
    assert len(lines) == 1
    return result, json.loads(lines[0])


def item_document(*, decision: bool = False, item=None) -> dict[str, object]:
    item = item or make_item()
    document: dict[str, object] = {
        "candidate": item.candidate.to_dict(),
        "source": item.source.to_dict(),
        "standardized": asdict(item.standardized),
        "target_resolution": item.target_resolution.to_dict(),
        "bindings": [binding.to_dict() for binding in item.bindings],
        "verification": item.verification.to_dict(),
        "citation": item.citation.to_dict(),
        "retraction": item.retraction.to_dict(),
    }
    if decision:
        document["decision"] = item.decision.to_dict()
    return document


def write_json(path: Path, document: dict[str, object]) -> Path:
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def authentic_cli_artifacts(tmp_path: Path, item, curated_seed=None):
    run_root = tmp_path / "run"
    SourceSnapshotStore(run_root / "sources").save(item.source, b"<article>v1</article>")
    evidence = RetrievedEvidenceStore(run_root / "evidence")
    evidence.save_structure_verification(item.verification, database_response(item.standardized))
    evidence.save_retraction_check(item.retraction, retraction_response(item.source))
    target_seed = write_json(tmp_path / "targets.json", asdict(curated_seed or seed(domain())))
    return ["--target-seed", str(target_seed)]


def queue_and_approve(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    *,
    item=None,
    curated_seed=None,
):
    item = item or make_item()
    target_args = authentic_cli_artifacts(tmp_path, item, curated_seed)
    common = ["--run-id", "run", "--root", str(tmp_path)]
    pending = write_json(tmp_path / "pending.json", item_document(item=item))
    approved = tmp_path / "approved.json"
    batch = AcquisitionBatch(
        batch_id="synthetic-adversarial-cli-batch", run_id="run", tool="literature-acquisition",
        status="completed", candidates=(item.candidate,),
    )
    batch_path = write_json(tmp_path / "batch.json", batch.to_dict())
    code, _ = invoke(capsys, ["queue", *common, "--present-batch", str(batch_path), "--at", AT])
    assert code == 0
    code, _ = invoke(capsys, [
        "review", *common, *target_args, "--item", str(pending), "--output", str(approved),
        "--decision", "approved", "--curator", "local-curator", "--rationale", "checked",
        "--at", AT, "--confirm-all",
    ])
    assert code == 0
    return item, approved, common, target_args


def assert_no_publication_writes(tmp_path: Path):
    run_root = tmp_path / "run"
    assert not (run_root / "publication-journal.json").exists()
    assert ReviewQueue(run_root / "queue.jsonl").state().publications == {}
    # Revalidation happens before coordinator/store initialization as well as
    # before either writer; absent stores are stronger than empty initialized DBs.
    assert not (run_root / "ledger.sqlite").exists()
    assert not (run_root / "compounds.sqlite").exists()


def test_every_documented_operation_has_parser_coverage():
    parser = build_parser()
    examples = [
        ["fetch", "--run-id", "run", "--doi", "10.1234/public"],
        ["extract", "--run-id", "run", "--doi", "10.1234/public", "--content-sha256", "0" * 64, "--engine-manifest", "engine.json", "--at", AT],
        ["queue", "--run-id", "run", "--doi", "10.1234/public", "--at", AT],
        ["review", "--run-id", "run", "--item", "pending.json", "--output", "decision.json", "--decision", "approved", "--curator", "curator", "--rationale", "checked", "--at", AT],
        ["publish", "--run-id", "run", "--item", "decision.json"],
        ["status", "--run-id", "run"],
    ]
    assert [parser.parse_args(example).operation for example in examples] == [
        "fetch", "extract", "queue", "review", "publish", "status",
    ]


def test_every_operator_guide_cli_example_parses_without_executing():
    guide = (Path(__file__).parents[1] / "docs" / "literature.md").read_text(encoding="utf-8")
    examples = re.findall(
        r"```bash\n(uv run bromodomain-triage-literature .*?)```", guide, flags=re.DOTALL,
    )
    operations = []
    for example in examples:
        tokens = shlex.split(example)
        assert tokens[:3] == ["uv", "run", "bromodomain-triage-literature"]
        operations.append(build_parser().parse_args(tokens[3:]).operation)
    assert set(operations) == {"fetch", "extract", "queue", "review", "publish", "status"}
    assert operations.count("fetch") == 2  # Offline exact-cache and explicitly authorized live forms.
    assert "fixture_engine" not in guide and "test_double" not in guide


@pytest.mark.parametrize(
    ("kind", "identifier"),
    [
        ("patent", "10.1234/public"),
        ("arxiv", "10.1234/public"),
        ("biorxiv", "10.1234/public"),
        ("publication", "10.48550/arXiv.2401.00001"),
        ("publication", "10.1101/2026.01.01.000001"),
    ],
)
def test_unsupported_source_scopes_are_not_empty_evidence(capsys, kind, identifier):
    code, output = invoke(capsys, ["fetch", "--run-id", "run", "--source-kind", kind, "--doi", identifier])
    assert code == 2
    assert output == {
        "operation": "fetch", "status": "unsupported",
        "reason": "patent_arxiv_biorxiv_or_preprint_scope_unsupported",
    }


def test_offline_cache_miss_and_missing_run_are_unavailable_not_empty(tmp_path, capsys):
    code, output = invoke(capsys, [
        "fetch", "--run-id", "run", "--root", str(tmp_path),
        "--doi", "10.1234/public", "--content-sha256", "0" * 64,
    ])
    assert code == 2 and output["status"] == "unavailable"
    assert "candidate_count" not in output
    code, output = invoke(capsys, ["status", "--run-id", "absent", "--root", str(tmp_path)])
    assert code == 2 and output["status"] == "unavailable"


def test_missing_external_engine_is_explicitly_unavailable(tmp_path, capsys):
    content = b"%PDF-1.4\n% tiny synthetic test source\n%%EOF"
    doc = pdf_source_from(source().to_dict(), content)
    run_root = tmp_path / "run"
    SourceSnapshotStore(run_root / "sources").save(doc, content)
    manifest = manifest_for(tmp_path / "separately-installed-engine-is-absent")
    manifest_path = write_json(tmp_path / "engine.json", manifest.to_dict())
    code, output = invoke(capsys, [
        "extract", "--run-id", "run", "--root", str(tmp_path), "--doi", doc.doi,
        "--content-sha256", doc.content_sha256, "--engine-manifest", str(manifest_path), "--at", AT,
    ])
    assert code == 2
    assert output["status"] == "unavailable" and output["reason"] == "engine_not_installed"
    assert output["candidate_count"] == 0 and output["status"] != "completed_empty"
    batch_path = run_root / "acquisitions" / str(output["batch_id"]) / "batch.json"
    assert json.loads(batch_path.read_text(encoding="utf-8"))["status"] == "unavailable"
    assert ReviewQueue(run_root / "queue.jsonl").state().candidates == {}


def test_oversized_malformed_tsv_is_one_failed_json_status_without_candidates_or_writes(tmp_path, capsys):
    content = b"%PDF-1.4\n% malformed output adapter fixture\n%%EOF"
    doc = pdf_source_from(source().to_dict(), content)
    run_root = tmp_path / "run"
    SourceSnapshotStore(run_root / "sources").save(doc, content)
    manifest = manifest_for(tmp_path / "separately-installed-malformed-engine")
    receipt = receipt_for(manifest)
    executable = manifest.executable
    executable.parent.mkdir(parents=True, exist_ok=True)
    header = "\t".join(TSV_FIELDS) + "\n"
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import json, sys\n"
        "if sys.argv[1:] == ['--literature-engine-handshake']:\n"
        f"    sys.stdout.write(json.dumps({receipt!r}))\n"
        "    raise SystemExit(0)\n"
        "assert sys.argv[1] == '--pdf' and sys.argv[3] == '--output'\n"
        "with open(sys.argv[4], 'w', encoding='utf-8', newline='') as handle:\n"
        f"    handle.write({header!r})\n"
        "    handle.write('x' * 131073)\n",
        encoding="utf-8",
    )
    executable.chmod(0o700)
    manifest_path = write_json(tmp_path / "engine.json", manifest.to_dict())
    code, output = invoke(capsys, [
        "extract", "--run-id", "run", "--root", str(tmp_path), "--doi", doc.doi,
        "--content-sha256", doc.content_sha256, "--engine-manifest", str(manifest_path), "--at", AT,
    ])
    assert code == 2
    assert output["status"] == "failed"
    assert output["reason"] == "engine_tabular_output_validation_failed"
    assert output["candidate_count"] == 0
    assert output["status"] not in {"unavailable", "completed_empty"}
    batch_path = run_root / "acquisitions" / str(output["batch_id"]) / "batch.json"
    batch = json.loads(batch_path.read_text(encoding="utf-8"))
    assert batch["status"] == "failed" and batch["candidates"] == []
    queue = ReviewQueue(run_root / "queue.jsonl")
    assert len(queue.state().admissions) == 1
    assert queue.state().candidates == {}
    assert queue.state().decisions == {}
    assert queue.state().publications == {}
    assert not (run_root / "ledger.sqlite").exists()
    assert not (run_root / "compounds.sqlite").exists()
    assert not (run_root / "evidence").exists()
    # The raw engine failure remains auditable; it is not evidence admission.
    assert (run_root / "engine-runs" / batch["run_id"] / "engine-run.json").is_file()


def test_zero_budget_defers_before_engine_initialization_or_manifest_read(tmp_path, capsys, monkeypatch):
    budget = write_json(tmp_path / "budget.json", ReviewBudget(
        version="review-budget.disabled.v1", papers_per_iso_week=0, explicit_override=True,
    ).to_dict())
    monkeypatch.setattr(BioMinerEngine, "__init__", lambda *args, **kwargs: pytest.fail("engine initialized before admission"))
    code, output = invoke(capsys, [
        "extract", "--run-id", "run", "--root", str(tmp_path), "--doi", "10.1234/public",
        "--content-sha256", "0" * 64, "--engine-manifest", str(tmp_path / "does-not-exist.json"),
        "--at", AT, "--budget", str(budget),
    ])
    assert code == 2 and output["status"] == "deferred"
    assert output["reason"] == "review_budget_exceeded" and output["engine_invoked"] is False


def test_deferred_present_batch_never_enters_human_review(tmp_path, capsys):
    budget = write_json(tmp_path / "budget.json", ReviewBudget(
        version="review-budget.disabled.v1", papers_per_iso_week=0, explicit_override=True,
    ).to_dict())
    batch = AcquisitionBatch(
        batch_id="synthetic-deferred-batch", run_id="run", tool="literature-acquisition",
        status="completed", candidates=(make_item().candidate,),
    )
    batch_path = write_json(tmp_path / "batch.json", batch.to_dict())
    code, output = invoke(capsys, [
        "queue", "--run-id", "run", "--root", str(tmp_path), "--present-batch", str(batch_path),
        "--at", AT, "--budget", str(budget),
    ])
    assert code == 2 and output["presented"] == 0
    queue = ReviewQueue(tmp_path / "run" / "queue.jsonl")
    assert queue.state().candidates == {} and queue.state().decisions == {}


def test_queue_review_publish_and_status_round_trip_is_replayable(tmp_path, capsys):
    item = make_item()
    target_args = authentic_cli_artifacts(tmp_path, item)
    pending = write_json(tmp_path / "pending.json", item_document(item=item))
    approved = tmp_path / "approved.json"
    common = ["--run-id", "run", "--root", str(tmp_path)]
    doi = "10.1234/public.synthetic"
    batch = AcquisitionBatch(
        batch_id="synthetic-cli-batch", run_id="run", tool="literature-acquisition",
        status="completed", candidates=(make_item().candidate,),
    )
    batch_path = write_json(tmp_path / "batch.json", batch.to_dict())
    code, output = invoke(capsys, ["queue", *common, "--present-batch", str(batch_path), "--at", AT])
    assert code == 0 and output["admissions"][0]["status"] == "admitted"
    assert output["presented"] == 1
    first_admission_events = output["queue_events"]
    code, replay = invoke(capsys, ["queue", *common, "--doi", doi.upper(), "--at", AT])
    assert code == 0 and replay["queue_events"] == first_admission_events

    code, output = invoke(capsys, [
        "review", *common, *target_args, "--item", str(pending), "--output", str(approved),
        "--decision", "approved", "--curator", "local-curator", "--rationale", "All synthetic fixture checks reviewed",
        "--at", AT, "--confirm-all",
    ])
    assert code == 0 and output["status"] == "approved"
    code, replay = invoke(capsys, [
        "review", *common, *target_args, "--item", str(pending), "--output", str(approved),
        "--decision", "approved", "--curator", "local-curator", "--rationale", "All synthetic fixture checks reviewed",
        "--at", AT, "--confirm-all",
    ])
    assert code == 0 and replay["recorded"] is False and replay["decision_id"] == output["decision_id"]

    code, published = invoke(capsys, ["publish", *common, *target_args, "--item", str(approved), "--started-at", AT])
    assert code == 0 and published["status"] == "phase_committed" and published["row_count"] == 1
    code, replayed = invoke(capsys, ["publish", *common, *target_args, "--item", str(approved), "--started-at", AT])
    assert code == 0 and replayed["replayed"] is True
    assert replayed["row_ids"] == published["row_ids"]
    code, status = invoke(capsys, [
        "status", *common, "--journal", str(tmp_path / "run" / "publication-journal.json"),
    ])
    assert code == 0 and status["status"] == "initialized"
    assert status["publication_journal"]["state"] == "phase_committed"
    assert status["queue"]["decisions"] == 1 and status["queue"]["publications"] == 1
    with Ledger(tmp_path / "run" / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 1


def test_review_rejection_does_not_publish(tmp_path, capsys):
    item = make_item()
    target_args = authentic_cli_artifacts(tmp_path, item)
    pending = write_json(tmp_path / "pending.json", item_document(item=item))
    rejected = tmp_path / "rejected.json"
    common = ["--run-id", "run", "--root", str(tmp_path)]
    review_command = [
        "review", *common, *target_args, "--item", str(pending), "--output", str(rejected),
        "--decision", "rejected", "--curator", "local-curator", "--rationale", "Synthetic source interpretation rejected", "--at", AT,
    ]
    code, output = invoke(capsys, review_command)
    assert code == 2 and output["status"] == "failed"
    queue = ReviewQueue(tmp_path / "run" / "queue.jsonl")
    assert queue.state().candidates == {} and queue.state().decisions == {}

    code, queued = invoke(capsys, [
        "queue", *common, "--doi", "10.1234/public.synthetic", "--at", AT,
    ])
    assert code == 0 and queued["admissions"][0]["status"] == "admitted"
    code, output = invoke(capsys, review_command)
    assert code == 0 and output["status"] == "rejected"
    code, output = invoke(capsys, ["publish", *common, *target_args, "--item", str(rejected), "--started-at", AT])
    assert code == 2 and output["status"] == "failed"
    with Ledger(tmp_path / "run" / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []


def test_publish_rejects_raw_standardized_structure_mismatch_without_writes(tmp_path, capsys):
    _item, approved, common, target_args = queue_and_approve(tmp_path, capsys)
    document = json.loads(approved.read_text(encoding="utf-8"))
    document["standardized"]["parent_smiles"] = "CCC"
    write_json(approved, document)
    code, output = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 2 and output["status"] == "failed"
    assert output["status"] not in {"unavailable", "completed_empty"}
    assert_no_publication_writes(tmp_path)


def test_publish_rejects_fabricated_database_verification_provenance_without_writes(tmp_path, capsys):
    _item, approved, common, target_args = queue_and_approve(tmp_path, capsys)
    document = json.loads(approved.read_text(encoding="utf-8"))
    forged = StructureVerification.from_dict({
        **document["verification"], "database_identifier": "CID:fabricated",
        "request_sha256": "f" * 64, "verification_fingerprint": "",
    })
    document["verification"] = forged.to_dict()
    write_json(approved, document)
    code, output = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 2 and output["status"] == "failed"
    assert_no_publication_writes(tmp_path)


@pytest.mark.parametrize("changes", [
    {"target_sequence": "CCC"},
    {"target_domain_id": "Q00001:4-6", "target_sequence": "CCC"},
])
def test_publish_rejects_direct_target_id_or_sequence_mismatch_without_writes(tmp_path, capsys, changes):
    _item, approved, common, target_args = queue_and_approve(tmp_path, capsys)
    document = json.loads(approved.read_text(encoding="utf-8"))
    forged = TargetAssayBinding.from_dict({
        **document["bindings"][0], **changes, "binding_fingerprint": "",
    })
    document["bindings"] = [forged.to_dict()]
    write_json(approved, document)
    code, output = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 2 and output["status"] == "failed"
    assert_no_publication_writes(tmp_path)


@pytest.mark.parametrize(
    ("assay", "binding_changes"),
    [
        ("TR-FRET", {
            "attribution_flag": None, "construct_flag": None, "confidence_cap": None,
        }),
        ("BRD4-BD1 TR-FRET", {
            "target_domain_id": "Q00001:10-12", "target_sequence": "CCC",
        }),
    ],
)
def test_review_rejects_binding_that_contradicts_canonical_assay_attribution_without_writes(
    tmp_path, capsys, assay, binding_changes,
):
    curated = seed(domain(), domain(start=10, end=12, sequence="CCC"))
    item = make_item(candidate_changes={"assay_method": assay}, curated_seed=curated)
    target_args = authentic_cli_artifacts(tmp_path, item, curated)
    document = item_document(item=item)
    forged = TargetAssayBinding.from_dict({
        **document["bindings"][0], **binding_changes, "binding_fingerprint": "",
    })
    document["bindings"] = [forged.to_dict()]
    pending = write_json(tmp_path / "forged-pending.json", document)
    code, output = invoke(capsys, [
        "review", "--run-id", "run", "--root", str(tmp_path), *target_args,
        "--item", str(pending), "--output", str(tmp_path / "rejected.json"),
        "--decision", "approved", "--curator", "local-curator", "--rationale", "checked",
        "--at", AT, "--confirm-all",
    ])
    assert code == 2 and output["status"] == "failed"
    queue = ReviewQueue(tmp_path / "run" / "queue.jsonl")
    assert queue.state().candidates == {}
    assert queue.state().decisions == {}
    assert_no_publication_writes(tmp_path)


def test_publish_rejects_forged_confidence_then_canonical_item_publishes_and_replays(tmp_path, capsys):
    curated = seed(domain(), domain(start=10, end=12, sequence="CCC"))
    item = make_item(candidate_changes={"assay_method": "TR-FRET"}, curated_seed=curated)
    _item, approved, common, target_args = queue_and_approve(
        tmp_path, capsys, item=item, curated_seed=curated,
    )
    approved_bytes = approved.read_bytes()
    document = json.loads(approved_bytes)
    forged = TargetAssayBinding.from_dict({
        **document["bindings"][0], "attribution_flag": None,
        "construct_flag": None, "confidence_cap": None, "binding_fingerprint": "",
    })
    document["bindings"] = [forged.to_dict()]
    write_json(approved, document)
    code, output = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 2 and output["status"] == "failed"
    assert_no_publication_writes(tmp_path)

    approved.write_bytes(approved_bytes)
    code, published = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 0 and published["status"] == "phase_committed"
    assert published["row_count"] == 2
    with Ledger(tmp_path / "run" / "ledger.sqlite") as ledger:
        rows = ledger.query()
    assert {row["confidence_value"] for row in rows} == {0.5}
    code, replayed = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 0 and replayed["replayed"] is True
    assert replayed["row_ids"] == published["row_ids"]


def test_organism_qualified_generation_review_publication_and_replay(tmp_path, capsys):
    human = domain()
    mouse = DomainTarget.from_dict({
        **human.to_dict(), "accession": "Q00002", "organism": "Mus musculus",
    })
    curated = seed(human, mouse)
    item = make_item(
        candidate_changes={"protein": "SHARED"}, curated_seed=curated,
        organism="Mus musculus",
    )
    assert item.bindings[0].target_domain_id == "Q00002:1-3"
    _item, approved, common, target_args = queue_and_approve(
        tmp_path, capsys, item=item, curated_seed=curated,
    )
    approved_document = json.loads(approved.read_text(encoding="utf-8"))
    assert approved_document["target_resolution"]["organism"] == "Mus musculus"
    assert approved_document["decision"]["evidence"]["target_resolution_fingerprint"] == item.target_resolution.fingerprint
    code, published = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 0 and published["status"] == "phase_committed"
    with Ledger(tmp_path / "run" / "ledger.sqlite") as ledger:
        rows = ledger.query()
    assert len(rows) == 1 and rows[0]["target_domain_id"] == "Q00002:1-3"
    assert rows[0]["confidence_value"] is None
    code, replayed = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 0 and replayed["replayed"] is True
    assert replayed["row_ids"] == published["row_ids"]


@pytest.mark.parametrize("organism", [None, "Homo sapiens", "Danio rerio"])
def test_review_rejects_missing_unknown_or_mismatched_organism_without_writes(
    tmp_path, capsys, organism,
):
    human = domain()
    mouse = DomainTarget.from_dict({
        **human.to_dict(), "accession": "Q00002", "organism": "Mus musculus",
    })
    curated = seed(human, mouse)
    item = make_item(
        candidate_changes={"protein": "SHARED"}, curated_seed=curated,
        organism="Mus musculus",
    )
    target_args = authentic_cli_artifacts(tmp_path, item, curated)
    document = item_document(item=item)
    document["target_resolution"]["organism"] = organism
    pending = write_json(tmp_path / "organism-forged.json", document)
    code, output = invoke(capsys, [
        "review", "--run-id", "run", "--root", str(tmp_path), *target_args,
        "--item", str(pending), "--output", str(tmp_path / "rejected.json"),
        "--decision", "approved", "--curator", "local-curator", "--rationale", "checked",
        "--at", AT, "--confirm-all",
    ])
    assert code == 2 and output["status"] == "failed"
    queue = ReviewQueue(tmp_path / "run" / "queue.jsonl")
    assert queue.state().candidates == {}
    assert queue.state().decisions == {}
    assert_no_publication_writes(tmp_path)


def test_publish_rejects_wrong_publication_retraction_response_and_citation_tampering(tmp_path, capsys):
    item, approved, common, target_args = queue_and_approve(tmp_path, capsys)
    wrong_response = {"resultList": {"result": [{"doi": "10.1234/another-publication"}]}}
    wrong_check = RetractionCheck(
        doi=item.source.doi, source_content_sha256=item.source.content_sha256,
        source_version=item.source.version, endpoint="offline-cache", checked_at=AT,
        status="no_retraction_flag_found",
        response_sha256=sha(json.dumps(wrong_response, sort_keys=True)),
    )
    RetrievedEvidenceStore(tmp_path / "run" / "evidence").save_retraction_check(
        wrong_check, wrong_response,
    )
    document = json.loads(approved.read_text(encoding="utf-8"))
    document["retraction"] = wrong_check.to_dict()
    write_json(approved, document)
    code, output = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 2 and output["status"] == "failed"
    assert_no_publication_writes(tmp_path)

    document["retraction"] = item.retraction.to_dict()
    document["citation"]["title"] = "Fabricated citation title"
    write_json(approved, document)
    code, output = invoke(capsys, [
        "publish", *common, *target_args, "--item", str(approved), "--started-at", AT,
    ])
    assert code == 2 and output["status"] == "failed"
    assert_no_publication_writes(tmp_path)


def test_safe_failure_does_not_echo_source_or_secret_exception_text(tmp_path, capsys, monkeypatch):
    secret = "confidential source fragment and CCCN connectivity"
    monkeypatch.setattr(SourceSnapshotStore, "load", lambda *args: (_ for _ in ()).throw(ValueError(secret)))
    code, output = invoke(capsys, [
        "fetch", "--run-id", "run", "--root", str(tmp_path),
        "--doi", "10.1234/public", "--content-sha256", "0" * 64,
    ])
    assert code == 2 and output["status"] == "failed"
    assert secret not in json.dumps(output)
