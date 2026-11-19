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
from bromodomain_triage.literature.models import AcquisitionBatch, ReviewBudget
from bromodomain_triage.literature.queue import ReviewQueue
from bromodomain_triage.literature.sources import SourceSnapshotStore
from tests.literature_helpers import manifest_for, pdf_source_from
from tests.test_literature_models import source
from tests.test_literature_publication import make_item

AT = "2026-01-05T12:00:00+00:00"


def invoke(capsys: pytest.CaptureFixture[str], argv: list[str]) -> tuple[int, dict[str, object]]:
    result = main(argv)
    captured = capsys.readouterr()
    assert captured.err == ""
    lines = captured.out.splitlines()
    assert len(lines) == 1
    return result, json.loads(lines[0])


def item_document(*, decision: bool = False) -> dict[str, object]:
    item = make_item()
    document: dict[str, object] = {
        "candidate": item.candidate.to_dict(),
        "source": item.source.to_dict(),
        "standardized": asdict(item.standardized),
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
    pending = write_json(tmp_path / "pending.json", item_document())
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
        "review", *common, "--item", str(pending), "--output", str(approved),
        "--decision", "approved", "--curator", "local-curator", "--rationale", "All synthetic fixture checks reviewed",
        "--at", AT, "--confirm-all",
    ])
    assert code == 0 and output["status"] == "approved"
    code, replay = invoke(capsys, [
        "review", *common, "--item", str(pending), "--output", str(approved),
        "--decision", "approved", "--curator", "local-curator", "--rationale", "All synthetic fixture checks reviewed",
        "--at", AT, "--confirm-all",
    ])
    assert code == 0 and replay["recorded"] is False and replay["decision_id"] == output["decision_id"]

    code, published = invoke(capsys, ["publish", *common, "--item", str(approved), "--started-at", AT])
    assert code == 0 and published["status"] == "phase_committed" and published["row_count"] == 1
    code, status = invoke(capsys, [
        "status", *common, "--journal", str(tmp_path / "run" / "publication-journal.json"),
    ])
    assert code == 0 and status["status"] == "initialized"
    assert status["publication_journal"]["state"] == "phase_committed"
    assert status["queue"]["decisions"] == 1 and status["queue"]["publications"] == 1
    with Ledger(tmp_path / "run" / "ledger.sqlite") as ledger:
        assert len(ledger.query(include_superseded=True)) == 1


def test_review_rejection_does_not_publish(tmp_path, capsys):
    pending = write_json(tmp_path / "pending.json", item_document())
    rejected = tmp_path / "rejected.json"
    common = ["--run-id", "run", "--root", str(tmp_path)]
    review_command = [
        "review", *common, "--item", str(pending), "--output", str(rejected),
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
    code, output = invoke(capsys, ["publish", *common, "--item", str(rejected), "--started-at", AT])
    assert code == 2 and output["status"] == "failed"
    with Ledger(tmp_path / "run" / "ledger.sqlite") as ledger:
        assert ledger.query(include_superseded=True) == []


def test_safe_failure_does_not_echo_source_or_secret_exception_text(tmp_path, capsys, monkeypatch):
    secret = "confidential source fragment and CCCN connectivity"
    monkeypatch.setattr(SourceSnapshotStore, "load", lambda *args: (_ for _ in ()).throw(ValueError(secret)))
    code, output = invoke(capsys, [
        "fetch", "--run-id", "run", "--root", str(tmp_path),
        "--doi", "10.1234/public", "--content-sha256", "0" * 64,
    ])
    assert code == 2 and output["status"] == "failed"
    assert secret not in json.dumps(output)
