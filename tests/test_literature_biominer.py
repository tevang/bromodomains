"""BioMiner argument-vector invocation and bounded source-bound TSV adaptation."""
from __future__ import annotations

import json
import subprocess
import time

import pytest

from bromodomain_triage.literature.engines import BioMinerEngine, _biominer_process
from bromodomain_triage.literature.models import SourceDocument
from tests.literature_helpers import (
    manifest_for,
    pdf_source_from,
    write_biominer_fixture_executable,
    write_handshake_double,
)
from tests.test_literature_models import source

PDF = b"%PDF-1.4\n% tiny public engine-adapter fixture\n%%EOF"


def pdf_source(content=PDF) -> SourceDocument:
    return pdf_source_from(source().to_dict(), content)


def test_pinned_invocation_returns_source_bound_typed_candidates_and_replays(tmp_path):
    manifest = manifest_for(tmp_path / "engine")
    write_biominer_fixture_executable(manifest)
    source_doc = pdf_source()
    engine = BioMinerEngine(manifest, tmp_path / "runs")
    batch = engine.extract(source_doc, PDF)
    assert batch.status == "completed"
    extracted = batch.candidates[0]
    assert extracted.engine_name == "BioMiner"
    assert extracted.engine_version == "1.0.0"
    assert extracted.engine_revision == "a" * 40
    assert extracted.raw_input_sha256 == source_doc.content_sha256
    assert extracted.raw_output_sha256
    assert extracted.location.page == 1
    assert extracted.binds_source(source_doc)
    replay = engine.extract(source_doc, PDF)
    assert replay.to_dict() == batch.to_dict()


def test_xml_is_refused_without_handshake_process_or_xml_conversion(tmp_path):
    manifest = manifest_for(tmp_path / "engine")
    write_biominer_fixture_executable(manifest)
    calls = []
    engine = BioMinerEngine(
        manifest,
        tmp_path / "runs",
        process_runner=lambda *args, **kwargs: calls.append(args),
        handshake_runner=lambda *args: calls.append(args),
    )
    doc = source()
    batch = engine.extract(doc, b"<article>v1</article>")
    assert batch.status == "refused"
    assert "requires_exact_pdf" in batch.reason
    assert calls == []


def test_valid_engine_zero_rows_is_completed_empty_not_failed(tmp_path):
    manifest = manifest_for(tmp_path / "engine")
    write_biominer_fixture_executable(manifest, rows=[])
    batch = BioMinerEngine(manifest, tmp_path / "runs").extract(pdf_source(), PDF)
    assert batch.status == "completed_empty" and batch.candidates == ()


def test_invalid_source_location_or_response_fails_whole_batch(tmp_path):
    manifest = manifest_for(tmp_path / "engine")
    write_biominer_fixture_executable(manifest, rows=[{"section": "", "paragraph": "", "page": ""}])
    batch = BioMinerEngine(manifest, tmp_path / "runs").extract(pdf_source(), PDF)
    assert batch.status == "failed"
    assert batch.candidates == ()


def test_timeout_and_bounded_output_are_failed_not_empty(tmp_path):
    manifest = manifest_for(tmp_path / "engine")
    write_biominer_fixture_executable(manifest)

    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(args[0], 1)

    timed = BioMinerEngine(manifest, tmp_path / "timeouts", process_runner=timeout).extract(pdf_source(), PDF)
    assert timed.status == "failed" and timed.reason == "engine_invocation_timeout"
    tiny = BioMinerEngine(manifest, tmp_path / "bounded", output_bound=10).extract(pdf_source(), PDF)
    assert tiny.status == "failed"
    assert tiny.reason == "engine_tabular_output_exceeded_bound"


@pytest.mark.parametrize("overflow_fd, overflow_stream, other_stream", [(1, "stdout", "stderr"), (2, "stderr", "stdout")])
def test_real_biominer_output_bound_kills_and_caps_either_pipe(tmp_path, overflow_fd, overflow_stream, other_stream):
    from tests.literature_helpers import receipt_for

    manifest = manifest_for(tmp_path / "engine")
    executable = manifest.executable
    executable.parent.mkdir(parents=True, exist_ok=True)
    receipt = receipt_for(manifest)
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import json, os, sys\n"
        "if sys.argv[1:] == ['--literature-engine-handshake']:\n"
        f"    sys.stdout.write(json.dumps({receipt!r}))\n"
        "    raise SystemExit(0)\n"
        f"os.write({3 - overflow_fd}, b'within bound')\n"
        "for _ in range(128):\n"
        f"    os.write({overflow_fd}, b'x' * 65536)\n",
        encoding="utf-8",
    )
    executable.chmod(0o700)
    observed = {}

    def runner(argv, **kwargs):
        completed = _biominer_process(argv, **kwargs)
        observed["completed"] = completed
        return completed

    batch = BioMinerEngine(
        manifest, tmp_path / "runs", output_bound=128, process_runner=runner,
    ).extract(pdf_source(), PDF)
    assert batch.status == "failed" and batch.reason == "engine_standard_output_exceeded_bound"
    completed = observed["completed"]
    assert completed.returncode != 0
    assert getattr(completed, overflow_stream) == b"x" * 129
    assert getattr(completed, other_stream) == b"within bound"
    assert not (tmp_path / "runs" / batch.run_id / "engine-run.json").exists()


def test_biominer_timeout_survives_pipes_closing_before_child_exit(tmp_path):
    from tests.literature_helpers import receipt_for

    manifest = manifest_for(tmp_path / "engine")
    executable = manifest.executable
    executable.parent.mkdir(parents=True, exist_ok=True)
    receipt = receipt_for(manifest)
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import json, os, sys, time\n"
        "if sys.argv[1:] == ['--literature-engine-handshake']:\n"
        f"    sys.stdout.write(json.dumps({receipt!r}))\n"
        "    raise SystemExit(0)\n"
        "os.close(1)\n"
        "os.close(2)\n"
        "time.sleep(2)\n",
        encoding="utf-8",
    )
    executable.chmod(0o700)
    started = time.monotonic()
    batch = BioMinerEngine(
        manifest, tmp_path / "runs", timeout_seconds=0.1,
    ).extract(pdf_source(), PDF)
    assert time.monotonic() - started < 0.75
    assert batch.status == "failed" and batch.reason == "engine_invocation_timeout"
    assert batch.candidates == ()
    assert not (tmp_path / "runs" / batch.run_id / "engine-run.json").exists()


def test_replay_receipt_must_match_the_exact_engine_run_id(tmp_path):
    manifest = manifest_for(tmp_path / "engine")
    write_biominer_fixture_executable(manifest)
    engine = BioMinerEngine(manifest, tmp_path / "runs")
    batch = engine.extract(pdf_source(), PDF)
    assert batch.status == "completed"
    receipt_path = tmp_path / "runs" / batch.run_id / "engine-run.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    receipt["engine_run_id"] = "biominer-" + "0" * 24
    assert receipt["engine_run_id"] != batch.run_id
    receipt_path.write_text(json.dumps(receipt), encoding="utf-8")
    rejected = engine.extract(pdf_source(), PDF)
    assert rejected.status == "failed"
    assert rejected.reason == "engine_run_receipt_authentication_failed"
    assert rejected.candidates == ()


def test_argument_vector_never_uses_shell(tmp_path):
    manifest = manifest_for(tmp_path / "engine")
    write_biominer_fixture_executable(manifest)
    observed = {}
    real_run = subprocess.run

    def capture(argv, **kwargs):
        observed["argv"] = argv
        observed["shell"] = kwargs.get("shell", False)
        kwargs.pop("output_bound")
        kwargs.update(stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
        return real_run(argv, **kwargs)

    # Capture at the process runner boundary as well as asserting list argv.
    engine = BioMinerEngine(manifest, tmp_path / "runs", process_runner=lambda argv, **kwargs: capture(argv, shell=False, **kwargs))
    assert engine.extract(pdf_source(), PDF).status == "completed"
    assert isinstance(observed["argv"], list)
    assert observed["shell"] is False
    assert "--pdf" in observed["argv"] and ";" not in observed["argv"]
