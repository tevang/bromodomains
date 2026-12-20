"""Production engine manifest and actual revision/version handshake gates."""
from __future__ import annotations

import json
import os
import subprocess
import time

import pytest

from bromodomain_triage.literature.engines import EngineManifest, _handshake, validate_external_engine
from bromodomain_triage.orchestration.errors import ContractError
from tests.literature_helpers import manifest_for, receipt_for, write_handshake_double


def test_missing_separate_install_is_unavailable(tmp_path):
    result = validate_external_engine(manifest_for(tmp_path / "absent"))
    assert result.status == "unavailable"
    assert result.reason == "engine_not_installed"


def test_actual_revision_and_version_handshake_is_required(tmp_path):
    manifest = manifest_for(tmp_path)
    write_handshake_double(manifest)
    available = validate_external_engine(manifest)
    assert available.status == "available" and available.handshake_sha256
    wrong = manifest_for(tmp_path)
    write_handshake_double(wrong, source_revision="b" * 40)
    assert validate_external_engine(wrong).reason == "engine_handshake_identity_revision_or_schema_mismatch"
    wrong_version = manifest_for(tmp_path)
    write_handshake_double(wrong_version, version="9.9.9")
    assert validate_external_engine(wrong_version).status == "failed"


@pytest.mark.parametrize("license_name", ["proprietary", "unknown", "MIT-or-proprietary"])
def test_proprietary_or_unknown_code_license_is_failed_before_invocation(tmp_path, monkeypatch, license_name):
    manifest = manifest_for(tmp_path, code_license=license_name)
    write_handshake_double(manifest)
    monkeypatch.setattr(subprocess, "run", lambda *args, **kwargs: pytest.fail("license failure invoked engine"))
    assert validate_external_engine(manifest).status == "failed"


def test_test_double_manifest_cannot_be_validated_as_production(tmp_path):
    manifest = manifest_for(tmp_path, test_double=True)
    write_handshake_double(manifest)
    called = []
    result = validate_external_engine(
        manifest,
        runner=lambda *args: called.append(args),
    )
    assert result.status == "failed"
    assert result.reason == "test_double_cannot_validate_production_engine"
    assert called == []


def test_handshake_failures_and_malformed_output_are_not_available(tmp_path):
    manifest = manifest_for(tmp_path)
    executable = write_handshake_double(manifest)
    executable.write_text("#!/usr/bin/env python3\nprint('not json')\n", encoding="utf-8")
    assert validate_external_engine(manifest).reason == "engine_handshake_malformed"
    failed = validate_external_engine(
        manifest,
        runner=lambda *args: subprocess.CompletedProcess(args[0], 2, b"", b""),
    )
    assert failed.reason == "engine_handshake_failed"


def test_manifest_is_immutable_revision_bound_and_root_contained(tmp_path):
    with pytest.raises(ContractError, match="immutable"):
        manifest_for(tmp_path, source_revision="main")
    with pytest.raises(ContractError, match="absolute"):
        manifest_for(tmp_path, install_root="relative/install")
    with pytest.raises(ContractError, match="relative"):
        manifest_for(tmp_path, entry_point="../escape")
    valid = manifest_for(tmp_path)
    assert valid.to_dict()["schema_version"] == 1


@pytest.mark.parametrize("overflow_fd, overflow_stream, other_stream", [(1, "stdout", "stderr"), (2, "stderr", "stdout")])
def test_real_handshake_output_bound_kills_and_caps_either_pipe(tmp_path, overflow_fd, overflow_stream, other_stream):
    executable = tmp_path / "oversize-handshake"
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import os\n"
        f"os.write({3 - overflow_fd}, b'within bound')\n"
        "for _ in range(128):\n"
        f"    os.write({overflow_fd}, b'x' * 65536)\n",
        encoding="utf-8",
    )
    executable.chmod(0o700)
    completed = _handshake([str(executable)], 10.0, 128)
    assert completed.returncode != 0
    assert getattr(completed, overflow_stream) == b"x" * 129
    assert getattr(completed, other_stream) == b"within bound"


def test_handshake_timeout_survives_pipes_closing_before_child_exit(tmp_path):
    pid_path = tmp_path / "child.pid"
    manifest = manifest_for(tmp_path)
    executable = manifest.executable
    executable.parent.mkdir(parents=True, exist_ok=True)
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import os, pathlib, time\n"
        f"pathlib.Path({str(pid_path)!r}).write_text(str(os.getpid()), encoding='utf-8')\n"
        "os.close(1)\n"
        "os.close(2)\n"
        "time.sleep(2)\n",
        encoding="utf-8",
    )
    executable.chmod(0o700)
    started = time.monotonic()
    result = validate_external_engine(manifest, timeout_seconds=0.1)
    elapsed = time.monotonic() - started
    assert result.status == "failed"
    assert result.reason == "engine_handshake_timeout_or_io_failure"
    assert elapsed < 0.75
    child_pid = int(pid_path.read_text(encoding="utf-8"))
    with pytest.raises(ChildProcessError):
        os.waitpid(child_pid, os.WNOHANG)
