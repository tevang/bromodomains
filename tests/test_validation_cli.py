from __future__ import annotations

from types import SimpleNamespace

import pytest

from bromodomain_triage.validation import cli
from bromodomain_triage.validation.coordinator import ValidationExecutionError
from bromodomain_triage.validation.execution import HoldoutError


def test_documented_cli_help_is_available(capsys):
    with pytest.raises(SystemExit) as exit_info:
        cli.build_parser().parse_args(["--help"])
    assert exit_info.value.code == 0
    help_text = capsys.readouterr().out
    assert "bromodomain-triage-validate" in help_text
    assert "--run-root" in help_text and "--output-root" in help_text
    assert "--regression-fixture" in help_text


def test_cli_forwards_unique_roots_and_returns_gate_status(tmp_path, monkeypatch, capsys):
    calls = []

    def fake_run_validation(**kwargs):
        calls.append(kwargs)
        return SimpleNamespace(
            result_path=kwargs["output_root"] / "result.json",
            summary_path=kwargs["output_root"] / "summary.md",
            result=SimpleNamespace(atad2=SimpleNamespace(status="not_reached_without_held_out_row"), passed=False),
        )

    monkeypatch.setattr(cli, "run_validation", fake_run_validation)
    fixture = tmp_path / "pins.json"
    exit_code = cli.main([
        "--run-root", str(tmp_path / "run"), "--output-root", str(tmp_path / "output"),
        "--regression-fixture", str(fixture),
    ])
    assert exit_code == 1
    assert calls == [{
        "run_root": tmp_path / "run", "output_root": tmp_path / "output",
        "regression_fixture_path": fixture,
    }]
    assert "not_reached_without_held_out_row" in capsys.readouterr().out

    monkeypatch.setattr(cli, "run_validation", lambda **kwargs: SimpleNamespace(
        result_path=kwargs["output_root"] / "result.json",
        summary_path=kwargs["output_root"] / "summary.md",
        result=SimpleNamespace(atad2=SimpleNamespace(status="survives_via_other_evidence"), passed=True),
    ))
    assert cli.main(["--run-root", str(tmp_path / "other-run"), "--output-root", str(tmp_path / "other-output")]) == 0


def test_cli_infrastructure_failure_is_distinct_from_scientific_gate_failure(tmp_path, monkeypatch, capsys):
    def fail(**_kwargs):
        raise ValidationExecutionError("required stage failed")

    monkeypatch.setattr(cli, "run_validation", fail)
    assert cli.main(["--run-root", str(tmp_path / "run"), "--output-root", str(tmp_path / "output")]) == 2
    assert "validation infrastructure failure" in capsys.readouterr().err


@pytest.mark.parametrize("reason", [
    "evidence selector must resolve to exactly one current row, found 2",
    "selected evidence survived in regenerated artifact matches.jsonl",
    "committed input/deliverable changed: library",
    "committed regression fixture changed during validation",
])
def test_cli_holdout_integrity_failures_return_two_with_safe_stage_diagnostics(
    reason, tmp_path, monkeypatch, capsys,
):
    def fail(**_kwargs):
        raise HoldoutError(reason)

    monkeypatch.setattr(cli, "run_validation", fail)
    exit_code = cli.main([
        "--run-root", str(tmp_path / "run"), "--output-root", str(tmp_path / "output"),
    ])
    captured = capsys.readouterr()
    assert exit_code == 2
    assert captured.out == ""
    assert captured.err == f"validation infrastructure failure: {reason}\n"
    assert "Traceback" not in captured.err and "ATAD2 outcome" not in captured.err
