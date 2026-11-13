"""Thin command forwarding, output locations and incomplete-run semantics."""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from bromodomain_triage.orchestration import cli
from bromodomain_triage.orchestration.models import (
    POLICY_MANUAL_ONLY,
    DomainGroupMap,
)

from tests.test_orchestration_contracts import spec


def _fake_orchestration(monkeypatch, *, status="completed"):
    calls = {}

    def fake_make_spec(paths, **kwargs):
        calls["paths"] = paths
        calls["make"] = kwargs
        return spec(
            run_id=kwargs["run_id"],
            worker_cap=kwargs["worker_cap"],
            requery_cap=kwargs["requery_cap"],
            inference_rerun_cap=kwargs["inference_rerun_cap"],
            conflict_policy=kwargs["conflict_policy"],
            domain_group_map=kwargs["domain_group_map"] or DomainGroupMap(
                version="canonical-ungrouped-v1", groups={},
                curation_ref="curated:no-domain-groups-v1",
            ),
            allow_external_egress=kwargs["allow_external_egress"],
        )

    def fake_run(run_spec, paths, **kwargs):
        calls["run_spec"] = run_spec
        assert paths is calls["paths"]
        calls["run"] = kwargs
        return SimpleNamespace(
            manifest=SimpleNamespace(
                run_id=run_spec.run_id,
                status=status,
                logical_fingerprint="a" * 64,
            ),
            final_snapshot_id="b" * 64,
            csv_path=Path(kwargs["csv_path"]),
            dossier_path=Path(kwargs["dossier_path"]),
        )

    monkeypatch.setattr(cli, "make_canonical_spec", fake_make_spec)
    monkeypatch.setattr(cli, "run_orchestrated", fake_run)
    return calls


def test_cli_forwards_all_configuration_group_map_resume_and_default_outputs(
    tmp_path, monkeypatch, capsys
):
    group_path = tmp_path / "groups.json"
    group_path.write_text(json.dumps({
        "schema_version": 1,
        "version": "curated-cli-groups-v1",
        "groups": {"BRD": ["O15164:899-1006"]},
        "curation_ref": "curated:cli-test",
    }), encoding="utf-8")
    calls = _fake_orchestration(monkeypatch)
    store_root = tmp_path / "run-state"

    exit_code = cli.main([
        "--run-id", "cli-forward",
        "--store-root", str(store_root),
        "--workers", "4",
        "--requery-cap", "0",
        "--inference-rerun-cap", "3",
        "--conflict-policy", POLICY_MANUAL_ONLY,
        "--domain-group-map", str(group_path),
        "--allow-external-egress",
        "--resume",
    ])

    assert exit_code == 0
    assert calls["make"] == {
        "worker_cap": 4,
        "requery_cap": 0,
        "inference_rerun_cap": 3,
        "conflict_policy": POLICY_MANUAL_ONLY,
        "domain_group_map": DomainGroupMap(
            version="curated-cli-groups-v1",
            groups={"BRD": ("O15164:899-1006",)},
            curation_ref="curated:cli-test",
        ),
        "allow_external_egress": True,
        "run_id": "cli-forward",
    }
    run_root = store_root / "cli-forward"
    assert calls["run"] == {
        "store_root": store_root,
        "csv_path": run_root / "outputs" / "hit_triage_report.csv",
        "dossier_path": run_root / "outputs" / "hit_triage_dossier.md",
        "resume": True,
    }
    summary = json.loads(capsys.readouterr().out)
    assert summary["status"] == "completed"
    assert summary["manifest"] == str(run_root / "manifest.json")
    assert summary["trace"] == str(run_root / "events.jsonl")
    assert summary["evaluation"] == str(run_root / "evaluation.json")


def test_cli_returns_two_for_incomplete_run_and_honours_output_destinations(
    tmp_path, monkeypatch, capsys
):
    calls = _fake_orchestration(monkeypatch, status="incomplete")
    csv_path = tmp_path / "published" / "report.csv"
    dossier_path = tmp_path / "published" / "dossier.md"

    exit_code = cli.main([
        "--run-id", "cli-incomplete",
        "--store-root", str(tmp_path / "state"),
        "--csv", str(csv_path),
        "--dossier", str(dossier_path),
    ])

    assert exit_code == 2
    assert calls["make"]["worker_cap"] == 2
    assert calls["make"]["domain_group_map"] is None
    assert calls["make"]["allow_external_egress"] is False
    assert calls["run"]["csv_path"] == csv_path
    assert calls["run"]["dossier_path"] == dossier_path
    assert calls["run"]["resume"] is False
    summary = json.loads(capsys.readouterr().out)
    assert summary["status"] == "incomplete"
    assert summary["csv"] == str(csv_path)
    assert summary["dossier"] == str(dossier_path)


@pytest.mark.parametrize("option,value", [
    ("--workers", "0"),
    ("--workers", "5"),
    ("--requery-cap", "-1"),
    ("--inference-rerun-cap", "-1"),
])
def test_cli_rejects_out_of_bounds_workers_and_caps_before_execution(option, value):
    with pytest.raises(SystemExit) as exc_info:
        cli.main(["--run-id", "cli-invalid", option, value])
    assert exc_info.value.code == 2
