"""`epsilon-flow` CLI (click): tüm alt komutlar ve hata yolları."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner

from epsilon_flow import cli


@pytest.fixture
def runner() -> CliRunner:
    return CliRunner()


def test_help_and_version(runner: CliRunner) -> None:
    res = runner.invoke(cli.main, ["--help"])
    assert res.exit_code == 0
    for cmd in ("run", "experiment", "bench", "serve", "verify"):
        assert cmd in res.output
    assert runner.invoke(cli.main, ["--version"]).exit_code == 0


def test_run_exact_rectangle(runner: CliRunner, tmp_path: Path) -> None:
    fig = tmp_path / "r.png"
    res = runner.invoke(
        cli.main,
        [
            "run",
            "--profile",
            "rectangle",
            "--eps",
            "0.1",
            "--seeds",
            "1.5,0.5",
            "--figure",
            str(fig),
        ],
    )
    assert res.exit_code == 0, res.output
    out = json.loads(res.output)
    assert out["error"] == pytest.approx((4 - np.pi) * 0.01, rel=1e-7)
    assert fig.exists()


def test_run_exact_vneck_hop(runner: CliRunner) -> None:
    res = runner.invoke(
        cli.main, ["run", "--profile", "vneck", "--eps", "0.052", "--seeds", "0.3,0.5"]
    )
    out = json.loads(res.output)
    assert out["n_components"] == 2 and out["reached"] == [0, 1]
    assert out["hops"][0][2] == pytest.approx(0.04)


def test_run_grid_and_umbra(runner: CliRunner, tmp_path: Path) -> None:
    fig = tmp_path / "g.png"
    res = runner.invoke(
        cli.main,
        [
            "run",
            "--engine",
            "grid",
            "--profile",
            "rectangle",
            "--eps",
            "0.1",
            "--seeds",
            "1.5,0.5",
            "--dx",
            "0.005",
            "--figure",
            str(fig),
        ],
    )
    assert res.exit_code == 0, res.output
    out = json.loads(res.output)
    # tek bileşenli Ω₋ε: ε-grafına gerek yok ⇒ "none"
    assert out["engine"] == "grid" and out["graph_method"] == "none"
    assert fig.exists()
    res = runner.invoke(
        cli.main,
        ["run", "--engine", "umbra", "--profile", "vneck", "--eps", "0.052", "--seeds", "0.3,0.5"],
    )
    out = json.loads(res.output)
    assert out["engine"] == "umbra" and out["n_components"] == 2


def test_run_polyline_file(runner: CliRunner, tmp_path: Path) -> None:
    f = tmp_path / "p.json"
    f.write_text(json.dumps({"xs": [0, 3], "ys": [1, 1]}))
    res = runner.invoke(
        cli.main, ["run", "--polyline", str(f), "--eps", "0.2", "--seeds", "1.5,0.5"]
    )
    assert json.loads(res.output)["error"] == pytest.approx((4 - np.pi) * 0.04, rel=1e-7)


def test_parse_seeds() -> None:
    assert cli.parse_seeds("1,2;3.5,4") == [(1.0, 2.0), (3.5, 4.0)]


def test_verify_python_checks(runner: CliRunner) -> None:
    res = runner.invoke(cli.main, ["verify"])
    assert res.exit_code == 0, res.output
    assert "tüm denetimler geçti" in res.output
    assert all(ok for _, ok, _ in cli.self_checks())


def test_verify_lean_requires_lake(runner: CliRunner, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(cli.shutil, "which", lambda _: None)
    res = runner.invoke(cli.main, ["verify", "--lean"])
    assert res.exit_code != 0 and "lake" in res.output


def test_verify_lean_audit_parsing(
    runner: CliRunner, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    (tmp_path / "formal").mkdir()
    monkeypatch.setattr(cli, "repo_root", lambda: tmp_path)
    monkeypatch.setattr(cli.shutil, "which", lambda _: "/usr/bin/lake")

    class Res:
        returncode = 0
        stdout = "'A' depends on axioms: [propext]\n'B' depends on axioms: [propext, sorryAx]\n"

    monkeypatch.setattr(cli.subprocess, "run", lambda *a, **k: Res())
    res = runner.invoke(cli.main, ["verify", "--lean"])
    assert res.exit_code != 0 and "✗ Lean" in res.output


def test_experiment_and_bench_dispatch(
    runner: CliRunner, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Betik çalıştırıcı: sahte depo kökünde argümanları aktarır ve çıktıyı üretir."""
    for rel in ("experiments", "benchmarks"):
        (tmp_path / rel).mkdir()
    marker = tmp_path / "ran.txt"
    body = f"import sys; open({str(marker)!r}, 'a').write(' '.join(sys.argv[1:]) + '|')\n"
    for name in ("run_all", "nonconvex_error", "fractal_scaling", "monotonicity_hunter"):
        (tmp_path / "experiments" / f"{name}.py").write_text(body)
    (tmp_path / "benchmarks" / "run_benchmarks.py").write_text(body)
    monkeypatch.setattr(cli, "repo_root", lambda: tmp_path)
    for which in ("q1", "q2", "q3", "all"):
        assert runner.invoke(cli.main, ["experiment", which]).exit_code == 0
    assert runner.invoke(cli.main, ["bench", "--sizes", "64", "--sizes", "128"]).exit_code == 0
    assert runner.invoke(cli.main, ["bench"]).exit_code == 0
    assert marker.read_text().count("|") == 6
    assert "--sizes 64 128" in marker.read_text()


def test_missing_script_errors(
    runner: CliRunner, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(cli, "repo_root", lambda: tmp_path)
    res = runner.invoke(cli.main, ["experiment", "q1"])
    assert res.exit_code != 0 and "bulunamadı" in res.output


def test_serve_errors(runner: CliRunner, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setattr(cli, "repo_root", lambda: tmp_path)
    (tmp_path / "web").mkdir()
    res = runner.invoke(cli.main, ["serve"])
    assert res.exit_code != 0 and "web/dist" in res.output
    monkeypatch.setattr(cli.shutil, "which", lambda _: None)
    res = runner.invoke(cli.main, ["serve", "--build"])
    assert res.exit_code != 0 and "npm" in res.output


def test_figure1_and_animate(runner: CliRunner, tmp_path: Path) -> None:
    out = tmp_path / "f.png"
    assert runner.invoke(cli.main, ["figure1", "--out", str(out)]).exit_code == 0
    assert out.exists()
    gif = tmp_path / "a.gif"
    res = runner.invoke(
        cli.main,
        [
            "animate",
            "--profile",
            "rectangle",
            "--seeds",
            "1.5,0.5",
            "--eps-max",
            "0.2",
            "--eps-min",
            "0.1",
            "--frames",
            "2",
            "--out",
            str(gif),
        ],
    )
    assert res.exit_code == 0, res.output
    assert gif.exists()
