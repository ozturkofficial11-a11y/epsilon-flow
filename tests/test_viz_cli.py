"""viz ve CLI duman testleri (Agg arka ucu, geçici dizin)."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

from epsilon_flow import viz
from epsilon_flow.exact import ExactRegion
from epsilon_flow.functions import figure1_profile
from epsilon_flow.grid import GridRegion


def test_figure1_and_plots(tmp_path: Path) -> None:
    region = ExactRegion.from_piecewise_linear(*figure1_profile())
    viz.figure1(region, 0.12, [(0.8, 0.45)], tmp_path / "f1.png")
    assert (tmp_path / "f1.png").stat().st_size > 10_000
    g = GridRegion.from_piecewise_linear(*figure1_profile(), dx=0.01)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        viz.plot_grid(g.flow(0.1, [(0.8, 0.45)]), title="ızgara")


def test_neck_animation_gif(tmp_path: Path) -> None:
    region = ExactRegion.from_piecewise_linear(*figure1_profile())
    out = viz.neck_animation(
        region, np.geomspace(0.15, 0.02, 4), [(0.8, 0.45)], tmp_path / "a.gif", fps=4
    )
    assert out.suffix == ".gif" and out.stat().st_size > 1000


def test_mp4_falls_back_to_gif_without_ffmpeg(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(viz.shutil, "which", lambda _: None)
    region = ExactRegion.from_piecewise_linear([0.0, 3.0], [1.0, 1.0])
    with pytest.warns(RuntimeWarning, match="ffmpeg"):
        out = viz.neck_animation(region, [0.2, 0.1], [(1.5, 0.5)], tmp_path / "a.mp4")
    assert out.suffix == ".gif"
