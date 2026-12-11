"""Örneklenmiş 1B motor (fraktal deneylerin motoru): sıçrama, çekirdek ve hata yolları."""

from __future__ import annotations

import math

import numpy as np
import pytest

from epsilon_flow import umbra
from epsilon_flow.analytic import vneck_hop_eps, vneck_profile
from epsilon_flow.exact import ExactRegion


def _vneck(n: int = 40001) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = vneck_profile(0.1, math.radians(30))
    x = np.linspace(xs[0], xs[-1], n)
    return x, np.interp(x, xs, ys)


def test_sampled_matches_exact_with_seeds() -> None:
    x, f = _vneck()
    xs, ys = vneck_profile(0.1, math.radians(30))
    hop = vneck_hop_eps(0.1, math.radians(30))
    for eps, reached in ((0.052, 2), (1.05 * hop, 1)):
        s = umbra.sampled_flow(x, f, eps, [(0.3, 0.5)])
        assert s.n_components == 2 and int(s.reached_runs.sum()) == reached
        ex = ExactRegion.from_piecewise_linear(xs, ys).flow(eps, [(0.3, 0.5)])
        assert s.error == pytest.approx(ex.error, rel=5e-3)


def test_sampled_inactive_seed_and_no_seed() -> None:
    x, f = _vneck(8001)
    s = umbra.sampled_flow(x, f, 0.05, [(0.3, 0.01)])  # çekirdek Ω₋ε dışında
    assert s.area_A == 0.0 and not s.reached_runs.any()
    s_all = umbra.sampled_flow(x, f, 0.05)  # çekirdeksiz: tüm aralıklar ulaşılmış (açma)
    assert s_all.reached_runs.all()


def test_sampled_errors() -> None:
    x, f = _vneck(1001)
    with pytest.raises(ValueError, match="eşit"):
        umbra.sampled_flow(np.r_[x[:-1], x[-1] + 1], f, 0.05)
    with pytest.raises(ValueError, match="2·dx"):
        umbra.sampled_flow(x, f, 1e-4)


def test_oscillation_integral_linear() -> None:
    x = np.linspace(0, 1, 10001)
    dx = float(x[1] - x[0])
    v = umbra.oscillation_integral(3 * x, dx, 0.01)
    assert v == pytest.approx(3 * 0.02, rel=0.02)


def test_h_eps_and_empty_domain() -> None:
    xs, ys = vneck_profile(0.1, math.radians(30))
    h = umbra.h_eps(xs, ys, 0.05, [0.01, 0.3, 1.0])
    assert math.isnan(h[0]) and h[1] > 0.05
    assert umbra.j_intervals([0, 0.05], [1, 1], 0.05).shape == (0, 2)
    assert umbra.omega_area([0, 1, 2], [1, 2, 1]) == pytest.approx(3.0)


def test_reach_zero_segment_and_seed_validation() -> None:
    xs, ys = [0, 1, 2, 3, 4], [1, 1, 0, 0, 1]  # f ≡ 0 parçası [2, 3]
    info = umbra.reach(xs, ys, 0.1, [(0.5, 0.5)])
    assert all(hi < 2.0 or lo > 3.0 for lo, hi in info.intervals)
    with pytest.raises(ValueError, match="Ω içinde"):
        umbra.reach(xs, ys, 0.1, [(2.5, 0.5)])
