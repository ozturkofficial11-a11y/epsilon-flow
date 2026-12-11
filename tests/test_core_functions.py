"""Girdi doğrulama, fonksiyon kütüphanesi ve analitik yardımcıların dalları."""

from __future__ import annotations

import math

import numpy as np
import pytest
from shapely.geometry import LineString, MultiPolygon, box

from epsilon_flow import analytic, functions
from epsilon_flow.core import as_points, as_points3, check_eps, validate_piecewise_linear


@pytest.mark.parametrize("bad", [0.0, -1.0, math.inf, math.nan])
def test_check_eps_rejects(bad: float) -> None:
    with pytest.raises(ValueError):
        check_eps(bad)


def test_as_points_validation() -> None:
    assert as_points((1, 2)).shape == (1, 2)
    for bad in ([], [[1, 2, 3]], [[1, math.nan]]):
        with pytest.raises(ValueError):
            as_points(bad)
    assert as_points3((1, 2, 3)).shape == (1, 3)
    for bad in ([], [[1, 2]], [[1, 2, math.inf]]):
        with pytest.raises(ValueError):
            as_points3(bad)


def test_validate_piecewise_linear() -> None:
    for xs, ys in (
        ([0], [1]),
        ([0, 1], [1]),
        ([0, math.nan], [1, 1]),
        ([1, 0], [1, 1]),
        ([0, 1], [1, -1]),
    ):
        with pytest.raises(ValueError):
            validate_piecewise_linear(xs, ys)


def test_weierstrass_and_takagi() -> None:
    x = np.linspace(0, 2, 2001)
    w = functions.weierstrass(x, 0.5, 3, 10)
    assert np.max(np.abs(w)) <= 2.0 + 1e-12  # Σ aⁿ = 1/(1 − a)
    assert np.allclose(functions.weierstrass(x[:1000] + 1, 0.5, 3, 10), -w[:1000], atol=1e-9)
    assert functions.weierstrass_dimension(0.5, 3) == pytest.approx(2 + math.log(0.5) / math.log(3))
    assert functions.weierstrass_terms_for(1e-4, 3) >= 8
    t = functions.takagi(x / 2)
    assert t.min() >= 0 and t.max() <= 2 / 3 + 1e-9


def test_svc_and_shapes() -> None:
    iv = functions.svc_intervals(3)
    assert len(iv) == 8
    assert sum(hi - lo for lo, hi in iv) == pytest.approx(1 - 1 / 4 - 2 / 16 - 4 / 64)
    reg = functions.svc_region(2)
    assert isinstance(reg, MultiPolygon) and len(reg.geoms) == 4
    assert functions.spire(np.array([0.0]), 0.5, 3.0)[0] == 3.0
    xs, ys = functions.sawtooth_profile(3, 0.2)
    assert xs.size == 7 and ys.max() == pytest.approx(1.2)
    xs, ys = functions.notch_profile(0.3, 0.4)
    assert ys.min() == pytest.approx(0.3)
    assert functions.dumbbell(0.2, 0.1).area == pytest.approx(2 + 0.02)
    assert functions.l_shape(2, 1).area == pytest.approx(3)
    assert functions.t_shape(3, 3, 1).area == pytest.approx(3 + 2)
    assert functions.regular_polygon(6).area == pytest.approx(3 * math.sqrt(3) / 2)
    _, y = functions.figure1_profile()
    assert y.min() >= 0.06


def test_analytic_branches() -> None:
    with pytest.raises(TypeError):
        analytic.prop8_error(LineString([(0, 0), (1, 1)]), 0.1)  # type: ignore[arg-type]
    two = MultiPolygon([box(0, 0, 1, 1), box(2, 0, 3, 1)])
    assert analytic.prop8_error(two, 0.1) == pytest.approx(2 * (4 - math.pi) * 0.01)
    for g, a in ((0.0, 0.5), (1.5, 0.5), (0.1, 0.0), (0.1, 2.0)):
        with pytest.raises(ValueError):
            analytic.vneck_profile(g, a)
    with pytest.raises(ValueError):
        analytic.vneck_profile(0.1, 1.4, height=1.0, x0=0.1, length=0.2)
    assert analytic.vneck_hop_eps(0.1, math.radians(75)) < analytic.vneck_hop_eps(0.1, 0.5)
    assert analytic.vneck_gap(0.1, 0.5, 0.04) == 0.0
    assert analytic.corridor_gap(0.3, 0.1, 0.1) == 0.0
    assert analytic.corridor_gap(0.3, 0.1, 0.1, floor=True) == 0.0
    assert analytic.corridor_gap(0.19, 0.1, 0.1, floor=True) > 0.1
    assert analytic.prop8_eps_max(box(0, 0, 2, 1)) == pytest.approx(0.5)
