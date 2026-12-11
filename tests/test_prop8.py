"""Önerme 8 (konveks) ve önerdiğimiz genellemesi Önerme 8′ (konveks olmayan)."""

from __future__ import annotations

import numpy as np
import pytest

from epsilon_flow.analytic import (
    corner_loss,
    polygon_turning_angles,
    prop8_eps_max,
    prop8_error,
    prop8_sufficient_eps,
)
from epsilon_flow.exact import ExactRegion

from .conftest import random_concave_pl, random_convex_polygon, random_nonconvex_pl

FRACTIONS = (0.05, 0.5, 0.95)


def test_corner_loss_matches_paper_form() -> None:
    theta = np.linspace(0.1, np.pi - 0.01, 50)
    paper = 1.0 / np.tan(theta / 2) - (np.pi - theta) / 2
    np.testing.assert_allclose(corner_loss(np.pi - theta), paper, rtol=1e-12, atol=1e-14)


def _close(r, expected: float, rel: float = 1e-6) -> bool:
    """Richardson sonrası hata, raporlanan belirsizlik ya da rel içinde olmalı."""
    return abs(r.error - expected) <= max(2.0 * r.area_A_uncertainty, rel * expected)


@pytest.mark.parametrize("case", range(15))
def test_random_convex_polygon(rng: np.random.Generator, case: int) -> None:
    poly = random_convex_polygon(np.random.default_rng(1000 + case), n=int(rng.integers(3, 12)))
    region = ExactRegion.from_polygon(poly)
    eps_max = prop8_eps_max(poly)
    for frac in FRACTIONS:
        eps = frac * eps_max
        seed = region.erode(eps)[0].representative_point()
        r = region.flow(eps, [(seed.x, seed.y)])
        assert len(r.eroded_parts) == 1 and r.reached_parts == frozenset({0})
        assert _close(r, prop8_error(poly, eps))


@pytest.mark.parametrize("case", range(10))
def test_random_concave_pl_subgraph(case: int) -> None:
    """İçbükey PL f → konveks Ω (iki dik taban köşesiyle)."""
    xs, ys = random_concave_pl(np.random.default_rng(2000 + case), n=7)
    region = ExactRegion.from_piecewise_linear(xs, ys)
    eps_max = prop8_eps_max(region.omega)
    for frac in FRACTIONS:
        eps = frac * eps_max
        seed = region.erode(eps)[0].representative_point()
        r = region.flow(eps, [(seed.x, seed.y)])
        assert r.graph_agrees is True
        assert _close(r, prop8_error(region.omega, eps))


@pytest.mark.parametrize("case", range(10))
def test_nonconvex_pl_only_convex_vertices_contribute(case: int) -> None:
    """Soru 1 (Önerme 8′): yeterince küçük ε için içbükey köşelerin katkısı tam sıfırdır.

    Formülü tüm köşelere uygulamak (içbükeyde g(β) < 0) yanlış sonuç verir.
    """
    xs, ys = random_nonconvex_pl(np.random.default_rng(3000 + case), n=9)
    region = ExactRegion.from_piecewise_linear(xs, ys)
    betas = polygon_turning_angles(region.omega)
    assert np.any(betas < -1e-3), "test verisinde içbükey köşe olmalı"
    eps_suff = prop8_sufficient_eps(region.omega)
    for frac in (0.1, 0.5, 0.99):
        eps = frac * eps_suff
        # Yüksek çözünürlük; ~1e-8 taban μ(Ω) − μ(A) farkındaki kayan nokta iptalidir.
        r = region.flow(eps, [(xs[len(xs) // 2], 0.5 * ys[len(xs) // 2])], quad_segs=1024)
        assert len(r.eroded_parts) == 1
        expected = prop8_error(region.omega, eps, convex_only=True)
        naive = prop8_error(region.omega, eps, convex_only=False)
        assert r.error == pytest.approx(expected, rel=1e-7)
        assert abs(naive - expected) > 1e-3 * expected
