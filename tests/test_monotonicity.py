"""Soru 3: ε' < ε ⇒ A^ε ⊂ A^{ε'} (kanıt: docs/acik_sorular.md §4). Sayısal doğrulama."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from epsilon_flow.exact import ExactRegion


def _random_profile_with_dips(rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    n = 14
    xs = np.linspace(0.0, 6.0, n) + np.concatenate([[0], rng.uniform(-0.15, 0.15, n - 2), [0]])
    ys = rng.uniform(0.3, 1.2, n)
    dips = rng.choice(np.arange(2, n - 2), size=3, replace=False)
    ys[dips] = rng.uniform(0.02, 0.15, 3)  # tabana yaklaşan boğazlar
    return xs, ys


@pytest.mark.parametrize("case", range(6))
def test_area_monotone_and_sets_nested(case: int) -> None:
    rng = np.random.default_rng(4000 + case)
    xs, ys = _random_profile_with_dips(rng)
    region = ExactRegion.from_piecewise_linear(xs, ys)
    k = 1 + int(np.argmax(ys[1:-1]))  # iç kırılma noktası: çekirdek Ω'nun içinde olmalı
    seed = [(xs[k], 0.5 * ys[k])]
    eps_values = np.geomspace(0.4, 0.004, 40)
    results = [region.flow(e, seed, quad_segs=64, warn=False) for e in eps_values]
    areas = np.array([r.area_A for r in results])
    unc = np.array([r.area_A_uncertainty for r in results])
    # μ(A^ε) ε azaldıkça azalmamalı (Richardson belirsizliği kadar pay).
    assert np.all(np.diff(areas) >= -(unc[1:] + unc[:-1] + 1e-10))
    # Küme içermesi: A^ε \ A^{ε'} yalnızca yay yaklaşıklığı kadar olabilir.
    for big, small in itertools.pairwise(results):
        leak = big.A_inf.difference(small.A_inf).area
        assert leak <= 1e-4 * big.eps**2 * len(region.omega.exterior.coords) + 1e-12
