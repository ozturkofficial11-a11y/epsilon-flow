"""Hızlandırılmış (numba) ↔ saf Python/SciPy regresyon testleri: sonuçlar birebir aynı olmalı."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from scipy import ndimage

from epsilon_flow import _numba_kernels as nk
from epsilon_flow import grid
from epsilon_flow.grid import GridRegion

pytestmark = pytest.mark.skipif(not nk.available(), reason="numba yok")


@pytest.mark.parametrize("seed", range(12))
def test_boundary_pixels_identical(seed: int) -> None:
    rng = np.random.default_rng(seed)
    E = ndimage.binary_opening(rng.random((97, 131)) > 0.45)
    a = grid._boundary_pixels(E)
    b = nk.boundary_pixels(np.ascontiguousarray(E))
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    c = nk._boundary_impl(E)  # derlenmemiş saf Python sürümü
    assert np.array_equal(a[0], c[0]) and np.array_equal(a[1], c[1])


@pytest.mark.parametrize("seed", range(20))
def test_random_profiles_hash_equals_kdtree(seed: int) -> None:
    rng = np.random.default_rng(100 + seed)
    xs = np.linspace(0, 3, 14)
    ys = rng.uniform(0.15, 1.0, xs.size)
    ys[rng.choice(np.arange(1, 13), 3, replace=False)] = rng.uniform(0.03, 0.12, 3)
    g = GridRegion.from_piecewise_linear(xs, ys, dx=0.004, dy=float(rng.choice([0.004, 0.003])))
    k = int(np.argmax(ys[1:-1])) + 1
    seeds = [(xs[k], 0.5 * ys[k])]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for eps in rng.uniform(0.02, 0.2, 3):
            a = g.flow(float(eps), seeds, graph="kdtree")
            b = g.flow(float(eps), seeds, graph="hash")
            assert a.edges == b.edges
            assert a.reached_labels == b.reached_labels
            assert np.array_equal(a.A_inf, b.A_inf)


@pytest.mark.parametrize("eps", [0.013, 0.05, 0.11])
def test_1d_kernels_compiled_equals_python(eps: float) -> None:
    rng = np.random.default_rng(3)
    x = np.linspace(0, 1, 2001)
    f = 0.5 + 0.2 * np.cumsum(rng.normal(size=x.size)) / 40
    dx = float(x[1] - x[0])
    h1 = nk.erode1d(f, dx, eps)
    h2 = nk._erode1d_impl(f, dx, eps)
    np.testing.assert_array_equal(h1, h2)
    reached = np.isfinite(h1) & (h1 >= eps)
    np.testing.assert_array_equal(
        nk.dilate1d(np.where(reached, h1, -np.inf), reached, dx, eps),
        nk._dilate1d_impl(np.where(reached, h1, -np.inf), reached, dx, eps),
    )
