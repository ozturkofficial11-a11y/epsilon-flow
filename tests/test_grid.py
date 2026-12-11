"""Izgara motoru: KD-Tree ≡ hash, chain_levels ≡ flow, çözünürlük denetimi, monotonluk."""

from __future__ import annotations

import itertools
import math
import warnings

import numpy as np
import pytest
from shapely.geometry import box

from epsilon_flow import _numba_kernels
from epsilon_flow.core import ResolutionWarning
from epsilon_flow.functions import dumbbell, figure1_profile, l_shape
from epsilon_flow.grid import GridRegion

needs_numba = pytest.mark.skipif(not _numba_kernels.available(), reason="numba yok")


def _region(kind: str, dx: float) -> GridRegion:
    if kind == "dumbbell":
        return GridRegion.from_polygon(dumbbell(0.198, 0.05), dx=dx)
    if kind == "L":
        return GridRegion.from_polygon(l_shape(), dx=dx)
    xs, ys = figure1_profile()
    return GridRegion.from_piecewise_linear(xs, ys, dx=dx)


@needs_numba
@pytest.mark.parametrize("kind", ["dumbbell", "L", "fig1"])
@pytest.mark.parametrize("eps", [0.047, 0.1, 0.173])
def test_hash_equals_kdtree_bitwise(kind: str, eps: float) -> None:
    g = _region(kind, 0.004)
    seed = [(0.3, 0.3)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = g.flow(eps, seed, graph="kdtree")
        b = g.flow(eps, seed, graph="hash")
    assert a.edges == b.edges
    assert np.array_equal(a.C_inf, b.C_inf)
    assert np.array_equal(a.A_inf, b.A_inf)


@pytest.mark.parametrize("eps", [0.047, 0.1])
def test_chain_levels_match_component_graph(eps: float) -> None:
    g = _region("fig1", 0.005)
    seed = [(0.8, 0.45)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        levels = g.chain_levels(eps, seed)
        r = g.flow(eps, seed)
    assert all(np.all(a <= b) for a, b in itertools.pairwise(levels))
    assert np.array_equal(levels[-1], r.C_inf)


def test_resolution_guard() -> None:
    g = GridRegion.from_polygon(box(0, 0, 1, 1), dx=0.01)
    with pytest.raises(ValueError, match="√2"):
        g.flow(0.012, [(0.5, 0.5)])
    with pytest.warns(ResolutionWarning):
        g.flow(0.1, [(0.5, 0.5)])


def test_seed_outside_omega_rejected() -> None:
    g = GridRegion.from_polygon(box(0, 0, 1, 1), dx=0.01)
    with pytest.raises(ValueError, match="Ω_h"):
        g.flow(0.3, [(1.5, 0.5)])


def test_grid_monotonicity_violations_are_subpixel() -> None:
    """Teorem B gerçek A için monotonluğu kanıtlar; ayrık modelde A-adımındaki ~0.7h yuvarlama
    yüzünden piksel ölçeğinde ihlal olabilir. İhlaller h·çevre'nin küçük bir kesriyle sınırlı
    olmalı ve çözünürlük arttıkça küçülmeli (sahte karşı-örnek değil, ayrıklaştırma hatası)."""
    worst = []
    for dx in (0.008, 0.004, 0.002):
        g = _region("fig1", dx)
        perimeter = 2 * (4.0 + 1.1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            areas = [g.flow(e, [(0.8, 0.45)]).area_A for e in np.geomspace(0.25, 0.03, 25)]
        drop = max(0.0, -float(np.min(np.diff(areas))))
        assert drop <= 0.05 * dx * perimeter
        worst.append(drop)
    assert worst[-1] <= worst[0]


def test_anisotropic_grid_rectangle() -> None:
    g = GridRegion.from_function(lambda x: np.full_like(x, 1.0), 0.0, 3.0, dx=0.002, dy=0.001)
    r = g.flow(0.1037, [(1.5, 0.5)], warn=False)
    assert r.error == pytest.approx((4 - math.pi) * 0.1037**2, rel=0.05)
