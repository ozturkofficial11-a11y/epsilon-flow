"""3B genelleme: kutu hata formülü, 3B ızgara motoru, tünel atlaması, çekirdeksiz bileşen."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

from epsilon_flow import _numba_kernels
from epsilon_flow.analytic import (
    box3d_error,
    box_error,
    corridor_gap,
    example9_error,
    unit_ball_volume,
)
from epsilon_flow.core import ResolutionWarning
from epsilon_flow.grid3d import GridRegion3D, GridSpec3D, corrected_edt3d, tunnel_rooms

needs_numba = pytest.mark.skipif(not _numba_kernels.available(), reason="numba yok")
EPS = 0.1


# ------------------------------------------------------------------ analitik formül
def test_unit_ball_volumes() -> None:
    assert unit_ball_volume(1) == pytest.approx(2.0)
    assert unit_ball_volume(2) == pytest.approx(math.pi)
    assert unit_ball_volume(3) == pytest.approx(4 * math.pi / 3)


@pytest.mark.parametrize(("w", "h", "eps"), [(3.0, 1.0, 0.2), (1.0, 1.0, 0.5), (2.0, 0.7, 0.1)])
def test_box_error_reduces_to_example9(w: float, h: float, eps: float) -> None:
    assert box_error([w, h], eps) == pytest.approx(example9_error(eps), rel=1e-13)


@pytest.mark.parametrize(
    ("w", "d", "h", "eps"), [(1.0, 0.8, 0.6, 0.1), (2.0, 2.0, 2.0, 1.0), (3.0, 1.0, 0.5, 0.25)]
)
def test_box3d_formula(w: float, d: float, h: float, eps: float) -> None:
    """(4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³ — Steiner formülünden (bkz. analytic.box_error)."""
    expected = (4 - math.pi) * (w + d + h - 6 * eps) * eps**2 + (8 - 4 * math.pi / 3) * eps**3
    assert box3d_error(w, d, h, eps) == pytest.approx(expected, rel=1e-14)
    assert box_error([w, d, h], eps) == pytest.approx(expected, rel=1e-12)


def test_box3d_formula_by_direct_steiner() -> None:
    """Bağımsız türetme: μ(Ω) − [abc + 2(ab+bc+ca)ε + π(a+b+c)ε² + 4πε³/3], a_i = w_i − 2ε."""
    w, d, h, e = 1.3, 0.9, 0.7, 0.11
    a, b, c = w - 2 * e, d - 2 * e, h - 2 * e
    steiner = a * b * c + 2 * (a * b + b * c + c * a) * e + math.pi * (a + b + c) * e**2
    steiner += 4 * math.pi * e**3 / 3
    assert w * d * h - steiner == pytest.approx(box3d_error(w, d, h, e), rel=1e-12)


def test_box_error_requires_two_eps_le_min_width() -> None:
    with pytest.raises(ValueError, match="2ε"):
        box_error([1.0, 0.1, 1.0], 0.2)


# ------------------------------------------------------------------ 3B ızgara motoru
def test_box3d_grid_converges_to_formula() -> None:
    w, d, h, e = 1.0, 0.8, 0.6, 0.0937
    exact = box3d_error(w, d, h, e)
    rel = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for ratio in (10, 16, 24):
            g = GridRegion3D.box(w, d, h, h=e / ratio)
            rel.append(abs(g.flow(e, [(0.5, 0.4, 0.3)]).error - exact) / exact)
    assert rel[-1] < 0.05
    assert rel[0] > rel[1] > rel[2]  # O(h) yakınsama


@needs_numba
@pytest.mark.parametrize("kind", ["box", "tunnel"])
def test_hash3d_equals_kdtree_bitwise(kind: str) -> None:
    g = (
        GridRegion3D.box(1.0, 0.8, 0.6, h=0.01)
        if kind == "box"
        else tunnel_rooms(0.5, 1.95 * EPS, 0.01, h=EPS / 12)
    )
    seed = [(0.25, 0.25, 0.25)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = g.flow(0.0937 if kind == "box" else EPS, seed, graph="kdtree")
        b = g.flow(0.0937 if kind == "box" else EPS, seed, graph="hash")
    assert a.edges == b.edges
    assert np.array_equal(a.C_inf, b.C_inf) and np.array_equal(a.A_inf, b.A_inf)


@pytest.mark.parametrize(("length", "hops"), [(0.1 * EPS, True), (1.5 * EPS, False)])
@pytest.mark.parametrize("ratio", [12, 16])
def test_tunnel_hop(length: float, hops: bool, ratio: int) -> None:
    """İki oda + kare tünel (w = 1.95ε < 2ε ⇒ Ω₋ε kopuk). Kesin boşluk L + 2√(ε² − w²/4):
    L = 0.1ε → 0.544ε (atlar), L = 1.5ε → 1.94ε (atlamaz)."""
    w = 1.95 * EPS
    exact_gap = corridor_gap(w, length, EPS)
    assert (exact_gap < EPS) is hops
    g = tunnel_rooms(0.5, w, length, h=EPS / ratio)
    r = g.flow(EPS, [(0.25, 0.25, 0.25)], graph="auto")
    assert r.n_components == 2
    assert (len(r.reached_labels) == 2) is hops
    if hops:
        # 3B'de Ω₋ε'nin tünel ağzındaki ucu koni biçiminde çok sivridir ve tünel genişliği
        # voksellere yuvarlanır: ızgara boşluğu kesin değerden büyük ölçer (tek yönlü).
        gap = r.edges[0][2]
        assert exact_gap - 2 * g.spec.h <= gap < EPS


def test_seedless_component_3d() -> None:
    """İki ayrık kutu, çekirdek yalnızca birinde: diğeri hiçbir ε için dolmaz."""
    h = 0.01
    spec = GridSpec3D(0, 0, 0, h, h, h, 104, 50, 50)
    zc = (np.arange(50) + 0.5) * h
    xc = (np.arange(104) + 0.5) * h
    _Z, _Y, X = np.meshgrid(zc, zc, xc, indexing="ij")
    mask = (X < 0.5) | (X > 0.54)
    g = GridRegion3D.from_mask(mask, spec)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for eps in (0.03, 0.08, 0.15, 0.24):
            r = g.flow(eps, [(0.25, 0.25, 0.25)])
            assert not np.any(r.A_inf & (X > 0.54))
            assert r.reached_labels <= {1}


def test_resolution_guard_3d() -> None:
    g = GridRegion3D.box(0.5, 0.5, 0.5, h=0.01)
    with pytest.raises(ValueError, match="√3"):
        g.flow(0.015, [(0.25, 0.25, 0.25)])
    with pytest.warns(ResolutionWarning):
        g.flow(0.05, [(0.25, 0.25, 0.25)])
    with pytest.raises(ValueError, match="Ω_h"):
        g.flow(0.1, [(0.9, 0.25, 0.25)])


def test_seed_outside_eroded_reaches_nothing_3d() -> None:
    g = GridRegion3D.box(0.5, 0.5, 0.5, h=0.01)
    r = g.flow(0.1, [(0.25, 0.25, 0.02)], warn=False)
    assert not r.seed_active[0] and r.volume_A == 0.0


def test_anisotropic_corrected_edt3d_axis_aligned() -> None:
    """Eksene paralel sınırda yöne bağlı yarım adım tam olarak dx/2, dy/2, dz/2 olmalı."""
    spec = GridSpec3D(0, 0, 0, 0.02, 0.01, 0.005, 10, 10, 10)
    inside = np.ones((10, 10, 10), bool)
    padded = np.pad(inside, 1, constant_values=False)
    d = corrected_edt3d(padded, spec)[1:-1, 1:-1, 1:-1]
    assert d[5, 5, 0] == pytest.approx(0.01)  # x-duvarı: (0 + ½)·dx
    assert d[5, 0, 5] == pytest.approx(0.005)  # y-duvarı
    assert d[0, 5, 5] == pytest.approx(0.0025)  # z-duvarı


def test_wavy_surface_monotone_and_bounded() -> None:
    """Dalgalı yüzey: A ⊂ Ω ve hacim ε azalırken (ayrıklaştırma payıyla) azalmaz."""
    g = GridRegion3D.from_function(
        lambda X, Y: 0.4 + 0.1 * np.sin(6 * X) * np.cos(5 * Y), 0, 1, 0, 1, h=0.01
    )
    vols = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for eps in (0.12, 0.08, 0.05):
            r = g.flow(eps, [(0.5, 0.5, 0.2)])
            assert not np.any(r.A_inf & ~r.omega)
            vols.append(r.volume_A)
    assert vols[0] <= vols[1] + 1e-9 and vols[1] <= vols[2] + 1e-9
