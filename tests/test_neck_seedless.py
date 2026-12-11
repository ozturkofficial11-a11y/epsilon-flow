"""Dar boğaz, ε-sıçraması ve çekirdeksiz bileşenler.

* Çekirdeksiz Ω-bileşenine hiçbir ε için ulaşılmaz (zincirin her adımı önceki diskin içinde).
* Aynı Ω-bileşeninde, kopuk Ω₋ε bileşenleri arasında boşluk < ε ise zincir atlar.
  V-boğazda bu, ε ∈ (g/2, ε*) penceresinde olur: Ω₋ε kopuktur ama C_∞ karşıya geçer.
  "Ω₋ε'nin çekirdekli bağlantılı bileşeni" uygulaması bu pencerede YANLIŞTIR.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from shapely.geometry import box

from epsilon_flow import umbra
from epsilon_flow.analytic import (
    vneck_disconnect_eps,
    vneck_gap,
    vneck_hop_eps,
    vneck_profile,
)
from epsilon_flow.exact import ExactRegion

G = 0.1


# ------------------------------------------------------------------ çekirdeksiz Ω-bileşenleri
def test_zero_of_f_splits_omega_and_blocks_chain() -> None:
    xs = [0.0, 1.0, 1.5, 2.0, 3.0]
    ys = [1.0, 1.0, 0.0, 1.0, 1.0]  # f(1.5) = 0 → iki Ω-bileşeni
    region = ExactRegion.from_piecewise_linear(xs, ys)
    assert len(region.components) == 2
    right = region.components[1]
    for eps in np.geomspace(0.005, 0.45, 30):
        r = region.flow(eps, [(0.5, 0.5)])
        assert r.graph_agrees is True
        assert r.reached_components <= {0}
        assert r.A_inf.intersection(right).area == 0.0
        info = r.reach_info
        assert info is not None
        # Farklı Ω-bileşenleri arasındaki J-boşluğu ≥ 2ε (hiçbir zaman < ε olamaz).
        crossing = (info.intervals[:-1, 1] < 1.5) & (info.intervals[1:, 0] > 1.5)
        assert np.all(info.gaps[crossing] >= 2 * eps - 1e-12)


def test_seed_in_each_component_reaches_both() -> None:
    xs = [0.0, 1.0, 1.5, 2.0, 3.0]
    ys = [1.0, 1.0, 0.0, 1.0, 1.0]
    r = ExactRegion.from_piecewise_linear(xs, ys).flow(0.1, [(0.5, 0.5), (2.5, 0.5)])
    assert r.reached_components == {0, 1}


@pytest.mark.parametrize("gap", [1e-6, 1e-3, 0.05])
def test_disjoint_polygons_never_connected(gap: float) -> None:
    omega = box(0, 0, 1, 1).union(box(1 + gap, 0, 2 + gap, 1))
    region = ExactRegion.from_polygon(omega)
    for eps in np.geomspace(0.01, 0.49, 20):
        r = region.flow(eps, [(0.5, 0.5)])
        assert r.reached_components == {0}
        assert all(h.distance >= 2 * eps - 1e-9 for h in r.hops) or not r.hops


# ------------------------------------------------------------------ V-boğaz sıçraması
@pytest.mark.parametrize("alpha_deg", [10.0, 30.0, 45.0, 60.0])
def test_vneck_gap_matches_closed_form(alpha_deg: float) -> None:
    alpha = math.radians(alpha_deg)
    xs, ys = vneck_profile(G, alpha, height=0.4, x0=2.5, length=5.0)
    for eps in np.linspace(0.051, 0.12, 25):
        iv = umbra.j_intervals(xs, ys, eps)
        assert len(iv) == 2
        assert iv[1, 0] - iv[0, 1] == pytest.approx(vneck_gap(G, alpha, eps), rel=1e-10)


@pytest.mark.parametrize("alpha_deg", [20.0, 45.0, 60.0, 75.0])
def test_vneck_hop_window(alpha_deg: float) -> None:
    alpha = math.radians(alpha_deg)
    xs, ys = vneck_profile(G, alpha, height=0.4, x0=2.5, length=5.0)
    region = ExactRegion.from_piecewise_linear(xs, ys)
    polygon_only = ExactRegion.from_polygon(region.omega)
    lo, hi = vneck_disconnect_eps(G), vneck_hop_eps(G, alpha)
    assert lo < hi
    seed = [(0.5, 0.2)]

    # (1) ε < g/2: Ω₋ε bağlantılı.
    r = region.flow(0.98 * lo, seed)
    assert len(r.eroded_parts) == 1 and len(r.reached_parts) == 1

    # (2) g/2 < ε < ε*: Ω₋ε KOPUK ama zincir boğazı atlar.
    for eps in np.linspace(lo, hi, 7)[1:-1]:
        r = region.flow(eps, seed)
        assert len(r.eroded_parts) == 2
        assert r.reached_parts == frozenset({0, 1}), eps
        assert r.graph_agrees is True
        rg = polygon_only.flow(eps, seed)  # bağımsız Shapely ε-grafı
        assert rg.reached_parts == frozenset({0, 1})

    # (3) ε > ε*: atlama yok; sağ taraf çekirdeksiz kalır.
    for eps in (1.01 * hi, 1.2 * hi):
        r = region.flow(eps, seed)
        assert len(r.eroded_parts) == 2
        assert len(r.reached_parts) == 1
        assert max(p.centroid.x for p in (r.eroded_parts[i] for i in r.reached_parts)) < 2.5


def test_vneck_jump_in_area() -> None:
    """ε, ε*'ın altına inince μ(A) sıçrar (yaklaşık sağ yarının alanı kadar)."""
    alpha = math.radians(30.0)
    xs, ys = vneck_profile(G, alpha)
    region = ExactRegion.from_piecewise_linear(xs, ys)
    hi = vneck_hop_eps(G, alpha)
    a_above = region.flow(hi * (1 + 1e-4), [(0.3, 0.5)]).area_A
    a_below = region.flow(hi * (1 - 1e-4), [(0.3, 0.5)]).area_A
    assert a_below - a_above > 0.4 * region.area
