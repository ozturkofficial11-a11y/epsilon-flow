"""Dar boğaz testi: genişliği w < 2ε olan koridor, uzunluk L = 0.5ε (atlar) / 1.5ε (atlamaz).

Koridorun iki yanındaki Ω₋ε parçaları arası uzaklık L + 2√(ε² − w²/4)'tür (ağız köşeleri
içbükey). w = 1.98ε için: L = 0.5ε → 0.782ε < ε (atlar); L = 1.5ε → 1.78ε ≥ ε (atlamaz).
Ω₋ε her iki durumda da KOPUKTUR: "bağlantılı bileşen" yaklaşımı L = 0.5ε'da yanlış cevap verir.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from epsilon_flow import umbra
from epsilon_flow.analytic import corridor_gap
from epsilon_flow.exact import ExactRegion
from epsilon_flow.functions import dumbbell, notch_profile
from epsilon_flow.grid import GridRegion

EPS = 0.1
W = 1.98 * EPS
SEED = [(0.5, 0.5)]
CASES = [(0.5 * EPS, True), (1.5 * EPS, False)]


@pytest.mark.parametrize(("length", "hops"), CASES)
def test_corridor_gap_formula(length: float, hops: bool) -> None:
    assert (corridor_gap(W, length, EPS) < EPS) is hops


@pytest.mark.parametrize(("length", "hops"), CASES)
def test_corridor_exact_engine(length: float, hops: bool) -> None:
    region = ExactRegion.from_polygon(dumbbell(W, length))
    r = region.flow(EPS, SEED)
    assert len(r.eroded_parts) == 2  # Ω₋ε kopuk
    assert (len(r.reached_parts) == 2) is hops
    expected_area = region.area if hops else None
    if hops:
        assert r.hops and r.hops[0].distance == pytest.approx(
            corridor_gap(W, length, EPS), rel=1e-4
        )
        assert r.area_A < expected_area  # type: ignore[operator]
    else:
        assert not r.hops


@pytest.mark.parametrize("graph", ["kdtree", "hash"])
@pytest.mark.parametrize(("length", "hops"), CASES)
def test_corridor_grid_engine(length: float, hops: bool, graph: str) -> None:
    g = GridRegion.from_polygon(dumbbell(W, length), dx=EPS / 80)
    r = g.flow(EPS, SEED, graph=graph)  # type: ignore[arg-type]
    assert r.n_components == 2
    assert (len(r.reached_labels) == 2) is hops
    if hops:
        # Ω₋ε'nin ağızdaki uçları çok sivridir (w ≈ 2ε): uç pikselleri kaybolur, ızgara boşluğu
        # kesin değerden büyük ölçer ama kararı değiştirmez. Alt sınır kesin değerdir.
        exact_gap = corridor_gap(W, length, EPS)
        assert exact_gap - 2 * g.spec.h <= r.edges[0][2] <= exact_gap + 0.15 * EPS


@pytest.mark.parametrize(("length", "hops"), CASES)
def test_corridor_subgraph_notch(length: float, hops: bool) -> None:
    """Grafik altı karşılığı: tabandan w yükseklikte üst çentik; boşluk L + 2√(ε² − (w−ε)²)."""
    xs, ys = notch_profile(W, length)
    info = umbra.reach(xs, ys, EPS, [(0.4, 0.5)])
    assert info.n_components == 2
    assert info.gaps[0] == pytest.approx(corridor_gap(W, length, EPS, floor=True), rel=1e-6)
    assert bool(info.reached.all()) is hops


def test_seedless_component_never_filled_grid() -> None:
    """İki ayrık Ω bileşeni, çekirdek yalnızca solda: sağ hiçbir ε için dolmaz (ızgara)."""
    from shapely.geometry import box

    omega = box(0, 0, 1, 1).union(box(1.002, 0, 2.002, 1))
    g = GridRegion.from_polygon(omega, dx=0.002)
    right = np.zeros_like(g.mask)
    xc, _ = g.spec.centers()
    right[:, xc > 1.001] = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for eps in np.geomspace(0.01, 0.49, 15):
            r = g.flow(eps, SEED)
            assert not np.any(r.A_inf & right)
