"""Örnek 9: dikdörtgende 2ε ≤ min(w, h) ve S ∩ Ω₋ε ≠ ∅ ise hata tam olarak (4 − π)ε²."""

from __future__ import annotations

import math

import pytest
from shapely.geometry import box

from epsilon_flow.analytic import example9_error
from epsilon_flow.core import BorderlineWarning, DegeneracyWarning
from epsilon_flow.exact import ExactRegion

CASES = [
    (3.0, 1.0, 0.01),
    (3.0, 1.0, 0.1),
    (3.0, 1.0, 0.3),
    (1.0, 1.0, 0.25),
    (2.0, 0.5, 0.2),
    (0.7, 5.0, 0.3),
]


@pytest.mark.parametrize(("w", "h", "eps"), CASES)
def test_rectangle_error_pl_engine(w: float, h: float, eps: float) -> None:
    r = ExactRegion.from_piecewise_linear([0.0, w], [h, h]).flow(eps, [(w / 2, h / 2)])
    assert r.graph_agrees is True
    assert r.error == pytest.approx(example9_error(eps), rel=1e-8)


@pytest.mark.parametrize(("w", "h", "eps"), CASES)
def test_rectangle_error_polygon_engine(w: float, h: float, eps: float) -> None:
    r = ExactRegion.from_polygon(box(0.0, 0.0, w, h)).flow(eps, [(w / 2, h / 2)])
    assert r.error == pytest.approx(example9_error(eps), rel=1e-8)


@pytest.mark.parametrize(("w", "h"), [(3.0, 1.0), (1.0, 1.0), (1.0, 4.0)])
def test_rectangle_equality_case_closed_erosion(w: float, h: float) -> None:
    """2ε = min(w, h): Ω₋ε bir doğru parçası/noktadır (kapalı küme) ama A pozitif alanlıdır.

    Tanım 1'de B(p, ε) açık disk olduğundan Ω₋ε kapalıdır; formül eşitlikte de geçerlidir.
    """
    eps = 0.5 * min(w, h)
    with pytest.warns(BorderlineWarning):  # merkez çekirdeğin derinliği tam ε
        r = ExactRegion.from_piecewise_linear([0.0, w], [h, h]).flow(eps, [(w / 2, h / 2)])
    assert r.error == pytest.approx((4.0 - math.pi) * eps**2, rel=1e-8)


@pytest.mark.filterwarnings("ignore::epsilon_flow.core.BorderlineWarning")
@pytest.mark.parametrize(("w", "h"), [(3.0, 1.0), (1.0, 1.0), (1.0, 4.0)])
def test_polygon_engine_recovers_degenerate_erosion(w: float, h: float) -> None:
    """Saf Shapely yolu: GEOS alt-boyutlu Ω₋ε'yi atar; motor bunu bildirir VE kurtarır."""
    eps = 0.5 * min(w, h)
    with pytest.warns(DegeneracyWarning):
        r = ExactRegion.from_polygon(box(0.0, 0.0, w, h)).flow(eps, [(w / 2, h / 2)])
    assert r.error == pytest.approx(example9_error(eps), rel=1e-6)


def test_seed_outside_erosion_reaches_nothing() -> None:
    """C₀ = S ∩ Ω₋ε: Ω₋ε dışındaki çekirdek hiçbir şey başlatmaz (izdüşüm yapılmaz)."""
    r = ExactRegion.from_piecewise_linear([0.0, 3.0], [1.0, 1.0]).flow(0.2, [(1.5, 0.1)])
    assert not r.seed_active[0]
    assert r.reached_parts == frozenset()
    assert r.area_A == 0.0
    assert r.error == pytest.approx(3.0)
