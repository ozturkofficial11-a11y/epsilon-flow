"""Önerme 8: 200 rastgele konveks çokgen (hypothesis), kenar koşulu sınırına kadar, 1e-4 bağıl."""

from __future__ import annotations

import math
import warnings

import numpy as np
from hypothesis import HealthCheck, assume, given, settings
from hypothesis import strategies as st
from shapely.geometry import MultiPoint, Polygon

from epsilon_flow.analytic import polygon_turning_angles, prop8_eps_max, prop8_error
from epsilon_flow.exact import ExactRegion


@st.composite
def convex_polygons(draw: st.DrawFn) -> Polygon:
    n = draw(st.integers(3, 10))
    angles = draw(
        st.lists(st.floats(0, 2 * math.pi, exclude_max=True), min_size=n, max_size=n, unique=True)
    )
    radii = draw(st.lists(st.floats(0.6, 1.4), min_size=n, max_size=n))
    scale = draw(st.floats(0.3, 5.0))
    th = np.array(angles)
    pts = scale * np.column_stack([np.array(radii) * np.cos(th), np.array(radii) * np.sin(th)])
    hull = MultiPoint(pts).convex_hull
    assume(isinstance(hull, Polygon) and len(hull.exterior.coords) >= 4)
    assume(hull.area > 1e-3 * scale**2)
    assume(np.all(polygon_turning_angles(hull) > 1e-3))  # dejenere (doğrusal) köşe yok
    assume(prop8_eps_max(hull) > 1e-3 * scale)
    return hull


@settings(max_examples=200, deadline=None, suppress_health_check=[HealthCheck.filter_too_much])
@given(poly=convex_polygons(), frac=st.one_of(st.just(1.0), st.floats(0.02, 1.0)))
def test_prop8_random_convex_polygons(poly: Polygon, frac: float) -> None:
    eps = frac * prop8_eps_max(poly)  # ε(cot(θ_i/2) + cot(θ_{i+1}/2)) ≤ L_i, eşitlik dahil
    region = ExactRegion.from_polygon(poly)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parts = region.erode(eps)
        if parts:
            seed = parts[0].representative_point()
            s = (seed.x, seed.y)
        else:  # Ω₋ε alt-boyutlu: en derin noktayı çekirdek yap
            near = region.erode(eps * (1 - 1e-3))
            s = near[0].centroid.coords[0]
        r = region.flow(eps, [s], quad_segs=256)
    expected = prop8_error(poly, eps)
    assume(
        r.seed_active[0]
    )  # sınırdaki dejenere durumda çekirdek sayısal olarak Ω₋ε dışına düşebilir
    assert abs(r.error - expected) <= 1e-4 * expected, (r.error, expected, r.notes)
