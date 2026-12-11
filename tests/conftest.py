from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pytest
from shapely.geometry import MultiPoint, Polygon

from epsilon_flow.analytic import prop8_eps_max


def random_convex_polygon(rng: np.random.Generator, n: int) -> Polygon:
    """Çember üzerinde gürültülü rastgele noktaların konveks zarfı; dejenere olanlar reddedilir."""
    while True:
        theta = np.sort(rng.uniform(0, 2 * np.pi, n))
        r = rng.uniform(0.7, 1.3, n)
        pts = np.column_stack([r * np.cos(theta), r * np.sin(theta)]) * rng.uniform(0.5, 3.0)
        hull = MultiPoint(pts).convex_hull
        if (
            isinstance(hull, Polygon)
            and len(hull.exterior.coords) >= 4
            and prop8_eps_max(hull) > 1e-2
        ):
            return hull


def random_concave_pl(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray]:
    """İçbükey parçalı doğrusal f ≥ 0.2 (grafik altı konveks çokgen)."""
    xs = np.concatenate([[0.0], np.sort(rng.uniform(0.0, 4.0, n - 2)), [4.0]])
    xs = np.unique(xs)
    slopes = np.sort(rng.uniform(-1.0, 1.0, len(xs) - 1))[::-1]
    ys = np.concatenate([[0.0], np.cumsum(slopes * np.diff(xs))])
    ys += 0.6 - ys.min()
    return xs, ys


def random_nonconvex_pl(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Hem içbükey hem dışbükey kırılmaları olan, tabandan uzak PL f."""
    xs = np.linspace(0.0, 4.0, n) + np.concatenate([[0.0], rng.uniform(-0.1, 0.1, n - 2), [0.0]])
    ys = rng.uniform(0.8, 1.6, n)
    return xs, ys


@pytest.fixture
def rng() -> np.random.Generator:
    return np.random.default_rng(20261207)
