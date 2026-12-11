"""exact.py ↔ grid.py: çözünürlük arttıkça ızgara hatası kesin hataya yakınsar."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from shapely.geometry import box

from epsilon_flow.exact import ExactRegion
from epsilon_flow.functions import dumbbell, figure1_profile, l_shape
from epsilon_flow.grid import GridRegion

CASES = {
    "rectangle": (lambda: box(0, 0, 3, 1), 0.1037, (1.5, 0.5)),
    "L": (lambda: l_shape(), 0.1137, (0.5, 0.5)),
    "dumbbell": (lambda: dumbbell(0.198, 0.05), 0.1, (0.5, 0.5)),
}


@pytest.mark.parametrize("name", list(CASES))
def test_grid_converges_to_exact_polygon(name: str) -> None:
    make, eps, seed = CASES[name]
    exact = ExactRegion.from_polygon(make()).flow(eps, [seed])
    errs = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for ratio in (20, 40, 80, 160):
            g = GridRegion.from_polygon(make(), dx=eps / ratio)
            errs.append(abs(g.flow(eps, [seed]).error - exact.error) / exact.error)
    assert errs[-1] < 0.03
    assert errs[-1] < errs[0]
    assert np.polyfit(np.log([20, 40, 80, 160]), np.log(errs), 1)[0] < -0.4  # en az ~h^0.4


def test_grid_converges_to_exact_subgraph() -> None:
    xs, ys = figure1_profile()
    eps, seed = 0.0913, (0.8, 0.45)
    exact = ExactRegion.from_piecewise_linear(xs, ys).flow(eps, [seed])
    errs = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for ratio in (20, 40, 80, 160):
            g = GridRegion.from_piecewise_linear(xs, ys, dx=eps / ratio)
            errs.append(abs(g.flow(eps, [seed]).error - exact.error) / exact.error)
    assert errs[-1] < 0.03 and errs[-1] < errs[0]
