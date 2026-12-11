"""Soru 2, §5.3: D = 1 olan kule f = c − |x|^γ için E(ε) ≥ (2γ/(1+γ))(ε^γ − ε)^{1+1/γ} ≍ ε^{1+γ}.

Hata hızı kutu boyutuyla belirlenmez (PL f'de de D = 1 ama E ≍ ε²).
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from epsilon_flow.exact import ExactRegion


def _spire(gamma: float) -> ExactRegion:
    t = np.linspace(0.0, 1.0, 1500) ** 2  # tepeye yakın yoğun kırılma noktaları
    xs = np.unique(np.concatenate([-t[::-1], t]))
    return ExactRegion.from_piecewise_linear(xs, 3.0 - np.abs(xs) ** gamma)


@pytest.mark.parametrize("gamma", [0.3, 0.5, 0.7])
def test_spire_error_lower_bound_and_rate(gamma: float) -> None:
    region = _spire(gamma)
    eps_values = np.geomspace(0.003, 0.03, 5)
    errors = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for eps in eps_values:
            r = region.flow(eps, [(0.5, 1.0)], quad_segs=32, richardson=False)
            bound = (2 * gamma / (1 + gamma)) * (eps**gamma - eps) ** (1 + 1 / gamma)
            assert r.error >= bound
            errors.append(r.error)
    slope = np.polyfit(np.log(eps_values), np.log(errors), 1)[0]
    assert slope == pytest.approx(1 + gamma, abs=0.1)
    assert slope < 1.9  # PL'nin ε² hızından belirgin biçimde yavaş
