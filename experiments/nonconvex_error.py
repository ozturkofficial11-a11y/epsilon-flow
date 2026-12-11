"""Soru 1: konveks olmayan PL bölgelerde μ(Ω) − μ(A_∞^ε) hatası.

Her bölge için ε taranır ve kesin hata, iki tahminle karşılaştırılır:
  S⁺ = Σ_{β>0} g(β)   (yalnızca dışbükey köşeler; Önerme 8′)
  S  = Σ_all  g(β)    (formül tüm köşelere uygulanırsa; içbükeyde g(β) < 0)
İçbükey köşelerin sayısal katkısı R(ε) = E(ε) − ε²S⁺ olarak ayrıştırılır.
"""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np
from common import INK, INK_2, SERIES, dump, md_table, save, style, tidy
from shapely.geometry import Polygon

from epsilon_flow.analytic import (
    corner_loss,
    polygon_turning_angles,
    prop8_eps_max,
    prop8_sufficient_eps,
)
from epsilon_flow.exact import ExactRegion
from epsilon_flow.functions import l_shape, notch_profile, sawtooth_profile, t_shape


def _shapes() -> dict[str, tuple[ExactRegion, tuple[float, float]]]:
    rng = np.random.default_rng(7)
    xs = np.linspace(0, 4, 9)
    ys = rng.uniform(0.8, 1.6, 9)
    return {
        "L-şekli": (ExactRegion.from_polygon(l_shape(2.0, 1.0)), (0.5, 0.5)),
        "T-şekli": (ExactRegion.from_polygon(t_shape(3.0, 3.0, 1.0)), (1.5, 2.5)),
        "Testere (6 diş)": (
            ExactRegion.from_piecewise_linear(*sawtooth_profile(6, 0.3)),
            (2.0, 0.5),
        ),
        "Çentik": (ExactRegion.from_piecewise_linear(*notch_profile(0.5, 0.6)), (0.5, 0.5)),
        "Rastgele içbükey PL": (ExactRegion.from_piecewise_linear(xs, ys), (2.0, 0.4)),
    }


def run() -> dict[str, Any]:
    rows, curves = [], {}
    for name, (region, seed) in _shapes().items():
        omega = region.omega
        assert isinstance(omega, Polygon)
        beta = polygon_turning_angles(omega)
        s_plus = float(corner_loss(np.clip(beta, 0, None)).sum())
        s_all = float(corner_loss(beta).sum())
        e_suff = prop8_sufficient_eps(omega)
        e_edge = prop8_eps_max(omega)
        eps = np.geomspace(0.05 * e_suff, 6.0 * e_suff, 28)
        errs, uncs = [], []
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for e in eps:
                r = region.flow(float(e), [seed], quad_segs=512)
                errs.append(r.error)
                uncs.append(r.area_A_uncertainty)
        E = np.array(errs)
        dev = (E - eps**2 * s_plus) / (eps**2 * s_plus)
        ok = np.abs(dev) < 1e-6
        # ampirik ε₀: en küçük ε'dan başlayan kesintisiz "formül tutuyor" dizisinin sonu
        k = int(np.argmin(ok)) if not ok.all() else len(ok)
        e0 = float(eps[k - 1]) if k > 0 else float("nan")
        if 0 < k < len(eps):  # ikiye bölme ile keskinleştir
            lo, hi = float(eps[k - 1]), float(eps[k])

            def holds(
                e: float, region: ExactRegion = region, seed: Any = seed, s_plus: float = s_plus
            ) -> bool:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    r = region.flow(e, [seed], quad_segs=512)
                return abs(r.error - e * e * s_plus) < 1e-6 * e * e * s_plus

            for _ in range(30):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if holds(mid) else (lo, mid)
            e0 = lo
        below = eps <= e_suff
        rows.append(
            [
                name,
                int((beta > 1e-9).sum()),
                int((beta < -1e-9).sum()),
                s_plus,
                s_all,
                e_suff,
                e0,
                e0 / e_suff,
                float(np.max(np.abs(dev[below]))),
                float(np.max(np.abs((E - eps**2 * s_all)[below] / (eps**2 * s_plus)[below]))),
            ]
        )
        curves[name] = {
            "eps": eps.tolist(),
            "E": E.tolist(),
            "uncertainty": uncs,
            "S_plus": s_plus,
            "S_all": s_all,
            "eps_sufficient": e_suff,
            "eps_edge": e_edge,
        }

    with style():
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, len(curves), figsize=(3.0 * len(curves), 2.8), sharey=False)
        for ax, (name, c) in zip(axes, curves.items(), strict=True):
            x = np.array(c["eps"]) / c["eps_sufficient"]
            y = np.array(c["E"]) / np.array(c["eps"]) ** 2
            ax.plot(x, y, color=SERIES[0], lw=2, marker="o", ms=3, label="kesin E/ε²")
            ax.axhline(c["S_plus"], color=INK, lw=1.0, label="Σ g(β⁺) (dışbükey)")
            ax.axhline(c["S_all"], color=INK_2, lw=1.0, ls="--", label="Σ g(β) (tüm köşeler)")
            ax.axvline(1.0, color=SERIES[1], lw=1.0, ls=":", label="ε_yeterli")
            ax.set_xscale("log")
            top = 3.0 * c["S_plus"]
            ax.set_ylim(0, top)
            if y.max() > top:  # ε_yeterli ötesi: kol/boğaz kopar, hata ε²'ye göre patlar
                ax.annotate(
                    "↑ kopma (eksen dışı)",
                    (x[np.argmax(y)], top),
                    xytext=(0, -12),
                    textcoords="offset points",
                    ha="center",
                    fontsize=7,
                    color=INK_2,
                )
            ax.set_title(name, loc="left")
            ax.set_xlabel(r"$\varepsilon / \varepsilon_{\mathrm{yeterli}}$")
            tidy(ax)
        axes[0].set_ylabel(r"$(\mu(\Omega) - \mu(A_\infty^\varepsilon)) / \varepsilon^2$")
        axes[0].legend(frameon=False, fontsize=7, loc="upper left")
        fig.tight_layout()
        fig_path = save(fig, "q1_nonconvex_error.png")

    data_path = dump("q1_nonconvex_error.json", curves)
    table = md_table(
        [
            "Bölge",
            "dışbükey",
            "içbükey",
            "S⁺",
            "S (tümü)",
            "ε_yeterli",
            "ε₀ (ampirik)",
            "ε₀/ε_yeterli",
            "max |sapma| (ε ≤ ε_yeterli)",
            "naif formül sapması",
        ],
        rows,
    )
    return {"table": table, "figure": fig_path, "data": data_path, "rows": rows}


if __name__ == "__main__":
    out = run()
    print(out["table"])
