"""Soru 2: pürüzlü grafiklerde E(ε) = μ(Ω) − μ(A_∞^ε)'nin ε → 0⁺ hızı.

* log E – log ε regresyon eğimi, kutu boyutu D ile 2 − D karşılaştırması.
* Üst sınır (kanıtlı, docs §5.2): E(ε) ≤ V_f(2ε) + 4ε², V_f = ∫ osc. Oran E/V_f raporlanır.
* Kontroller: kule (D = 1 ama eğim 1 + γ), düzgün f (eğim 2), yansıtılmış Weierstrass
  (b tek ⇒ tepe/vadi simetrisi ⇒ aynı E).
* Smith–Volterra–Cantor: limitlerin sırası değişmez değil (Örnek 7).

Motor: `umbra.sampled_flow` (Lemma A ile 1B'ye indirgenmiş, numba), 2¹⁷ örnek.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np
from common import INK, INK_2, SERIES, dump, md_table, save, style, tidy
from matplotlib.ticker import NullFormatter

from epsilon_flow import umbra
from epsilon_flow.exact import ExactRegion
from epsilon_flow.functions import (
    spire,
    svc_intervals,
    svc_region,
    takagi,
    weierstrass,
    weierstrass_dimension,
    weierstrass_terms_for,
)

N = 2**17 + 1
X = np.linspace(0.0, 2.0, N)
DX = float(X[1] - X[0])
EPS = np.geomspace(2.5e-3, 5e-2, 10)
WEIERSTRASS = [(0.5, 3), (0.6, 3), (0.7, 3), (0.45, 5), (0.6, 5)]


def _cases() -> list[tuple[str, Callable[[np.ndarray], np.ndarray], float, str]]:
    out: list[tuple[str, Callable[[np.ndarray], np.ndarray], float, str]] = []
    for a, b in WEIERSTRASS:
        n = weierstrass_terms_for(DX, b)
        c = 1.0 / (1.0 - a) + 0.3

        def f(x: np.ndarray, a: float = a, b: float = b, n: int = n, c: float = c) -> np.ndarray:
            return c + weierstrass(x, a, b, n)

        out.append((f"W(a={a}, b={b})", f, weierstrass_dimension(a, b), "weierstrass"))
    a, b = 0.6, 3
    n3 = weierstrass_terms_for(DX, b)
    c3 = 1.0 / (1.0 - a) + 0.3
    out.append(
        (
            "−W(a=0.6, b=3) (yansıma)",
            lambda x: c3 - weierstrass(x, a, b, n3),
            weierstrass_dimension(a, b),
            "reflected",
        )
    )
    out.append(("Takagi", lambda x: 0.5 + takagi(x / 2.0, 17), 1.0, "takagi"))
    out.append(("Kule γ=0.5", lambda x: spire(x - 1.0, 0.5, 3.0), 1.0, "spire"))
    out.append(("Düzgün 1 + 0.3 sin πx", lambda x: 1.0 + 0.3 * np.sin(math.pi * x), 1.0, "smooth"))
    return out


def _fit(eps: np.ndarray, vals: np.ndarray) -> tuple[float, float]:
    p, cov = np.polyfit(np.log(eps), np.log(vals), 1, cov=True)
    return float(p[0]), float(math.sqrt(cov[0, 0]))


def svc_table() -> tuple[str, dict[str, Any]]:
    """μ(A_n^ε) her bileşende bir çekirdekle: genişliği w ≥ 2ε olan dikdörtgen (4−π)ε² kaybeder,
    w < 2ε olan tamamen kaybolur. Kesin motorla n = 3'te doğrulanır."""
    eps_list = [0.001, 0.003, 0.01, 0.03]
    stages = list(range(0, 10))
    rows, data = [], {}
    for n in stages:
        widths = np.array([hi - lo for lo, hi in svc_intervals(n)])
        mk = float(widths.sum())
        vals = []
        for e in eps_list:
            keep = widths >= 2 * e
            vals.append(float(np.sum(widths[keep]) - keep.sum() * (4 - math.pi) * e * e))
        rows.append([n, len(widths), mk, *(v / mk for v in vals)])
        data[n] = {"mu_K": mk, "mu_A": dict(zip(map(str, eps_list), vals, strict=True))}
    # kesin motorla çapraz kontrol (n = 3)
    region = ExactRegion.from_polygon(svc_region(3))
    seeds = [(0.5 * (lo + hi), 0.5) for lo, hi in svc_intervals(3)]
    for e in (0.003, 0.01):
        r = region.flow(e, seeds, warn=False)
        assert abs(r.area_A - data[3]["mu_A"][str(e)]) < 1e-7, (r.area_A, data[3])
    table = md_table(
        ["aşama n", "bileşen", "μ(K_n)", *(f"μ(A)/μ(K_n), ε={e}" for e in eps_list)], rows
    )
    return table, data


def truncation_study() -> tuple[str, dict[str, Any]]:
    """Eğimin seri kesmesine duyarlılığı: aynı ε penceresi, artan terim sayısı / çözünürlük."""
    eps = np.geomspace(2.5e-3, 5e-2, 8)
    rows, data = [], {}
    for a, b in [(0.5, 3), (0.6, 3)]:
        for p, extra in [(14, 0), (16, 0), (16, 2), (18, 3)]:
            n = 2**p + 1
            x = np.linspace(0.0, 2.0, n)
            dx = float(x[1] - x[0])
            terms = weierstrass_terms_for(dx, b) + extra - (2 if p == 14 else 0)
            terms = max(terms, 6)
            fv = 1.0 / (1.0 - a) + 0.3 + weierstrass(x, a, b, terms)
            E = np.array([umbra.sampled_flow(x, fv, float(e)).error for e in eps])
            slope, se = _fit(eps, E)
            finest = 2.0 / b ** (terms - 1)
            rows.append(
                [
                    f"a={a}, b={b}",
                    f"2^{p}",
                    terms,
                    finest,
                    slope,
                    se,
                    2 - weierstrass_dimension(a, b),
                ]
            )
            data[f"{a},{b},{p},{terms}"] = {"eps": eps.tolist(), "E": E.tolist()}
    table = md_table(["W", "örnek", "terim", "en ince ölçek", "eğim", "±σ", "2 − D"], rows)
    return table, data


def run() -> dict[str, Any]:
    rows, curves = [], {}
    for name, f, dim, kind in _cases():
        fv = f(X)
        assert float(np.min(fv)) >= 2 * EPS[-1], name  # J_ε tek aralık: A = açma
        E, V = [], []
        for e in EPS:
            r = umbra.sampled_flow(X, fv, float(e))
            E.append(r.error)
            V.append(umbra.oscillation_integral(fv, DX, 2 * float(e)))
        E_arr, V_arr = np.array(E), np.array(V)
        sE, seE = _fit(EPS, E_arr)
        sV, _ = _fit(EPS, V_arr)
        ratio = E_arr / (V_arr + 4 * EPS**2)
        expected = {"spire": 1.5, "smooth": 2.0}.get(kind, 2.0 - dim)
        rows.append(
            [name, dim, 2 - dim, expected, sE, seE, sV, float(ratio.min()), float(ratio.max())]
        )
        curves[name] = {"eps": EPS.tolist(), "E": E, "V": V, "D": dim, "kind": kind}

    svc_md, svc_data = svc_table()
    trunc_md, trunc_data = truncation_study()

    with style():
        import matplotlib.pyplot as plt

        fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
        wcurves = [(k, c) for k, c in curves.items() if c["kind"] == "weierstrass"]
        for i, (name, c) in enumerate(wcurves):
            ax.loglog(
                c["eps"],
                c["E"],
                color=SERIES[i],
                lw=2,
                marker="o",
                ms=3,
                label=f"{name}, D={c['D']:.2f}",
            )
        ax.set_xlabel(r"$\varepsilon$")
        ax.set_ylabel(r"$E(\varepsilon) = \mu(\Omega) - \mu(A_\infty^\varepsilon)$")
        ax.set_title("Weierstrass ailesi", loc="left")
        ax.legend(frameon=False, fontsize=7)
        ax.set_xticks([3e-3, 1e-2, 3e-2], labels=["0.003", "0.01", "0.03"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        tidy(ax)

        lim = [0.2, 2.1]
        ax2.plot(lim, lim, color=INK_2, lw=1, ls="--")
        codes = {
            r[0]: c
            for r, c in zip(
                rows, ["W1", "W2", "W3", "W4", "W5", "−W2", "Takagi", "Kule", "Düzgün"], strict=True
            )
        }
        # kümelenen noktalar için elle yön: (dx, dy) nokta cinsinden
        offsets = {
            "W2": (-22, 4),
            "−W2": (-34, -3),
            "W4": (8, 2),
            "W3": (8, -2),
            "W5": (8, -8),
            "W1": (8, -3),
        }
        for r in rows:
            code = codes[r[0]]
            ax2.errorbar(
                r[3],
                r[4],
                yerr=2 * r[5],
                fmt="o",
                ms=6,
                color=SERIES[0],
                ecolor=SERIES[0],
                elinewidth=1,
                capsize=2,
            )
            ax2.annotate(
                code,
                (r[3], r[4]),
                xytext=offsets.get(code, (8, -3)),
                textcoords="offset points",
                fontsize=7,
                color=INK,
            )
        key = "\n".join(f"{c} = {n}" for n, c in codes.items() if c.lstrip("−").startswith("W"))
        ax2.text(0.03, 0.97, key, transform=ax2.transAxes, va="top", fontsize=6.5, color=INK_2)
        ax2.set_xlabel("beklenen eğim (2 − D; kule 1+γ; düzgün 2)")
        ax2.set_ylabel("ölçülen eğim  d log E / d log ε")
        ax2.set_xlim(*lim)
        ax2.set_ylim(*lim)
        ax2.set_title("Ölçülen ↔ beklenen eğim (±2σ)", loc="left")
        tidy(ax2)
        fig.tight_layout()
        fig_path = save(fig, "q2_fractal_scaling.png")

        fig, ax = plt.subplots(figsize=(5, 3))
        ramp = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]  # sıralı (ε büyüdükçe koyu)
        stages = sorted(svc_data)
        for i, e in enumerate(["0.001", "0.003", "0.01", "0.03"]):
            ax.plot(
                stages,
                [svc_data[n]["mu_A"][e] for n in stages],
                color=ramp[i],
                lw=2,
                marker="o",
                ms=4,
                label=f"ε = {e}",
            )
        ax.plot(
            stages,
            [svc_data[n]["mu_K"] for n in stages],
            color=INK,
            lw=1,
            ls="--",
            label=r"$\mu(K_n)$ (→ 1/2)",
        )
        ax.set_xlabel("SVC aşaması n")
        ax.set_ylabel(r"$\mu(A_\infty^\varepsilon)$")
        ax.set_title("Limitlerin sırası: n → ∞ önce ise μ(A) → 0", loc="left")
        ax.legend(frameon=False, fontsize=7)
        tidy(ax)
        fig.tight_layout()
        svc_fig = save(fig, "q2_svc_limits.png")

    data_path = dump(
        "q2_fractal_scaling.json", {"curves": curves, "svc": svc_data, "truncation": trunc_data}
    )
    table = md_table(
        ["fonksiyon", "D", "2 − D", "beklenen", "eğim", "±σ", "V_f eğimi", "min E/V", "max E/V"],
        rows,
    )
    return {
        "table": table,
        "svc_table": svc_md,
        "truncation_table": trunc_md,
        "figure": fig_path,
        "svc_figure": svc_fig,
        "data": data_path,
        "rows": rows,
        "ink": INK,
    }


if __name__ == "__main__":
    out = run()
    print(out["table"])
    print()
    print(out["svc_table"])
    print()
    print(out["truncation_table"])
