"""Soru 3: karşı-örnek avcısı. ε₁ < ε₂ iken μ(A^{ε₁}) < μ(A^{ε₂}) olan geometri/çekirdek var mı?

Teorem B (docs §4) bunun imkânsız olduğunu kanıtlar; avcı bunu bağımsız olarak sınar ve:
* rastgele PL profiller (tabana inen çukurlar, çoklu çekirdek),
* rastgele çokgenler (ince köprülü odalar, odalar zinciri, sivri yıldızlar, delikli kutular),
* `scipy.optimize.differential_evolution` ile ihlali maksimize eden geometri araması
üzerinde ≥ 1000 senaryo çalıştırır. Aday ihlaller Richardson (k = 512) ile yeniden doğrulanır;
gerçek ihlal bulunursa geometri JSON + SVG olarak `reports/counterexamples/`'a yazılır.
Ayrıca ızgara motorunun aynı senaryolarda ürettiği **sahte** ihlaller sayılır.
"""

from __future__ import annotations

import json
import time
import warnings
from typing import Any

import numpy as np
import shapely
from common import REPORTS, dump, md_table
from scipy.optimize import differential_evolution
from shapely.geometry import Point, Polygon, box
from shapely.ops import unary_union

from epsilon_flow.exact import ExactRegion
from epsilon_flow.grid import GridRegion

QS = 64  # tarama çözünürlüğü; adaylar 512 + Richardson ile doğrulanır
OUT_CE = REPORTS / "counterexamples"
OUT_NB = REPORTS / "near_boundary"


# --------------------------------------------------------------------------- senaryo üreteçleri
def random_pl(rng: np.random.Generator) -> dict[str, Any]:
    n = int(rng.integers(8, 17))
    xs = np.sort(rng.uniform(0, 6, n))
    xs[0], xs[-1] = 0.0, 6.0
    xs = np.unique(xs)
    ys = rng.uniform(0.3, 1.2, xs.size)
    k = int(rng.integers(1, 4))
    dips = rng.choice(np.arange(1, xs.size - 1), size=min(k, xs.size - 2), replace=False)
    ys[dips] = rng.uniform(0.005, 0.15, dips.size)
    return {"kind": "pl", "xs": xs.tolist(), "ys": ys.tolist()}


def random_polygon(rng: np.random.Generator) -> dict[str, Any]:
    t = int(rng.integers(0, 4))
    if t == 0:  # ince köprülü iki oda (köprü kaydırılmış olabilir)
        w = rng.uniform(0.02, 0.4)
        L = rng.uniform(0.0, 0.5)
        yc = rng.uniform(0.25, 0.75)
        g = unary_union(
            [
                box(0, 0, 1, 1),
                box(1 + L, 0, 2 + L, rng.uniform(0.5, 1.5)),
                box(1 - 1e-9, yc - w / 2, 1 + L + 1e-9, yc + w / 2),
            ]
        )
    elif t == 1:  # oda zinciri
        rooms, x = [], 0.0
        for _ in range(int(rng.integers(3, 6))):
            s = rng.uniform(0.4, 1.0)
            rooms.append(box(x, 0, x + s, s))
            w = rng.uniform(0.03, 0.3)
            L = rng.uniform(0.0, 0.3)
            rooms.append(
                box(x + s - 1e-9, 0.2 * s - w / 2 + 0.2, x + s + L + 1e-9, 0.2 * s + w / 2 + 0.2)
            )
            x += s + L
        g = unary_union(rooms)
    elif t == 2:  # sivri yıldız
        m = int(rng.integers(6, 18))
        th = np.sort(rng.uniform(0, 2 * np.pi, m))
        r = rng.uniform(0.3, 1.5, m)
        g = Polygon(np.column_stack([r * np.cos(th), r * np.sin(th)])).buffer(0)
    else:  # delikli kutu: deliklerle kutu kenarı arasında ince köprüler
        g = box(0, 0, 3, 2)
        for _ in range(int(rng.integers(1, 4))):
            cx, cy = rng.uniform(0.3, 2.7), rng.uniform(0.3, 1.7)
            g = g.difference(Point(cx, cy).buffer(rng.uniform(0.1, 0.6)))
    if not isinstance(g, Polygon):  # en büyük bileşeni al
        g = max(getattr(g, "geoms", [g]), key=lambda p: p.area)
    return {"kind": "polygon", "wkt": g.wkt}


def build(sc: dict[str, Any]) -> ExactRegion:
    if sc["kind"] == "pl":
        return ExactRegion.from_piecewise_linear(sc["xs"], sc["ys"])
    return ExactRegion.from_polygon(shapely.from_wkt(sc["wkt"]))


def random_seeds(
    region: ExactRegion, rng: np.random.Generator, k: int
) -> list[tuple[float, float]]:
    minx, miny, maxx, maxy = region.omega.bounds
    pts: list[tuple[float, float]] = []
    while len(pts) < k:
        p = (float(rng.uniform(minx, maxx)), float(rng.uniform(miny, maxy)))
        if region.omega.contains(Point(p)):
            pts.append(p)
    return pts


# --------------------------------------------------------------------------- ihlal ölçümü
def areas(region: ExactRegion, eps: np.ndarray, seeds: list[tuple[float, float]]) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.array(
            [region.flow(float(e), seeds, quad_segs=QS, richardson=False).area_A for e in eps]
        )


def verify(region: ExactRegion, e_small: float, e_big: float, seeds: Any) -> tuple[float, float]:
    """(ihlal = μ(A^{büyük}) − μ(A^{küçük}), belirsizlik) yüksek hassasiyetle."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = region.flow(e_small, seeds, quad_segs=512)
        b = region.flow(e_big, seeds, quad_segs=512)
    return b.area_A - a.area_A, a.area_A_uncertainty + b.area_A_uncertainty


def save_case(
    folder: Any, name: str, sc: dict[str, Any], seeds: Any, eps_pair: Any, info: dict[str, Any]
) -> None:
    import matplotlib.pyplot as plt

    from epsilon_flow.viz import plot_exact

    folder.mkdir(parents=True, exist_ok=True)
    region = build(sc)
    payload = {**sc, "seeds": seeds, "eps_pair": list(eps_pair), **info}
    (folder / f"{name}.json").write_text(json.dumps(payload, indent=2, default=float))
    fig, axes = plt.subplots(1, 2, figsize=(9, 3))
    for ax, e in zip(axes, eps_pair, strict=True):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = region.flow(float(e), seeds, quad_segs=128, richardson=False)
        plot_exact(r, ax, title=f"ε = {e:.5g},  μ(A) = {r.area_A:.6g}")
    fig.tight_layout()
    fig.savefig(folder / f"{name}.svg")
    plt.close(fig)


# --------------------------------------------------------------------------- DE araması
def de_objective(p: np.ndarray) -> float:
    """p = (w, L, oda2 yüksekliği, köprü konumu, çekirdek x, ε₂, ε₁/ε₂). −ihlal/μ(Ω) döndür."""
    w, L, h2, yc, sx, e2, ratio = p
    g = unary_union(
        [
            box(0, 0, 1, 1),
            box(1 + L, 0, 2 + L, h2),
            box(1 - 1e-9, yc - w / 2, 1 + L + 1e-9, yc + w / 2),
        ]
    )
    if not isinstance(g, Polygon):
        return 0.0
    region = ExactRegion.from_polygon(g)
    e1 = e2 * ratio
    try:
        a1, a2 = areas(region, np.array([e1, e2]), [(sx, 0.5)])
    except ValueError:
        return 0.0
    return -(a2 - a1) / region.area


def run(n_pl: int = 500, n_poly: int = 500, seed: int = 2026) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    t0 = time.time()
    worst: list[dict[str, Any]] = []
    jumps: list[dict[str, Any]] = []
    confirmed: list[dict[str, Any]] = []
    closest: list[dict[str, Any]] = []
    n_pairs = 0
    scenarios = [random_pl(rng) for _ in range(n_pl)] + [random_polygon(rng) for _ in range(n_poly)]
    for idx, sc in enumerate(scenarios):
        region = build(sc)
        seeds = random_seeds(region, rng, int(rng.integers(1, 4)))
        eps = np.sort(np.exp(rng.uniform(np.log(0.004), np.log(0.35), 8)))[::-1]
        A = areas(region, eps, seeds)
        mu = region.area
        diff = (A[:-1] - A[1:]) / mu  # >0 ⇒ ihlal (büyük ε daha çok alan)
        n_pairs += diff.size
        k = int(np.argmax(diff))
        nontriv = (A[1:] > 0) & (A[:-1] > 0)
        if nontriv.any():
            kn = int(np.flatnonzero(nontriv)[np.argmax(diff[nontriv])])
            closest.append(
                {
                    "idx": idx,
                    "kind": sc["kind"],
                    "margin": float(diff[kn]),
                    "eps_big": float(eps[kn]),
                    "eps_small": float(eps[kn + 1]),
                }
            )
        worst.append(
            {
                "idx": idx,
                "kind": sc["kind"],
                "violation": float(diff[k]),
                "eps_big": float(eps[k]),
                "eps_small": float(eps[k + 1]),
            }
        )
        j = int(np.argmin(diff))
        jumps.append(
            {
                "idx": idx,
                "kind": sc["kind"],
                "jump": float(-diff[j]),
                "eps_big": float(eps[j]),
                "eps_small": float(eps[j + 1]),
                "seeds": seeds,
            }
        )
        tol = 1e-3 * eps[k] ** 2 / mu + 1e-9
        if diff[k] > tol:  # aday → doğrula
            v, unc = verify(region, float(eps[k + 1]), float(eps[k]), seeds)
            if v > 3 * unc + 1e-9 * mu:
                confirmed.append({"idx": idx, "violation": v, "uncertainty": unc})
                save_case(
                    OUT_CE,
                    f"ce_{idx}",
                    sc,
                    seeds,
                    (eps[k + 1], eps[k]),
                    {"violation": v, "uncertainty": unc},
                )
    t_random = time.time() - t0

    # Diferansiyel evrim: ihlali maksimize et
    bounds = [
        (0.01, 0.5),
        (0.0, 0.6),
        (0.3, 1.5),
        (0.2, 0.8),
        (0.2, 0.8),
        (0.01, 0.3),
        (0.5, 0.999),
    ]
    de_best = []
    n_de = 0
    for s in range(3):
        res = differential_evolution(
            de_objective, bounds, seed=s, maxiter=12, popsize=10, tol=1e-12, polish=False
        )
        n_de += int(res.nfev)
        de_best.append({"seed": s, "max_violation": float(-res.fun), "x": res.x.tolist()})

    # Izgara motoru: aynı türden PL senaryolarında sahte ihlaller
    grid_rows = []
    for sc in [s for s in scenarios if s["kind"] == "pl"][:60]:
        region = build(sc)
        seeds = random_seeds(region, rng, 1)
        eps = np.geomspace(0.3, 0.03, 10)
        g = GridRegion.from_piecewise_linear(sc["xs"], sc["ys"], dx=0.004)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ga = np.array([g.flow(float(e), seeds).area_A for e in eps])
        except ValueError:
            continue
        gd = (ga[:-1] - ga[1:]) / region.area
        perim = region.omega.length
        grid_rows.append(
            {
                "max_violation": float(gd.max()),
                "in_h_perimeter_units": float(gd.max() * region.area / (0.004 * perim)),
            }
        )

    worst.sort(key=lambda d: -d["violation"])
    closest.sort(key=lambda d: -d["margin"])
    jumps.sort(key=lambda d: -d["jump"])
    OUT_NB.mkdir(parents=True, exist_ok=True)
    for r, d in enumerate(jumps[:5]):
        save_case(
            OUT_NB,
            f"jump_{r + 1}",
            scenarios[d["idx"]],
            d["seeds"],
            (d["eps_small"], d["eps_big"]),
            {"jump_fraction": d["jump"]},
        )

    gv = np.array([r["max_violation"] for r in grid_rows])
    summary = {
        "n_scenarios": len(scenarios),
        "n_eps_pairs": n_pairs,
        "n_de_evaluations": n_de,
        "confirmed_violations": confirmed,
        "max_screen_violation": worst[0],
        "closest_nontrivial": closest[:10],
        "de_best": de_best,
        "largest_jumps": [{k: v for k, v in d.items() if k != "seeds"} for d in jumps[:10]],
        "grid_spurious": {
            "n": len(grid_rows),
            "n_with_violation": int((gv > 0).sum()),
            "max_violation_fraction": float(gv.max()) if gv.size else 0.0,
            "max_in_h_perimeter_units": max(
                (r["in_h_perimeter_units"] for r in grid_rows), default=0.0
            ),
        },
        "runtime_s": t_random,
    }
    data = dump("q3_monotonicity_hunter.json", summary)
    table = md_table(
        ["ölçüt", "değer"],
        [
            ["senaryo (PL + çokgen)", f"{n_pl} + {n_poly} = {len(scenarios)}"],
            ["sınanan (ε₁ < ε₂) çifti", n_pairs],
            ["DE değerlendirmesi", n_de],
            ["doğrulanmış ihlal", len(confirmed)],
            ["taramadaki en büyük (μ(A^{ε₂}) − μ(A^{ε₁}))/μ(Ω)", worst[0]["violation"]],
            [
                "μ(A) > 0 olan çiftlerde ihlale en yakın fark (≤ 0 beklenir)",
                closest[0]["margin"] if closest else float("nan"),
            ],
            ["DE'nin bulduğu en büyük ihlal", max(d["max_violation"] for d in de_best)],
            ["en büyük sıçrama μ-oranı (sınır durumu)", jumps[0]["jump"]],
            ["ızgara: sahte ihlalli senaryo", f"{int((gv > 0).sum())} / {len(grid_rows)}"],
            [
                "ızgara: en büyük sahte ihlal (h·çevre birimi)",
                summary["grid_spurious"]["max_in_h_perimeter_units"],
            ],
        ],
    )
    return {"table": table, "data": data, "summary": summary}


if __name__ == "__main__":
    out = run()
    print(out["table"])
