"""Izgara motoru benchmark'ı: 256² → 4096², KD-Tree (SciPy) ↔ numba uzamsal hash.

Her boyutta aynı geometri (12 V-çukurlu Weierstrass profili: 13 Ω₋ε bileşeni, gerçek
ε-sıçramaları ve kesintiler) sabit fiziksel ε = 0.02 ile çözülür (ızgara incelir, ε/h büyür).
Ölçülenler:
* toplam `flow` süresi ve yalnızca ε-graf aşamasının süresi (en iyi 3 tekrar),
* tepe bellek (tracemalloc; NumPy ayırmaları dahil),
* iki yöntemin C_∞ ve A_∞ maskelerinin birebir aynı olduğu (regresyon).

Çıktı: reports/benchmarks.md, reports/figures/benchmark.png, reports/data/benchmark.json.
"""

from __future__ import annotations

import argparse
import json
import platform
import time
import tracemalloc
import warnings
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage

from epsilon_flow import _numba_kernels
from epsilon_flow.functions import weierstrass
from epsilon_flow.grid import GridRegion, component_graph
from epsilon_flow.viz import STYLE

ROOT = Path(__file__).resolve().parents[1]
EPS = 0.02  # sabit fiziksel ε: aynı problem, incelen ızgara (ε/h = 5 … 82)


N_DIPS = 12
COT = 1.0 / np.tan(np.radians(2.0))  # yarı açı 2° (≤ 60° ⇒ eşik (4 − 2√3)·g)


def profile_for(eps: float, n: int) -> Any:
    """Weierstrass zemin + 12 V-çukur. Çukur derinliği g: çoğu g = 1.93ε (Ω₋ε kopuk ama boşluk
    0.735ε < ε ⇒ ε-KENARI), her 6.'sı g = 1.6ε (boşluk 1.6ε ⇒ kenar YOK, zincir kesilir)."""
    # Çukur uçları piksel merkezlerine hizalı: aksi hâlde örnekleme sivri ucu ıskalar.
    centers = (np.floor((np.arange(N_DIPS) + 0.5) / N_DIPS * n) + 0.5) / n
    depth = np.where(np.arange(N_DIPS) % 6 == 5, 1.6 * eps, 1.93 * eps)

    def f(x: np.ndarray) -> np.ndarray:
        base = 0.55 + 0.08 * weierstrass(4 * x, 0.55, 3.0, 6)
        v = np.min(depth[None, :] + np.abs(x[..., None] - centers[None, :]) * COT, axis=-1)
        return np.minimum(base, v)

    return f


def build(n: int) -> GridRegion:
    return GridRegion.from_function(profile_for(EPS, n), 0.0, 1.0, dx=1.0 / n, ymax=1.0 - 1.5 / n)


def time_graph(g: GridRegion, eps: float, method: str) -> float:
    E = g.eroded(eps)
    labels, k = ndimage.label(E, structure=np.ones((3, 3), bool))
    best = np.inf
    for _ in range(3):
        t = time.perf_counter()
        component_graph(E, labels, k, g.spec, eps, method)  # type: ignore[arg-type]
        best = min(best, time.perf_counter() - t)
    return best


def measure(n: int, method: str) -> dict[str, Any]:
    g = build(n)
    eps = EPS
    seeds = [(0.004, 0.3)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        best = np.inf
        for _ in range(3 if n <= 2048 else 1):
            g._dist = None  # EDT önbelleğini boşalt: tam maliyeti ölç
            t = time.perf_counter()
            r = g.flow(eps, seeds, graph=method)  # type: ignore[arg-type]
            best = min(best, time.perf_counter() - t)
        g._dist = None
        tracemalloc.start()
        g.flow(eps, seeds, graph=method)  # type: ignore[arg-type]
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        graph_t = time_graph(g, eps, method)
    return {
        "n": n,
        "pixels": int(g.mask.size),
        "method": method,
        "flow_s": best,
        "graph_s": graph_t,
        "peak_mb": peak / 2**20,
        "components": r.n_components,
        "reached": len(r.reached_labels),
        "edges": len(r.edges),
        "C": r.C_inf,
        "A": r.A_inf,
    }


def main(sizes: list[int]) -> None:
    if not _numba_kernels.available():
        raise SystemExit("numba gerekli: pip install -e '.[fast]'")
    build(256).flow(EPS, [(0.004, 0.3)], graph="hash", warn=False)  # JIT ısındır
    rows = []
    for n in sizes:
        a = measure(n, "kdtree")
        b = measure(n, "hash")
        same = bool(np.array_equal(a["C"], b["C"]) and np.array_equal(a["A"], b["A"]))
        if not same:
            raise SystemExit(f"{n}²: KD-Tree ve hash sonuçları FARKLI")
        for d in (a, b):
            d.pop("C")
            d.pop("A")
            d["identical"] = same
            rows.append(d)
        print(
            f"{n:5d}² kdtree {a['flow_s']:.3f}s (graf {a['graph_s']:.3f}s) | "
            f"hash {b['flow_s']:.3f}s (graf {b['graph_s']:.3f}s) | "
            f"bileşen {a['components']} kenar {a['edges']} | aynı={same}"
        )

    data = ROOT / "reports" / "data" / "benchmark.json"
    data.parent.mkdir(parents=True, exist_ok=True)
    meta = {
        "machine": platform.machine(),
        "python": platform.python_version(),
        "processor": platform.processor(),
        "eps": EPS,
    }
    data.write_text(json.dumps({"meta": meta, "rows": rows}, indent=2))

    by = {m: [r for r in rows if r["method"] == m] for m in ("kdtree", "hash")}
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
        labels = {"kdtree": "SciPy KD-Tree", "hash": "numba uzamsal hash"}
        colors = {"kdtree": "#257de0", "hash": "#f47230"}
        for key, title, ax in (
            ("flow_s", "toplam flow süresi [s]", axes[0]),
            ("graph_s", "ε-graf aşaması [s]", axes[1]),
            ("peak_mb", "tepe bellek [MB]", axes[2]),
        ):
            for m, rs in by.items():
                ax.loglog(
                    [r["pixels"] for r in rs],
                    [r[key] for r in rs],
                    marker="o",
                    ms=4,
                    lw=2,
                    color=colors[m],
                    label=labels[m],
                )
            ax.set_title(title, loc="left")
            ax.set_xlabel("piksel sayısı")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            ax.grid(True, color="#ececec", lw=0.6)
        axes[0].legend(frameon=False, fontsize=7)
        fig.tight_layout()
        fig.savefig(ROOT / "reports" / "figures" / "benchmark.png")
        fig.savefig(ROOT / "reports" / "figures" / "benchmark.pdf")
        plt.close(fig)

    lines = [
        "# Izgara motoru benchmark'ı",
        "",
        f"Makine: {meta['machine']} / Python {meta['python']}; sabit ε = {EPS:g} (ε/h = 5 … 82); "
        "en iyi 3 tekrar "
        "(4096²'de tek). `python benchmarks/run_benchmarks.py` ile yeniden üretilir.",
        "",
        "| ızgara | yöntem | toplam [s] | ε-graf [s] | tepe bellek [MB] | Ω₋ε bileşeni | "
        "ε-kenarı | sonuç aynı |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append(
            f"| {r['n']}² | {labels[r['method']]} | {r['flow_s']:.3f} | {r['graph_s']:.4f} | "
            f"{r['peak_mb']:.0f} | {r['components']} | {r['edges']} | "
            f"{'✓' if r['identical'] else '✗'} |"
        )
    lines += ["", "![benchmark](figures/benchmark.png)", ""]
    speed = [a["graph_s"] / b["graph_s"] for a, b in zip(by["kdtree"], by["hash"], strict=True)]
    lines.append(
        f"ε-graf aşamasında hash hızlanması: {min(speed):.1f}×–{max(speed):.1f}×. Toplam süreyi "
        "EDT'ler (SciPy, C) belirler; iki yöntemin C_∞ ve A_∞ maskeleri her boyutta "
        "birebir aynıdır."
    )
    (ROOT / "reports" / "benchmarks.md").write_text("\n".join(lines) + "\n")
    print("reports/benchmarks.md yazıldı")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[256, 512, 1024, 2048, 4096])
    main(ap.parse_args().sizes)
