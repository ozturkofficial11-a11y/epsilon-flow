"""Makale varlıkları: deney çıktılarından LaTeX tabloları ve vektörel (PDF) şekiller.

Kullanım (önce `python experiments/run_all.py` ve `python benchmarks/run_benchmarks.py`):

    python paper/build_assets.py

Üretilenler: paper/tables/*.tex (booktabs), paper/figures/*.pdf.
"""

from __future__ import annotations

import json
import math
import re
import warnings
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from epsilon_flow import viz
from epsilon_flow.analytic import box3d_error, vneck_disconnect_eps, vneck_hop_eps, vneck_profile
from epsilon_flow.exact import ExactRegion
from epsilon_flow.functions import figure1_profile
from epsilon_flow.grid3d import GridRegion3D

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
TABLES = PAPER / "tables"
FIGS = PAPER / "figures"
REPORTS = ROOT / "reports"

UNICODE = {
    "ε": r"$\varepsilon$",
    "μ": r"$\mu$",
    "Ω": r"$\Omega$",
    "γ": r"$\gamma$",
    "σ": r"$\sigma$",
    "β": r"$\beta$",
    "ρ": r"$\rho$",
    "−": "$-$",
    "≤": r"$\le$",
    "≥": r"$\ge$",
    "≈": r"$\approx$",
    "₀": r"$_0$",
    "⁺": r"$^{+}$",
    "²": r"$^2$",
    "×": r"$\times$",
    "∞": r"$\infty$",
    "₋": "$-$",
    "∫": r"$\int$",
    "✓": r"\checkmark",
    "✗": r"$\times$",
    "…": r"\ldots",
    "π": r"$\pi$",
}


SCI = re.compile(r"^(-?\d+(?:\.\d+)?)e([+-]?)0*(\d+)$")


def tex(cell: str) -> str:
    """Markdown hücresini pdflatex-güvenli LaTeX'e çevir (bilimsel gösterim → m × 10^e)."""
    s = cell.strip()
    m = SCI.match(s)
    if m:
        exp = ("-" if m.group(2) == "-" else "") + m.group(3)
        return rf"${m.group(1)}\times10^{{{exp}}}$"
    for ch in "&%#_":
        s = s.replace(ch, "\\" + ch)
    s = re.sub(r"\^(\d+)", r"$^{\1}$", s)
    for k, v in UNICODE.items():
        s = s.replace(k, v)
    s = s.replace("·", r"$\cdot$").replace(" < ", " $<$ ").replace(" > ", " $>$ ")
    return s.replace("$$", "")


def md_tables(text: str) -> list[list[list[str]]]:
    """Markdown içindeki tüm boru tablolarını (başlık + satırlar) döndür."""
    tables, cur = [], []
    for line in text.splitlines():
        if line.startswith("|"):
            if re.match(r"^\|(\s*-+\s*\|)+\s*$", line) or re.match(r"^\|(-+\|)+$", line):
                continue
            cur.append([c for c in line.strip().strip("|").split("|")])
        elif cur:
            tables.append(cur)
            cur = []
    if cur:
        tables.append(cur)
    return tables


EN_LABELS = {
    "L-şekli": "L-shape",
    "T-şekli": "T-shape",
    "Testere (6 diş)": "Sawtooth (6 teeth)",
    "Çentik": "Notch",
    "Rastgele içbükey PL": "Random concave PL",
    "(yansıma)": "(reflected)",
    "Kule": "Spire",
    "Düzgün": "Smooth",
    "numba uzamsal hash": "numba spatial hash",
}
SUBSCRIPTS = {"₁": r"$_1$", "₂": r"$_2$"}


def translate(cell: str) -> str:
    out = cell.strip()
    for k in sorted(EN_LABELS, key=len, reverse=True):
        out = out.replace(k, EN_LABELS[k])
    return out


def write_table(
    name: str, header_tr: list[str], header_en: list[str], rows: list[list[str]], align: str
) -> None:
    for lang, header in (("tr", header_tr), ("en", header_en)):
        body = [
            [
                translate(c)
                if (lang == "en" and i == 0) or (lang == "en" and c.strip() in EN_LABELS)
                else c
                for i, c in enumerate(r)
            ]
            for r in rows
        ]
        lines = [
            r"\begin{tabular}{" + align + "}",
            r"\toprule",
            " & ".join(header) + r" \\",
            r"\midrule",
        ]
        for r in body:
            cells = [tex(c) for c in r]
            for k, v in SUBSCRIPTS.items():
                cells = [c.replace(k, v) for c in cells]
            lines.append(" & ".join(cells) + r" \\")
        lines += [r"\bottomrule", r"\end{tabular}", ""]
        (TABLES / f"{name}_{lang}.tex").write_text("\n".join(lines))


def tables_from_reports() -> None:
    summary = md_tables((REPORTS / "experiments_summary.md").read_text())
    by_first = {t[0][0].strip(): t for t in summary}
    q1 = by_first["Bölge"]
    common = [
        r"$\#\beta{>}0$",
        r"$\#\beta{<}0$",
        r"$S^{+}$",
        r"$S$",
        r"$\varepsilon_{\mathrm{s}}$",
        r"$\varepsilon_0$",
        r"$\varepsilon_0/\varepsilon_{\mathrm{s}}$",
    ]
    write_table(
        "q1",
        ["Bölge", *common, r"maks.\ sapma", "naif sapma"],
        ["Region", *common, r"max.\ deviation", "naive deviation"],
        q1[1:],
        "lrrrrrrrrr",
    )
    q2 = by_first["fonksiyon"]
    write_table(
        "q2",
        [
            r"$f$",
            r"$D$",
            r"$2-D$",
            "beklenen",
            "eğim",
            r"$\pm\sigma$",
            r"$V_f$ eğimi",
            r"min $E/V$",
            r"maks $E/V$",
        ],
        [
            r"$f$",
            r"$D$",
            r"$2-D$",
            "expected",
            "slope",
            r"$\pm\sigma$",
            r"$V_f$ slope",
            r"min $E/V$",
            r"max $E/V$",
        ],
        q2[1:],
        "lrrrrrrrr",
    )
    trunc = by_first["W"]
    write_table(
        "q2_trunc",
        [r"$W$", "örnek", "terim", "en ince ölçek", "eğim", r"$\pm\sigma$", r"$2-D$"],
        [r"$W$", "samples", "terms", "finest scale", "slope", r"$\pm\sigma$", r"$2-D$"],
        trunc[1:],
        "lrrrrrr",
    )
    svc = by_first["aşama n"]
    eps_cols = [rf"$\varepsilon={c.split('=')[-1].strip()}$" for c in svc[0][3:]]
    write_table(
        "svc",
        [r"$n$", "bileşen", r"$\mu(K_n)$", *eps_cols],
        [r"$n$", "components", r"$\mu(K_n)$", *eps_cols],
        svc[1:],
        "rrr" + "r" * len(eps_cols),
    )
    q3 = by_first["ölçüt"]
    q3_labels = [
        ("senaryo (PL + çokgen)", "scenarios (PL + polygon)"),
        (
            r"sınanan $(\varepsilon_1<\varepsilon_2)$ çifti",
            r"tested pairs $(\varepsilon_1<\varepsilon_2)$",
        ),
        ("DE değerlendirmesi", "differential-evolution evaluations"),
        ("doğrulanmış ihlal", "confirmed violations"),
        (
            r"taramadaki en büyük $(\mu(A^{\varepsilon_2})-\mu(A^{\varepsilon_1}))/\mu(\Omega)$",
            r"largest screened $(\mu(A^{\varepsilon_2})-\mu(A^{\varepsilon_1}))/\mu(\Omega)$",
        ),
        (
            r"$\mu(A)>0$ çiftlerde ihlale en yakın fark ($\le 0$ beklenir)",
            r"closest gap with $\mu(A)>0$ (expected $\le 0$)",
        ),
        ("DE'nin bulduğu en büyük ihlal", "largest violation found by DE"),
        (r"en büyük sıçrama ($\mu$-oranı)", r"largest jump ($\mu$-ratio)"),
        ("ızgara: sahte ihlalli senaryo", "grid: scenarios with spurious violations"),
        (
            r"ızgara: en büyük sahte ihlal ($h\cdot$çevre)",
            r"grid: largest spurious violation ($h\cdot$perimeter)",
        ),
    ]
    assert len(q3_labels) == len(q3) - 1
    for lang, head, k in (("tr", "ölçüt & değer", 0), ("en", "measure & value", 1)):
        lines = [r"\begin{tabular}{lr}", r"\toprule", head + r" \\", r"\midrule"]
        for lab, row in zip(q3_labels, q3[1:], strict=True):
            val = row[1].strip()
            lines.append(lab[k] + " & " + ("$0$" if val == "-0" else tex(val)) + r" \\")
        lines += [r"\bottomrule", r"\end{tabular}", ""]
        (TABLES / f"q3_{lang}.tex").write_text("\n".join(lines))
    bench = md_tables((REPORTS / "benchmarks.md").read_text())[0]
    write_table(
        "bench",
        [
            "ızgara",
            "yöntem",
            "toplam [s]",
            r"$\varepsilon$-graf [s]",
            "bellek [MB]",
            "bileşen",
            "kenar",
            "aynı",
        ],
        [
            "grid",
            "method",
            "total [s]",
            r"$\varepsilon$-graph [s]",
            "memory [MB]",
            "components",
            "edges",
            "identical",
        ],
        bench[1:],
        "llrrrrrc",
    )


SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
T = {
    "tr": {
        "exact": r"kesin $E/\varepsilon^2$",
        "convex": r"$\sum g(\beta^+)$ (dışbükey)",
        "all": r"$\sum g(\beta)$ (tüm köşeler)",
        "suff": r"$\varepsilon_{\mathrm{s}}$",
        "off": "kopma",
        "fam": "Weierstrass ailesi",
        "stage": "SVC aşaması $n$",
        "pix": "piksel sayısı",
        "tot": "toplam süre [s]",
        "gph": r"$\varepsilon$-graf [s]",
        "mem": "tepe bellek [MB]",
        "kd": "SciPy KD-Tree",
        "hs": "numba hash",
        "a": "(a) Bölge ve çekirdek",
        "b": r"(b) $\varepsilon$-zinciri",
        "c": r"(c) $A_\infty^\varepsilon$ (mavi), $C_\infty^\varepsilon$ (kesikli)",
        "n1": r"$\varepsilon<g/2$: $\Omega_{-\varepsilon}$ bağlantılı",
        "n2": r"$g/2<\varepsilon<(4-2\sqrt{3})g$: kopuk, zincir atlar",
        "n3": r"$\varepsilon>(4-2\sqrt{3})g$: atlamaz",
        "grid": "ızgara",
        "rel": "göreli fark",
        "names": {
            "L-şekli": "L-şekli",
            "T-şekli": "T-şekli",
            "Testere (6 diş)": "Testere",
            "Çentik": "Çentik",
            "Rastgele içbükey PL": "Rastgele PL",
        },
    },
    "en": {
        "exact": r"exact $E/\varepsilon^2$",
        "convex": r"$\sum g(\beta^+)$ (convex)",
        "all": r"$\sum g(\beta)$ (all vertices)",
        "suff": r"$\varepsilon_{\mathrm{s}}$",
        "off": "break-up",
        "fam": "Weierstrass family",
        "stage": "SVC stage $n$",
        "pix": "pixels",
        "tot": "total time [s]",
        "gph": r"$\varepsilon$-graph [s]",
        "mem": "peak memory [MB]",
        "kd": "SciPy KD-Tree",
        "hs": "numba hash",
        "a": "(a) Region and seed",
        "b": r"(b) $\varepsilon$-chain",
        "c": r"(c) $A_\infty^\varepsilon$ (blue), $C_\infty^\varepsilon$ (dashed)",
        "n1": r"$\varepsilon<g/2$: $\Omega_{-\varepsilon}$ connected",
        "n2": r"$g/2<\varepsilon<(4-2\sqrt{3})g$: split, chain hops",
        "n3": r"$\varepsilon>(4-2\sqrt{3})g$: no hop",
        "grid": "grid",
        "rel": "relative gap",
        "names": {
            "L-şekli": "L-shape",
            "T-şekli": "T-shape",
            "Testere (6 diş)": "Sawtooth",
            "Çentik": "Notch",
            "Rastgele içbükey PL": "Random PL",
        },
    },
}


def _tidy(ax: Any) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(True, color="#ececec", lw=0.6)


def q1_figure(lang: str) -> None:
    t = T[lang]
    curves = json.loads((REPORTS / "data" / "q1_nonconvex_error.json").read_text())
    with plt.rc_context(viz.STYLE):
        fig, axes = plt.subplots(1, len(curves), figsize=(2.3 * len(curves), 2.3))
        for ax, (name, c) in zip(axes, curves.items(), strict=True):
            x = np.array(c["eps"]) / c["eps_sufficient"]
            y = np.array(c["E"]) / np.array(c["eps"]) ** 2
            ax.plot(x, y, color=SERIES[0], lw=1.6, marker="o", ms=2.5, label=t["exact"])
            ax.axhline(c["S_plus"], color="#191919", lw=0.9, label=t["convex"])
            ax.axhline(c["S_all"], color="#666666", lw=0.9, ls="--", label=t["all"])
            ax.axvline(1.0, color=SERIES[1], lw=0.9, ls=":", label=t["suff"])
            ax.set_xscale("log")
            ax.set_ylim(0, 3 * c["S_plus"])
            ax.set_title(t["names"].get(name, name), loc="left", fontsize=9)
            ax.set_xlabel(r"$\varepsilon/\varepsilon_{\mathrm{s}}$")
            _tidy(ax)
        axes[0].set_ylabel(r"$(\mu(\Omega)-\mu(A_\infty^\varepsilon))/\varepsilon^2$")
        axes[0].legend(frameon=False, fontsize=6.5, loc="upper left")
        fig.tight_layout()
        fig.savefig(FIGS / f"q1_{lang}.pdf")
        plt.close(fig)


def q2_figures(lang: str) -> None:
    t = T[lang]
    data = json.loads((REPORTS / "data" / "q2_fractal_scaling.json").read_text())
    with plt.rc_context(viz.STYLE):
        fig, ax = plt.subplots(figsize=(4.6, 3.0))
        i = 0
        for name, c in data["curves"].items():
            if c["kind"] != "weierstrass":
                continue
            ax.loglog(
                c["eps"],
                c["E"],
                color=SERIES[i],
                lw=1.8,
                marker="o",
                ms=2.5,
                label=f"{name}, $D={c['D']:.2f}$",
            )
            i += 1
        ax.set_xlabel(r"$\varepsilon$")
        ax.set_ylabel(r"$\mu(\Omega)-\mu(A_\infty^\varepsilon)$")
        ax.set_title(t["fam"], loc="left")
        ax.legend(frameon=False, fontsize=6.5)
        _tidy(ax)
        fig.tight_layout()
        fig.savefig(FIGS / f"q2_{lang}.pdf")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(4.6, 2.8))
        ramp = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
        stages = sorted(data["svc"], key=int)
        for k, e in enumerate(["0.001", "0.003", "0.01", "0.03"]):
            ax.plot(
                [int(n) for n in stages],
                [data["svc"][n]["mu_A"][e] for n in stages],
                color=ramp[k],
                lw=1.8,
                marker="o",
                ms=3,
                label=rf"$\varepsilon={e}$",
            )
        ax.plot(
            [int(n) for n in stages],
            [data["svc"][n]["mu_K"] for n in stages],
            color="#191919",
            lw=0.9,
            ls="--",
            label=r"$\mu(K_n)$",
        )
        ax.set_xlabel(t["stage"])
        ax.set_ylabel(r"$\mu(A_\infty^\varepsilon)$")
        ax.legend(frameon=False, fontsize=7)
        _tidy(ax)
        fig.tight_layout()
        fig.savefig(FIGS / f"svc_{lang}.pdf")
        plt.close(fig)


def bench_figure(lang: str) -> None:
    t = T[lang]
    rows = json.loads((REPORTS / "data" / "benchmark.json").read_text())["rows"]
    with plt.rc_context(viz.STYLE):
        fig, axes = plt.subplots(1, 3, figsize=(9.5, 2.6))
        for key, title, ax in (
            ("flow_s", t["tot"], axes[0]),
            ("graph_s", t["gph"], axes[1]),
            ("peak_mb", t["mem"], axes[2]),
        ):
            for m, color, lab in (("kdtree", SERIES[0], t["kd"]), ("hash", SERIES[1], t["hs"])):
                rs = [r for r in rows if r["method"] == m]
                ax.loglog(
                    [r["pixels"] for r in rs],
                    [r[key] for r in rs],
                    marker="o",
                    ms=3,
                    lw=1.8,
                    color=color,
                    label=lab,
                )
            ax.set_title(title, loc="left", fontsize=9)
            ax.set_xlabel(t["pix"])
            _tidy(ax)
        axes[0].legend(frameon=False, fontsize=7)
        fig.tight_layout()
        fig.savefig(FIGS / f"bench_{lang}.pdf")
        plt.close(fig)


def figure1(lang: str) -> None:
    t = T[lang]
    region = ExactRegion.from_piecewise_linear(*figure1_profile())
    fig = viz.figure1(region, 0.12, [(0.8, 0.45)])
    for ax, key in zip(fig.axes, ("a", "b", "c"), strict=True):
        ax.set_title(t[key], loc="left")
    fig.savefig(FIGS / f"figure1_{lang}.pdf")
    plt.close(fig)


def neck_figure(lang: str) -> None:
    t = T[lang]
    g, alpha = 0.1, math.radians(30)
    region = ExactRegion.from_piecewise_linear(*vneck_profile(g, alpha))
    lo, hi = vneck_disconnect_eps(g), vneck_hop_eps(g, alpha)
    eps_values = [0.9 * lo, 0.5 * (lo + hi), 1.08 * hi]
    with plt.rc_context(viz.STYLE):
        fig, axes = plt.subplots(1, 3, figsize=(10.5, 2.2))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for ax, e, key in zip(axes, eps_values, ("n1", "n2", "n3"), strict=True):
                r = region.flow(e, [(0.3, 0.5)], quad_segs=128, richardson=False)
                viz.plot_exact(r, ax, title=t[key])
                ax.set_xlim(0.55, 1.45)
                ax.set_ylim(-0.03, 0.45)
        fig.tight_layout()
        fig.savefig(FIGS / f"neck_hop_{lang}.pdf")
        plt.close(fig)


def box3d_assets() -> None:
    w, d, h, e = 1.0, 0.8, 0.6, 0.0937
    exact = box3d_error(w, d, h, e)
    rows, ratios, rel = [], [10, 14, 18, 24], []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for ratio in ratios:
            g = GridRegion3D.box(w, d, h, h=e / ratio)
            err = g.flow(e, [(0.5, 0.4, 0.3)], graph="auto").error
            rel.append(abs(err - exact) / exact)
            rows.append(
                [
                    f"{ratio}",
                    f"{g.mask.size:,}".replace(",", r"\,"),
                    f"{err:.5f}",
                    f"{exact:.5f}",
                    f"{rel[-1]:.3f}",
                ]
            )
    heads = {
        "tr": r"$\varepsilon/h$ & voksel & ızgara hatası & analitik & göreli fark",
        "en": r"$\varepsilon/h$ & voxels & grid error & analytic & relative gap",
    }
    for lang, head in heads.items():
        lines = [r"\begin{tabular}{rrrrr}", r"\toprule", head + r" \\", r"\midrule"]
        lines += [" & ".join(r) + r" \\" for r in rows]
        lines += [r"\bottomrule", r"\end{tabular}", ""]
        (TABLES / f"box3d_{lang}.tex").write_text("\n".join(lines))
    for lang in ("tr", "en"):
        with plt.rc_context(viz.STYLE):
            fig, ax = plt.subplots(figsize=(4.2, 2.6))
            ax.loglog(ratios, rel, marker="o", color=SERIES[0], lw=2, ms=5, label=T[lang]["grid"])
            ref = rel[0] * ratios[0] / np.array(ratios, float)
            ax.loglog(ratios, ref, color="#666666", ls="--", lw=1, label=r"$O(h)$")
            ax.set_xlabel(r"$\varepsilon/h$")
            ax.set_ylabel(T[lang]["rel"])
            ax.legend(frameon=False, fontsize=8)
            _tidy(ax)
            fig.tight_layout()
            fig.savefig(FIGS / f"box3d_{lang}.pdf")
            plt.close(fig)


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)
    tables_from_reports()
    for lang in ("tr", "en"):
        q1_figure(lang)
        q2_figures(lang)
        bench_figure(lang)
        figure1(lang)
        neck_figure(lang)
    box3d_assets()
    print(
        "paper/tables ve paper/figures güncellendi:",
        sorted(p.name for p in TABLES.iterdir()),
        sorted(p.name for p in FIGS.iterdir()),
    )


if __name__ == "__main__":
    main()
