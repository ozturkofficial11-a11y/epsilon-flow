"""Yayın kalitesinde grafikler (Şekil 1 tarzı) ve dar boğaz animasyonu.

Renk rolleri (doğrulanmış referans paletten; kategorik sıra sabit):
Ω nötr gri yüzey, A_∞ mavi (slot 1), C_∞ koyu mavi kesik çizgi, Ω₋ε ince kesik gri,
ε-sıçrama turuncu (slot 2), çekirdek S metin mürekkebi (siyah).
"""

from __future__ import annotations

import shutil
import warnings
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from numpy.typing import ArrayLike
from shapely.geometry import MultiPolygon, Point, Polygon
from shapely.geometry.base import BaseGeometry
from shapely.plotting import patch_from_polygon

from .core import as_points
from .exact import ExactFlowResult, ExactRegion
from .grid import GridFlowResult

INK = "#191919"
INK_2 = "#666666"
SURFACE = "#ffffff"
OMEGA_FILL = "#e8ecf1"
OMEGA_EDGE = "#9aa3ad"
A_FILL = "#257de0"
A_DARK = "#0e3d7e"
CHAIN = "#84b9f3"
HOP = "#f47230"

FloatList = list[tuple[float, float]]

STYLE: Any = {
    "font.size": 9,
    "axes.edgecolor": INK_2,
    "axes.labelcolor": INK,
    "axes.titlesize": 10,
    "axes.titleweight": "regular",
    "xtick.color": INK_2,
    "ytick.color": INK_2,
    "axes.grid": False,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
}


def _polys(geom: BaseGeometry) -> list[Polygon]:
    if geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    if hasattr(geom, "geoms"):
        return [p for g in geom.geoms for p in _polys(g)]
    return []


def _fill(ax: Axes, geom: BaseGeometry, **kw: Any) -> None:
    for p in _polys(geom):
        ax.add_patch(patch_from_polygon(p, **kw))


def _outline(ax: Axes, geom: BaseGeometry, **kw: Any) -> None:
    for p in _polys(geom):
        for ring in [p.exterior, *p.interiors]:
            x, y = ring.xy
            ax.plot(x, y, **kw)


def _finish(ax: Axes, geom: BaseGeometry, title: str | None) -> None:
    minx, miny, maxx, maxy = geom.bounds
    pad = 0.04 * max(maxx - minx, maxy - miny)
    ax.set_xlim(minx - pad, maxx + pad)
    ax.set_ylim(miny - pad, maxy + pad)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    if title:
        ax.set_title(title, color=INK, loc="left")


# --------------------------------------------------------------------------- vektörel çizim
def plot_exact(
    result: ExactFlowResult,
    ax: Axes | None = None,
    *,
    show_eroded: bool = True,
    show_hops: bool = True,
    title: str | None = None,
) -> Axes:
    """Ω (gri), Ω₋ε (ince kesik), A_∞ (mavi), C_∞ (koyu kesik), çekirdekler, ε-sıçramaları."""
    with plt.rc_context(STYLE):
        if ax is None:
            _, ax = plt.subplots(figsize=(6, 3))
        _fill(ax, result.omega, facecolor=OMEGA_FILL, edgecolor=OMEGA_EDGE, lw=1.0)
        _fill(ax, result.A_inf, facecolor=A_FILL, edgecolor="none", alpha=0.85)
        if show_eroded:
            for i, p in enumerate(result.eroded_parts):
                reached = i in result.reached_parts
                _outline(
                    ax,
                    p,
                    color=A_DARK if reached else INK_2,
                    lw=1.2 if reached else 0.8,
                    ls="--",
                )
        if show_hops and result.reach_info is not None:
            info = result.reach_info
            for k in (int(v) for v in np.flatnonzero(info.links)):
                x0, x1 = float(info.intervals[k, 1]), float(info.intervals[k + 1, 0])
                ax.plot([x0, x1], [result.eps] * 2, color=HOP, lw=2.0, solid_capstyle="round")
        act = result.seed_active
        on, off = result.seeds[act], result.seeds[~act]
        ax.scatter(on[:, 0], on[:, 1], s=22, color=INK, zorder=5, label="S ∩ Ω₋ε")
        if off.size:
            ax.scatter(off[:, 0], off[:, 1], s=22, facecolor=SURFACE, edgecolor=INK, zorder=5)
        _finish(ax, result.omega, title)
    return ax


def plot_grid(result: GridFlowResult, ax: Axes | None = None, *, title: str | None = None) -> Axes:
    """Izgara sonucu: Ω, A_∞, Ω₋ε ve C_∞ konturları."""
    from matplotlib.colors import ListedColormap

    with plt.rc_context(STYLE):
        if ax is None:
            _, ax = plt.subplots(figsize=(6, 3))
        img = np.zeros(result.omega.shape, np.int8)
        img[result.omega] = 1
        img[result.A_inf] = 2
        cmap = ListedColormap([SURFACE, OMEGA_FILL, A_FILL])
        ext = result.spec.extent
        ax.imshow(
            img, origin="lower", extent=ext, cmap=cmap, vmin=0, vmax=2, interpolation="nearest"
        )
        xc, yc = result.spec.centers()
        if result.eroded.any():
            ax.contour(
                xc,
                yc,
                result.eroded.astype(float),
                [0.5],
                colors=INK_2,
                linewidths=0.8,
                linestyles="--",
            )
        if result.C_inf.any():
            ax.contour(
                xc,
                yc,
                result.C_inf.astype(float),
                [0.5],
                colors=A_DARK,
                linewidths=1.2,
                linestyles="--",
            )
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        if title:
            ax.set_title(title, color=INK, loc="left")
    return ax


# --------------------------------------------------------------------------- Şekil 1
def _chain_centers(result: ExactFlowResult, n: int = 5) -> FloatList:
    """C_∞ içinde çekirdekten başlayan, adımları < ε olan örnek bir zincir."""
    if not result.seed_active.any() or result.C_inf.is_empty:
        return []
    s = result.seeds[result.seed_active][0]
    pts = [tuple(s)]
    step = 0.8 * result.eps
    rng = np.random.default_rng(0)
    cur = np.array(s, float)
    for _ in range(n - 1):
        for _try in range(64):
            ang = rng.uniform(-0.6, 0.6)  # sağa doğru ilerleyen zincir
            cand = cur + step * np.array([np.cos(ang), np.sin(ang)])
            if result.C_inf.buffer(1e-9).covers(Point(cand)):
                cur = cand
                pts.append(tuple(cur))
                break
    return pts


def figure1(
    region: ExactRegion, eps: float, seeds: ArrayLike, path: str | Path | None = None
) -> Figure:
    """Makaledeki Şekil 1'in üç paneli: (a) bölge ve çekirdek, (b) ε-zinciri, (c) A_∞ ve C_∞."""
    pts = as_points(seeds)
    res = region.flow(eps, pts, quad_segs=128, richardson=False, warn=False)
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 3, figsize=(10.5, 2.8))
        a, b, c = axes
        _fill(a, region.omega, facecolor=OMEGA_FILL, edgecolor=OMEGA_EDGE, lw=1.0)
        a.scatter(*pts.T, s=22, color=INK, zorder=5)
        for x, y in pts:
            a.annotate("s", (x, y), xytext=(4, -8), textcoords="offset points", color=INK)
        _finish(a, region.omega, "(a) Bölge ve çekirdek")

        _fill(b, region.omega, facecolor=OMEGA_FILL, edgecolor=OMEGA_EDGE, lw=1.0)
        for cx, cy in _chain_centers(res, n=7):
            b.add_patch(
                Circle((cx, cy), eps, facecolor=CHAIN, edgecolor=A_FILL, alpha=0.55, lw=0.8)
            )
            b.scatter([cx], [cy], s=8, color=INK, zorder=5)
        _finish(b, region.omega, r"(b) $\varepsilon$-zinciri")

        plot_exact(res, c, show_eroded=False, show_hops=False)
        _outline(c, res.C_inf, color=A_DARK, lw=1.2, ls="--")
        _finish(
            c, region.omega, r"(c) $A_\infty^\varepsilon$ (mavi), $C_\infty^\varepsilon$ (kesikli)"
        )
        fig.tight_layout()
        if path is not None:
            fig.savefig(path)
    return fig


# --------------------------------------------------------------------------- animasyon
def neck_animation(
    region: ExactRegion,
    eps_values: ArrayLike,
    seeds: ArrayLike,
    path: str | Path,
    *,
    fps: int = 8,
    quad_segs: int = 64,
) -> Path:
    """ε azalırken boğazın açılışı. ``.mp4`` ffmpeg yoksa ``.gif``'e düşer (uyarıyla)."""
    path = Path(path)
    pts = as_points(seeds)
    eps_list = [float(e) for e in np.atleast_1d(np.asarray(eps_values, dtype=float))]
    results = [
        region.flow(e, pts, quad_segs=quad_segs, richardson=False, warn=False) for e in eps_list
    ]
    mu = region.area
    with plt.rc_context(STYLE):
        fig, (ax, ax2) = plt.subplots(
            1, 2, figsize=(9, 2.8), gridspec_kw={"width_ratios": [2.2, 1]}
        )
        e_arr = np.array([r.eps for r in results])
        frac = np.array([r.area_A / mu for r in results])

        def draw(k: int) -> list[Any]:
            ax.clear()
            ax2.clear()
            r = results[k]
            plot_exact(
                r,
                ax,
                title=rf"$\varepsilon$ = {r.eps:.4f}   $\mu(A)/\mu(\Omega)$ = {r.area_A / mu:.3f}",
            )
            ax2.plot(e_arr, frac, color=INK_2, lw=1.0)
            ax2.scatter(
                [r.eps],
                [r.area_A / mu],
                s=36,
                color=A_FILL,
                zorder=5,
                edgecolor=SURFACE,
                linewidth=2,
            )
            ax2.set_xlabel(r"$\varepsilon$")
            ax2.set_ylabel(r"$\mu(A_\infty^\varepsilon)\,/\,\mu(\Omega)$")
            ax2.invert_xaxis()
            ax2.set_ylim(0, 1.02)
            for side in ("top", "right"):
                ax2.spines[side].set_visible(False)
            ax2.grid(True, color="#ececec", lw=0.6)
            return []

        fig.subplots_adjust(left=0.03, right=0.97, bottom=0.2, top=0.86, wspace=0.25)
        anim = FuncAnimation(fig, draw, frames=len(results), blit=False)
        if path.suffix == ".mp4":
            if shutil.which("ffmpeg") is None:
                warnings.warn("ffmpeg bulunamadı; GIF üretiliyor", RuntimeWarning, stacklevel=2)
                path = path.with_suffix(".gif")
            else:
                anim.save(path, writer=FFMpegWriter(fps=fps))
                plt.close(fig)
                return path
        anim.save(path, writer=PillowWriter(fps=fps))
        plt.close(fig)
    return path


# --------------------------------------------------------------------------- etkileşimli
def interactive(profile: str = "figure1") -> int:  # pragma: no cover - GUI
    """Logaritmik ε kaydırıcısı: Ω, Ω₋ε, C_∞, A_∞ ve μ-oranı canlı güncellenir.

    Tıklama yeni çekirdek ekler; sağ tık çekirdekleri sıfırlar.
    """
    from matplotlib.widgets import Slider

    from .functions import figure1_profile

    region = ExactRegion.from_piecewise_linear(*figure1_profile())
    seeds: list[tuple[float, float]] = [(0.8, 0.45)]
    fig, ax = plt.subplots(figsize=(9, 4))
    fig.subplots_adjust(bottom=0.2)
    s_ax = fig.add_axes((0.15, 0.06, 0.7, 0.04))
    slider = Slider(s_ax, "log10 ε", -2.0, -0.6, valinit=-1.0)

    def redraw(_: float | None = None) -> None:
        ax.clear()
        eps = 10.0**slider.val
        r = region.flow(eps, seeds, quad_segs=32, richardson=False, warn=False)
        plot_exact(r, ax, title=f"ε = {eps:.4f}   μ(A)/μ(Ω) = {r.area_A / region.area:.4f}")
        fig.canvas.draw_idle()

    def on_click(event: Any) -> None:
        if event.inaxes is not ax:
            return
        if event.button == 3:
            seeds[:] = seeds[:1]
        elif region.omega.contains(Point(event.xdata, event.ydata)):
            seeds.append((float(event.xdata), float(event.ydata)))
        redraw()

    slider.on_changed(redraw)
    fig.canvas.mpl_connect("button_press_event", on_click)
    redraw()
    plt.show()
    return 0
