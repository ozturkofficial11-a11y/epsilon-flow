"""`epsilon-flow` komut satırı aracı (click).

epsilon-flow run --profile vneck --eps 0.052 --seeds 0.3,0.5
epsilon-flow run --engine grid --dx 0.004 --eps 0.1 --figure out.png
epsilon-flow experiment all            # Bölüm 5 deneyleri → reports/
epsilon-flow bench --sizes 256 512     # ızgara motoru benchmark'ı
epsilon-flow serve --port 8000         # web laboratuvarı (web/dist)
epsilon-flow verify [--lean]           # matematiksel öz-denetim (+ Lean aksiyom denetimi)
"""

from __future__ import annotations

import http.server
import itertools
import json
import math
import runpy
import shutil
import socketserver
import subprocess
import sys
import warnings
from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import Any

import click
import numpy as np

from .analytic import vneck_profile
from .core import FloatArray
from .exact import ExactRegion
from .functions import figure1_profile, sawtooth_profile

PROFILES: dict[str, Callable[[], tuple[FloatArray, FloatArray]]] = {
    "figure1": figure1_profile,
    "vneck": lambda: vneck_profile(0.1, math.radians(30)),
    "sawtooth": lambda: sawtooth_profile(6, 0.3),
    "rectangle": lambda: (np.array([0.0, 3.0]), np.array([1.0, 1.0])),
}


def repo_root() -> Path:
    """Kaynak deposunun kökü (experiments/, benchmarks/, web/, formal/ burada)."""
    return Path(__file__).resolve().parents[2]


def parse_seeds(text: str) -> list[tuple[float, float]]:
    """'x1,y1;x2,y2' → [(x1, y1), (x2, y2)]."""
    out = []
    for item in text.split(";"):
        x, y = item.split(",")
        out.append((float(x), float(y)))
    return out


def _load_profile(profile: str, polyline: str | None) -> tuple[FloatArray, FloatArray]:
    if polyline:
        data = json.loads(Path(polyline).read_text())
        return np.asarray(data["xs"], float), np.asarray(data["ys"], float)
    return PROFILES[profile]()


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(package_name="epsilon-flow")
def main() -> None:
    """ε-akışı: çekirdekten zincirle erişilen ε-disklerle grafik altı alan hesabı."""


# --------------------------------------------------------------------------- run
@main.command()
@click.option(
    "--profile", type=click.Choice(sorted(PROFILES)), default="figure1", show_default=True
)
@click.option("--polyline", type=click.Path(exists=True), help='JSON: {"xs": [...], "ys": [...]}')
@click.option("--eps", type=float, required=True, help="disk yarıçapı ε")
@click.option("--seeds", default="0.8,0.45", show_default=True, help="'x1,y1;x2,y2'")
@click.option(
    "--engine", type=click.Choice(["exact", "grid", "umbra"]), default="exact", show_default=True
)
@click.option("--dx", type=float, default=0.004, show_default=True, help="ızgara adımı (grid)")
@click.option("--figure", type=click.Path(), help="sonucu PNG/PDF olarak çiz")
def run(
    profile: str,
    polyline: str | None,
    eps: float,
    seeds: str,
    engine: str,
    dx: float,
    figure: str | None,
) -> None:
    """Tek ε için A_∞^ε'yi hesapla ve JSON yaz."""
    xs, ys = _load_profile(profile, polyline)
    pts = parse_seeds(seeds)
    out: dict[str, Any]
    if engine == "exact":
        r = ExactRegion.from_piecewise_linear(xs, ys).flow(eps, pts)
        out = {
            "engine": "exact",
            "area_omega": r.area_omega,
            "area_A": r.area_A,
            "error": r.error,
            "uncertainty": r.area_A_uncertainty,
            "n_components": len(r.eroded_parts),
            "reached": sorted(r.reached_parts),
            "hops": [[h.i, h.j, h.distance] for h in r.hops],
            "notes": list(r.notes),
        }
        if figure:
            from . import viz

            fig = viz.plot_exact(r).get_figure(root=True)
            assert fig is not None
            fig.savefig(figure)
    elif engine == "grid":
        from .grid import GridRegion

        g = GridRegion.from_piecewise_linear(xs, ys, dx=dx)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            gr = g.flow(eps, pts, graph="auto")
        out = {
            "engine": "grid",
            "area_omega": gr.area_omega,
            "area_A": gr.area_A,
            "error": gr.error,
            "n_components": gr.n_components,
            "reached": sorted(gr.reached_labels),
            "hops": [list(e) for e in gr.edges],
            "graph_method": gr.graph_method,
            "warnings": [str(w.message) for w in caught],
        }
        if figure:
            from . import viz

            fig = viz.plot_grid(gr).get_figure(root=True)
            assert fig is not None
            fig.savefig(figure)
    else:
        from . import umbra

        x = np.linspace(xs[0], xs[-1], max(2001, round((xs[-1] - xs[0]) / dx) + 1))
        s = umbra.sampled_flow(x, np.interp(x, xs, ys), eps, pts)
        out = {
            "engine": "umbra",
            "area_omega": s.area_omega,
            "area_A": s.area_A,
            "error": s.error,
            "n_components": s.n_components,
            "gaps": s.gaps.tolist(),
        }
    click.echo(json.dumps(out, indent=2, ensure_ascii=False))


# --------------------------------------------------------------------------- experiment / bench
def _run_script(rel: str, argv: list[str]) -> None:
    script = repo_root() / rel
    if not script.exists():
        raise click.ClickException(f"{rel} bulunamadı: bu komut kaynak deposundan çalıştırılmalı")
    sys.path.insert(0, str(script.parent))
    old = sys.argv
    sys.argv = [str(script), *argv]
    try:
        runpy.run_path(str(script), run_name="__main__")
    finally:
        sys.argv = old
        sys.path.remove(str(script.parent))


@main.command()
@click.argument("which", type=click.Choice(["q1", "q2", "q3", "all"]), default="all")
def experiment(which: str) -> None:
    """Bölüm 5 deneylerini çalıştır (q1: içbükey köşe, q2: fraktal, q3: monotonluk)."""
    script = {
        "q1": "experiments/nonconvex_error.py",
        "q2": "experiments/fractal_scaling.py",
        "q3": "experiments/monotonicity_hunter.py",
        "all": "experiments/run_all.py",
    }[which]
    _run_script(script, [])


@main.command()
@click.option("--sizes", type=int, multiple=True, help="ızgara kenarları (tekrarlanabilir)")
def bench(sizes: tuple[int, ...]) -> None:
    """Izgara motoru benchmark'ı (KD-Tree ↔ numba hash) → reports/benchmarks.md."""
    argv = ["--sizes", *map(str, sizes)] if sizes else []
    _run_script("benchmarks/run_benchmarks.py", argv)


# --------------------------------------------------------------------------- serve
@main.command()
@click.option("--port", type=int, default=8000, show_default=True)
@click.option("--build/--no-build", default=False, help="önce `npm run build` çalıştır")
def serve(port: int, build: bool) -> None:
    """Web laboratuvarını (web/dist) yerel olarak sun."""
    web = repo_root() / "web"
    if build:
        if shutil.which("npm") is None:
            raise click.ClickException("npm bulunamadı")
        subprocess.run(["npm", "run", "build"], cwd=web, check=True)
    dist = web / "dist"
    if not (dist / "index.html").exists():
        raise click.ClickException("web/dist yok: önce `epsilon-flow serve --build`")
    handler = partial(http.server.SimpleHTTPRequestHandler, directory=str(dist))
    with socketserver.TCPServer(("127.0.0.1", port), handler) as httpd:  # pragma: no cover
        click.echo(f"http://127.0.0.1:{port}  (Ctrl+C ile durdur)")
        httpd.serve_forever()


# --------------------------------------------------------------------------- verify
def self_checks() -> list[tuple[str, bool, str]]:
    """Paketin matematiksel öz-denetimi: (ad, geçti mi, ayrıntı)."""
    from .analytic import (
        box3d_error,
        box_error,
        corridor_gap,
        example9_error,
        prop8_eps_max,
        prop8_error,
        vneck_gap,
        vneck_hop_eps,
    )
    from .functions import dumbbell, regular_polygon
    from .grid import GridRegion
    from .umbra import j_intervals

    checks: list[tuple[str, bool, str]] = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = ExactRegion.from_piecewise_linear([0, 3], [1, 1]).flow(0.5, [(1.5, 0.5)])
        rel = abs(r.error / example9_error(0.5) - 1)
        checks.append(("Örnek 9 (2ε = h eşitliği)", rel < 1e-8, f"göreli fark {rel:.1e}"))
        P = regular_polygon(7)
        e = 0.6 * prop8_eps_max(P)
        r = ExactRegion.from_polygon(P).flow(e, [(0.0, 0.0)])
        rel = abs(r.error / prop8_error(P, e) - 1)
        checks.append(("Önerme 8 (düzgün yedigen)", rel < 1e-6, f"göreli fark {rel:.1e}"))
        a = box_error([1.0, 0.8, 0.6], 0.1)
        b = box3d_error(1.0, 0.8, 0.6, 0.1)
        checks.append(("3B kutu formülü (n-boyutlu ↔ kapalı form)", abs(a - b) < 1e-14, f"{a:.6g}"))
        xs, ys = vneck_profile(0.1, math.radians(30))
        iv = j_intervals(xs, ys, 0.052)
        gap = float(iv[1, 0] - iv[0, 1])
        ok = abs(gap - vneck_gap(0.1, math.radians(30), 0.052)) < 1e-10
        checks.append(("V-boğaz boşluğu (kapalı form)", ok, f"{gap:.6g}"))
        hop = vneck_hop_eps(0.1, math.radians(30))
        ok = abs(hop - (4 - 2 * math.sqrt(3)) * 0.1) < 1e-15
        checks.append(("V-boğaz eşiği (4 − 2√3)g", ok, f"{hop:.6g}"))
        g = GridRegion.from_polygon(dumbbell(0.198, 0.05), dx=0.1 / 40)
        gk = g.flow(0.1, [(0.5, 0.5)], graph="kdtree")
        gh = g.flow(0.1, [(0.5, 0.5)], graph="auto")
        same = bool(np.array_equal(gk.A_inf, gh.A_inf)) and len(gk.reached_labels) == 2
        exact_gap = corridor_gap(0.198, 0.05, 0.1)
        checks.append(("koridor atlaması (KD-Tree ≡ hash)", same, f"kesin boşluk {exact_gap:.4f}"))
        region = ExactRegion.from_piecewise_linear(xs, ys)
        areas = [
            region.flow(e, [(0.3, 0.5)], quad_segs=64).area_A for e in (0.08, 0.06, 0.05, 0.04)
        ]
        mono = all(b2 >= a2 - 1e-9 for a2, b2 in itertools.pairwise(areas))
        checks.append(("monotonluk (Teorem B, örnek)", mono, f"{len(areas)} ε"))
    return checks


@main.command()
@click.option("--lean/--no-lean", default=False, help="Lean 4 aksiyom denetimini de çalıştır")
def verify(lean: bool) -> None:
    """Matematiksel öz-denetim; --lean ile `lake build` + sıfır sorryAx denetimi."""
    failed = 0
    for name, ok, detail in self_checks():
        failed += not ok
        click.echo(f"{'✓' if ok else '✗'} {name}  ({detail})")
    if lean:
        formal = repo_root() / "formal"
        lake = shutil.which("lake")
        if lake is None or not formal.exists():
            raise click.ClickException("lake ya da formal/ bulunamadı")
        res = subprocess.run(
            [lake, "env", "lean", "EpsilonFlow/Audit.lean"],
            cwd=formal,
            capture_output=True,
            text=True,
        )
        axioms = [ln for ln in res.stdout.splitlines() if "depends on axioms" in ln]
        clean = res.returncode == 0 and axioms and not any("sorryAx" in ln for ln in axioms)
        failed += not clean
        click.echo(f"{'✓' if clean else '✗'} Lean: {len(axioms)} teorem, sorryAx yok")
    if failed:
        raise click.ClickException(f"{failed} denetim başarısız")
    click.echo("tüm denetimler geçti")


# --------------------------------------------------------------------------- görseller
@main.command()
@click.option("--eps", type=float, default=0.12, show_default=True)
@click.option("--out", default="figure1.png", show_default=True)
def figure1(eps: float, out: str) -> None:
    """Makaledeki Şekil 1'in üç paneli."""
    from . import viz

    region = ExactRegion.from_piecewise_linear(*figure1_profile())
    viz.figure1(region, eps, [(0.8, 0.45)], out)
    click.echo(out)


@main.command()
@click.option("--profile", type=click.Choice(sorted(PROFILES)), default="figure1")
@click.option("--seeds", default="0.8,0.45")
@click.option("--eps-max", type=float, default=0.2)
@click.option("--eps-min", type=float, default=0.012)
@click.option("--frames", type=int, default=36)
@click.option("--out", default="neck_opening.gif")
def animate(
    profile: str, seeds: str, eps_max: float, eps_min: float, frames: int, out: str
) -> None:
    """ε azalırken dar boğazın açılışı (GIF/MP4)."""
    from . import viz

    region = ExactRegion.from_piecewise_linear(*PROFILES[profile]())
    eps = np.geomspace(eps_max, eps_min, frames)
    click.echo(str(viz.neck_animation(region, eps, parse_seeds(seeds), out)))


@main.command()
def interactive() -> None:  # pragma: no cover - GUI
    """matplotlib kaydırıcısıyla etkileşimli ε keşfi."""
    from . import viz

    viz.interactive()


if __name__ == "__main__":  # pragma: no cover
    main()
