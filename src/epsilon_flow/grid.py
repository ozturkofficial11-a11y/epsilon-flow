"""Izgara motoru: EDT + kesin ε-komşuluk grafı (KD-Tree ya da numba uzamsal hash).

Ayrık model (piksel merkezleri üzerinde Tanım 1'in birebir karşılığı):

* Ω_h   = Ω'daki piksel merkezleri.
* d(p)  = EDT(Ω_h)(p) − yarım adım (EDT merkezler arası uzaklıktır; sınır ortadadır).
* E     = {p ∈ Ω_h : d(p) ≥ ε}                               (Ω₋ε'nin ayrığı, kapalı)
* C₀    = S'nin düştüğü pikseller ∩ E
* C_{n+1} = {p ∈ E : ∃ q ∈ C_n, ‖p − q‖ < ε}                  (kesin eşitsizlik)
* A     = {p ∈ Ω_h : dist(p, C_∞) − yarım adım < ε}

Bilinen sınırlama: Ω₋ε'nin çok sivri uçları (ör. genişliği ≈ 2ε olan koridor ağzı) piksel
merkezi içermeyebilir; ızgara bu uçlar arasındaki boşluğu O(h/uç açısı) kadar büyük ölçer.

C_∞ hesabı: E'nin 8-bağlantılı bileşenleri kendi içinde ε-zinciriyle bağlıdır (√2·h < ε şartı
denetlenir). Bileşenler arası kenar ⇔ iki bileşenin **sınır pikselleri** arasında ‖p−q‖ < ε olan
bir çift var. Bu çiftler KD-Tree (`graph="kdtree"`, referans) ya da numba uzamsal hash
(`graph="hash"`) ile bulunur; ikisi aynı tamsayı-ofset formülünü kullanır ve birebir aynı grafı
verir. Morfolojik açma ya da "E'nin çekirdekli bileşeni" kısayolu KULLANILMAZ.

`chain_levels` C₀ ⊂ C₁ ⊂ … dizisini adım adım (her adımda bir EDT) üretir; birleşimi `flow`
sonucundaki C_∞ ile aynı olmalıdır (testle korunur).
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Literal

import numpy as np
import shapely
from numpy.typing import ArrayLike, NDArray
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from shapely.geometry.base import BaseGeometry

from .core import (
    BoolArray,
    BorderlineWarning,
    FloatArray,
    ResolutionWarning,
    as_points,
    check_eps,
)

GraphMethod = Literal["kdtree", "hash", "auto"]
IntArray = NDArray[np.int64]

STRICT_REL = 1e-12
"""‖p−q‖ < ε kesinliği: bağ ⇔ d² ≤ (ε(1 − 1e-12))². Tam eşitlik (ızgarada sık) bağ değildir."""

MIN_RATIO_WARN = 20.0


@dataclass(frozen=True)
class GridSpec:
    """Piksel (i, j) ↔ merkez (x0 + (j + ½)dx, y0 + (i + ½)dy). Dizi biçimi (ny, nx)."""

    x0: float
    y0: float
    dx: float
    dy: float
    nx: int
    ny: int

    @property
    def h(self) -> float:
        return max(self.dx, self.dy)

    @property
    def h_min(self) -> float:
        return min(self.dx, self.dy)

    @property
    def cell_area(self) -> float:
        return self.dx * self.dy

    def centers(self) -> tuple[FloatArray, FloatArray]:
        xc = self.x0 + (np.arange(self.nx, dtype=np.float64) + 0.5) * self.dx
        yc = self.y0 + (np.arange(self.ny, dtype=np.float64) + 0.5) * self.dy
        return np.asarray(xc, np.float64), np.asarray(yc, np.float64)

    def index_of(self, pts: FloatArray) -> tuple[IntArray, IntArray]:
        j = np.floor((pts[:, 0] - self.x0) / self.dx).astype(np.int64)
        i = np.floor((pts[:, 1] - self.y0) / self.dy).astype(np.int64)
        return i, j

    @property
    def extent(self) -> tuple[float, float, float, float]:
        return (self.x0, self.x0 + self.nx * self.dx, self.y0, self.y0 + self.ny * self.dy)


@dataclass(frozen=True)
class GridFlowResult:
    eps: float
    spec: GridSpec
    omega: BoolArray
    eroded: BoolArray
    labels: NDArray[np.int32]
    n_components: int
    seeded_labels: frozenset[int]
    reached_labels: frozenset[int]
    edges: tuple[tuple[int, int, float], ...]  # (etiket_a, etiket_b, en küçük uzaklık) < ε
    C_inf: BoolArray
    A_inf: BoolArray
    area_omega: float
    area_A: float
    seed_active: BoolArray
    graph_method: str
    notes: tuple[str, ...] = field(default=())

    @property
    def error(self) -> float:
        return self.area_omega - self.area_A


# --------------------------------------------------------------------------- yardımcılar
def strict_radius(eps: float) -> float:
    return eps * (1.0 - STRICT_REL)


def check_resolution(eps: float, spec: GridSpec, *, warn: bool = True) -> list[str]:
    """ε ile (dx, dy) arasındaki ayrıklaştırma riskini denetle."""
    notes: list[str] = []
    ratio = eps / spec.h
    if eps <= math.sqrt(2.0) * spec.h * (1 + 1e-9):
        raise ValueError(
            f"ε = {eps:.4g} ≤ √2·h = {math.sqrt(2) * spec.h:.4g}: 8-bağlantılı bileşenler "
            "artık ε-zinciriyle bağlı değil; ızgarayı inceltin."
        )
    if ratio < MIN_RATIO_WARN:
        notes.append(
            f"ε/h = {ratio:.1f} < {MIN_RATIO_WARN:g}: eşik kararları ±h, alan O(h·çevre) hatalı"
        )
    if spec.h / spec.h_min > 4.0:
        notes.append(f"anizotropi dx/dy = {spec.dx / spec.dy:.2g}: EDT düzeltmesi kabalaşır")
    if warn and notes:
        warnings.warn("; ".join(notes), ResolutionWarning, stacklevel=3)
    return notes


def corrected_edt(inside: BoolArray, spec: GridSpec) -> FloatArray:
    """Piksel merkezinden en yakın dış merkeze EDT, eksi yöne bağlı yarım adım.

    Sınır, son iç merkez ile ilk dış merkezin ortasında varsayılır. Yarım adım u birim
    yönünde ½(u_x²·dx + u_y²·dy): eksene paralel sınırlarda kesin (dx/2 ya da dy/2) ve
    izotropik ızgarada sabit h/2. Anizotropide özellik dönüşümü (indeksler) gerekir.
    """
    sampling = (spec.dy, spec.dx)
    if spec.dx == spec.dy:
        d = ndimage.distance_transform_edt(inside, sampling=sampling)
        isotropic: FloatArray = np.asarray(d, dtype=float) - 0.5 * spec.dx
        return isotropic
    d, idx = ndimage.distance_transform_edt(inside, sampling=sampling, return_indices=True)
    ii, jj = np.indices(inside.shape)
    vy = (idx[0] - ii) * spec.dy
    vx = (idx[1] - jj) * spec.dx
    r2 = np.maximum(vx * vx + vy * vy, 1e-300)
    half = 0.5 * (vx * vx * spec.dx + vy * vy * spec.dy) / r2
    corrected: FloatArray = np.asarray(d, dtype=float) - np.where(inside, half, 0.0)
    return corrected


def _boundary_pixels(eroded: BoolArray) -> tuple[IntArray, IntArray]:
    inner = ndimage.binary_erosion(eroded, structure=np.ones((3, 3), bool), border_value=0)
    ii, jj = np.nonzero(eroded & ~inner)
    return ii.astype(np.int64), jj.astype(np.int64)


def _cross_pairs_kdtree(
    ii: IntArray, jj: IntArray, lab: IntArray, spec: GridSpec, radius: float
) -> tuple[IntArray, IntArray, FloatArray]:
    """Farklı etiketli sınır pikseli çiftleri, d ≤ radius. d² tamsayı ofsetlerden hesaplanır."""
    if ii.size < 2:
        empty = np.empty(0, np.int64)
        return empty, empty, np.empty(0)
    pts = np.column_stack([jj * spec.dx, ii * spec.dy])
    tree = cKDTree(pts)
    pairs = tree.query_pairs(r=radius * (1 + 1e-9) + 1e-300, output_type="ndarray")
    if pairs.size == 0:
        empty = np.empty(0, np.int64)
        return empty, empty, np.empty(0)
    a, b = pairs[:, 0], pairs[:, 1]
    keep = lab[a] != lab[b]
    a, b = a[keep], b[keep]
    di = (ii[a] - ii[b]).astype(np.float64)
    dj = (jj[a] - jj[b]).astype(np.float64)
    d2 = (di * spec.dy) ** 2 + (dj * spec.dx) ** 2
    ok = d2 <= radius * radius
    return a[ok], b[ok], d2[ok]


def _edges_from_pairs(
    a: IntArray, b: IntArray, d2: FloatArray, lab: IntArray
) -> dict[tuple[int, int], float]:
    out: dict[tuple[int, int], float] = {}
    la, lb = lab[a], lab[b]
    lo, hi = np.minimum(la, lb), np.maximum(la, lb)
    order = np.lexsort((d2, hi, lo))
    lo, hi, d2 = lo[order], hi[order], d2[order]
    first = np.ones(lo.size, bool)
    first[1:] = (lo[1:] != lo[:-1]) | (hi[1:] != hi[:-1])
    for p, q, v in zip(lo[first], hi[first], d2[first], strict=True):
        out[(int(p), int(q))] = math.sqrt(float(v))
    return out


def component_graph(
    eroded: BoolArray,
    labels: NDArray[np.int32],
    n: int,
    spec: GridSpec,
    eps: float,
    method: GraphMethod = "auto",
) -> tuple[dict[tuple[int, int], float], dict[tuple[int, int], float], str]:
    """(kenarlar d < ε, sınırdaki yakın çiftler ε ≤ d < ε + 2h, kullanılan yöntem)."""
    if n <= 1:
        return {}, {}, "none"
    if method == "auto":
        from . import _numba_kernels

        method = "hash" if _numba_kernels.available() else "kdtree"
    if method == "hash":
        from . import _numba_kernels

        ii, jj = _numba_kernels.boundary_pixels(np.ascontiguousarray(eroded))
    else:
        ii, jj = _boundary_pixels(eroded)
    lab = labels[ii, jj].astype(np.int64)
    r_edge = strict_radius(eps)
    r_probe = eps + 2.0 * spec.h
    if method == "kdtree":
        a, b, d2 = _cross_pairs_kdtree(ii, jj, lab, spec, r_probe)
    elif method == "hash":
        from . import _numba_kernels

        a, b, d2 = _numba_kernels.cross_pairs_hash(ii, jj, lab, spec.dx, spec.dy, r_probe)
    else:
        raise ValueError(f"bilinmeyen yöntem: {method}")
    all_pairs = _edges_from_pairs(a, b, d2, lab)
    edges = {k: v for k, v in all_pairs.items() if v * v <= r_edge * r_edge}
    near = {k: v for k, v in all_pairs.items() if k not in edges}
    return edges, near, method


# --------------------------------------------------------------------------- bölge
class GridRegion:
    """Ω'nun piksel maskesi + EDT önbelleği."""

    def __init__(self, mask: BoolArray, spec: GridSpec, *, exact_area: float | None = None):
        mask = np.asarray(mask, dtype=bool)
        if mask.shape != (spec.ny, spec.nx):
            raise ValueError("maske biçimi (ny, nx) olmalı")
        self.mask = mask
        self.spec = spec
        self.exact_area = exact_area
        self._dist: FloatArray | None = None

    # ------------------------------------------------------------------ kurucular
    @classmethod
    def from_function(
        cls,
        f: Callable[[FloatArray], ArrayLike],
        a: float,
        b: float,
        *,
        dx: float,
        dy: float | None = None,
        ymax: float | None = None,
        oversample: int = 1,
    ) -> GridRegion:
        """Ω = {a < x < b, 0 < y < f₊(x)}.

        ``oversample > 1`` ise her sütunda f'nin ``oversample`` örneğinin minimumu alınır: pürüzlü
        ya da süreksiz f için alt zarf f₊'nın tutucu (içten) yaklaşığı.
        """
        if not b > a:
            raise ValueError("b > a olmalı")
        nx = max(1, round((b - a) / dx))
        dx = (b - a) / nx
        xc: FloatArray = np.asarray(a + (np.arange(nx) + 0.5) * dx, dtype=np.float64)
        if oversample > 1:
            off = (np.arange(oversample) + 0.5) / oversample - 0.5
            fv = np.min(np.asarray(f(xc[:, None] + off[None, :] * dx), dtype=np.float64), axis=1)
        else:
            fv = np.asarray(f(xc), dtype=float)
        if np.any(fv < 0):
            raise ValueError("f negatif olmayan olmalı")
        dy = dx if dy is None else dy
        top = float(np.max(fv)) if ymax is None else ymax
        ny = max(1, math.ceil(top / dy) + 1)
        yc = (np.arange(ny) + 0.5) * dy
        mask = yc[:, None] < fv[None, :]
        return cls(mask, GridSpec(a, 0.0, dx, dy, nx, ny))

    @classmethod
    def from_piecewise_linear(
        cls, xs: ArrayLike, ys: ArrayLike, *, dx: float, dy: float | None = None
    ) -> GridRegion:
        x = np.asarray(xs, float)
        y = np.asarray(ys, float)
        area = float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))
        reg = cls.from_function(lambda t: np.interp(t, x, y), x[0], x[-1], dx=dx, dy=dy)
        reg.exact_area = area
        return reg

    @classmethod
    def from_polygon(cls, geom: BaseGeometry, *, dx: float, dy: float | None = None) -> GridRegion:
        dy = dx if dy is None else dy
        minx, miny, maxx, maxy = geom.bounds
        nx = max(1, round((maxx - minx) / dx))
        ny = max(1, round((maxy - miny) / dy))
        dx, dy = (maxx - minx) / nx, (maxy - miny) / ny
        spec = GridSpec(minx, miny, dx, dy, nx, ny)
        xc, yc = spec.centers()
        X, Y = np.meshgrid(xc, yc)
        mask = shapely.contains_xy(geom, X, Y)
        return cls(mask, spec, exact_area=float(geom.area))

    # ------------------------------------------------------------------ temel büyüklükler
    @property
    def area(self) -> float:
        return float(self.mask.sum()) * self.spec.cell_area

    def boundary_distance(self) -> FloatArray:
        """d(p) ≈ dist(p, Ω^c): EDT − h/2 (dışa bir piksel dolgu ile)."""
        if self._dist is None:
            padded = np.pad(self.mask, 1, constant_values=False)
            self._dist = corrected_edt(padded, self.spec)[1:-1, 1:-1]
        return self._dist

    def eroded(self, eps: float) -> BoolArray:
        return self.mask & (self.boundary_distance() >= eps)

    def _seed_pixels(self, seeds: ArrayLike) -> tuple[IntArray, IntArray]:
        pts = as_points(seeds)
        i, j = self.spec.index_of(pts)
        inside = (i >= 0) & (i < self.spec.ny) & (j >= 0) & (j < self.spec.nx)
        ok = inside.copy()
        ok[inside] = self.mask[i[inside], j[inside]]
        if not np.all(ok):
            raise ValueError(f"Çekirdekler Ω_h içinde olmalı; dışarıdakiler: {pts[~ok].tolist()}")
        return i, j

    def _dilate(self, C: BoolArray, eps: float) -> BoolArray:
        if not C.any():
            return np.zeros_like(C)
        # dist(x, C_gerçek) ≈ dist(x, C_h) − yarım adım  ⇒  A: düzeltilmiş uzaklık < ε
        return self.mask & (corrected_edt(~C, self.spec) < eps)

    # ------------------------------------------------------------------ ana giriş
    def flow(
        self,
        eps: float,
        seeds: ArrayLike,
        *,
        graph: GraphMethod = "kdtree",
        warn: bool = True,
    ) -> GridFlowResult:
        eps = check_eps(eps)
        notes = check_resolution(eps, self.spec, warn=warn)
        si, sj = self._seed_pixels(seeds)
        E = self.eroded(eps)
        labels, n = ndimage.label(E, structure=np.ones((3, 3), bool))
        labels = labels.astype(np.int32)
        active = E[si, sj]
        seeded = {int(v) for v in labels[si[active], sj[active]]}

        edges, near, used = component_graph(E, labels, n, self.spec, eps, graph)
        reached: set[int] = set()
        if seeded:
            if edges:
                ea = np.array([k[0] for k in edges]) - 1
                eb = np.array([k[1] for k in edges]) - 1
                adj = coo_matrix((np.ones(ea.size), (ea, eb)), shape=(n, n))
                _, comp = connected_components(adj, directed=False)
                good = {int(comp[s - 1]) for s in seeded}
                reached = {k + 1 for k in range(n) if int(comp[k]) in good}
            else:
                reached = set(seeded)
        for (p, q), d in near.items():
            if d < eps + 2.0 * self.spec.h and (p in reached) != (q in reached):
                notes.append(
                    f"bileşen {p}–{q} uzaklığı {d:.6g}, ε = {eps:.6g}: kenar kararı ±2h içinde"
                )
        for (p, q), d in edges.items():
            if d > eps - 2.0 * self.spec.h:
                notes.append(f"bileşen {p}–{q} uzaklığı {d:.6g} < ε ama ±2h içinde (atlama)")
        if warn and any("±2h" in s for s in notes):
            warnings.warn(
                "; ".join(s for s in notes if "±2h" in s), BorderlineWarning, stacklevel=2
            )

        lut = np.zeros(n + 1, bool)
        lut[list(reached)] = True
        C = lut[labels]
        A = self._dilate(C, eps)
        area_omega = self.area
        return GridFlowResult(
            eps=eps,
            spec=self.spec,
            omega=self.mask,
            eroded=E,
            labels=labels,
            n_components=int(n),
            seeded_labels=frozenset(seeded),
            reached_labels=frozenset(reached),
            edges=tuple((p, q, d) for (p, q), d in sorted(edges.items())),
            C_inf=C,
            A_inf=A,
            area_omega=area_omega,
            area_A=float(A.sum()) * self.spec.cell_area,
            seed_active=active,
            graph_method=used,
            notes=tuple(notes),
        )

    def chain_levels(
        self, eps: float, seeds: ArrayLike, *, max_steps: int = 100_000
    ) -> list[BoolArray]:
        """C₀ ⊂ C₁ ⊂ … ⊂ C_n = C_∞ (son eleman sabit noktadır)."""
        eps = check_eps(eps)
        check_resolution(eps, self.spec, warn=False)
        si, sj = self._seed_pixels(seeds)
        E = self.eroded(eps)
        C = np.zeros_like(E)
        C[si, sj] = E[si, sj]
        levels = [C]
        r = strict_radius(eps)
        for _ in range(max_steps):
            if not C.any():
                break
            dC = ndimage.distance_transform_edt(~C, sampling=(self.spec.dy, self.spec.dx))
            nxt = E & (dC <= r)
            if np.array_equal(nxt, C):
                break
            C = nxt
            levels.append(C)
        return levels
