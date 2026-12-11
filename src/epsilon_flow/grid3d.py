"""3B ızgara motoru: f : [a, b] × [c, d] → [0, ∞) yüzeyinin altındaki Ω = int G_f ⊂ ℝ³.

2B motorla (`grid.py`) aynı ayrık semantik, 3B'ye taşınmış:

* d(p)  = EDT₃(Ω_h)(p) − yarım adım,  E = {p ∈ Ω_h : d(p) ≥ ε}        (Ω₋ε)
* E'nin 26-bağlantılı bileşenleri kendi içinde ε-zincirlidir (√3·h < ε denetlenir).
* Bileşenler arası kenar ⇔ sınır vokselleri arasında ‖p − q‖ < ε (KD-Tree referansı ya da
  numba 3B uzamsal hash; aynı tamsayı-ofset formülü ⇒ bit düzeyinde aynı sonuç).
* C_∞ = çekirdekli bileşenlerden graf üzerinde erişilebilenler; A = {dist(·, C_∞) − ½h < ε}.

Dizi biçimi (nz, ny, nx); voksel (k, i, j) merkezi (x0 + (j+½)dx, y0 + (i+½)dy, z0 + (k+½)dz).
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .core import BoolArray, FloatArray, ResolutionWarning, as_points3, check_eps
from .grid import STRICT_REL

GraphMethod3D = Literal["kdtree", "hash", "auto"]
IntArray = NDArray[np.int64]
MIN_RATIO_WARN_3D = 10.0


@dataclass(frozen=True)
class GridSpec3D:
    x0: float
    y0: float
    z0: float
    dx: float
    dy: float
    dz: float
    nx: int
    ny: int
    nz: int

    @property
    def shape(self) -> tuple[int, int, int]:
        return (self.nz, self.ny, self.nx)

    @property
    def spacing(self) -> tuple[float, float, float]:
        """(dz, dy, dx) — dizi eksen sırası."""
        return (self.dz, self.dy, self.dx)

    @property
    def h(self) -> float:
        return max(self.dx, self.dy, self.dz)

    @property
    def cell_volume(self) -> float:
        return self.dx * self.dy * self.dz

    def index_of(self, pts: FloatArray) -> tuple[IntArray, IntArray, IntArray]:
        j = np.floor((pts[:, 0] - self.x0) / self.dx).astype(np.int64)
        i = np.floor((pts[:, 1] - self.y0) / self.dy).astype(np.int64)
        k = np.floor((pts[:, 2] - self.z0) / self.dz).astype(np.int64)
        return k, i, j


@dataclass(frozen=True)
class GridFlowResult3D:
    eps: float
    spec: GridSpec3D
    omega: BoolArray
    eroded: BoolArray
    labels: NDArray[np.int32]
    n_components: int
    seeded_labels: frozenset[int]
    reached_labels: frozenset[int]
    edges: tuple[tuple[int, int, float], ...]
    C_inf: BoolArray
    A_inf: BoolArray
    volume_omega: float
    volume_A: float
    seed_active: BoolArray
    graph_method: str
    notes: tuple[str, ...] = field(default=())

    @property
    def error(self) -> float:
        return self.volume_omega - self.volume_A


def corrected_edt3d(inside: BoolArray, spec: GridSpec3D) -> FloatArray:
    """En yakın dış voksel merkezine EDT, eksi yöne bağlı yarım adım ½ Σ u_i² h_i."""
    sampling = spec.spacing
    if spec.dx == spec.dy == spec.dz:
        d = ndimage.distance_transform_edt(inside, sampling=sampling)
        return np.asarray(d, dtype=np.float64) - 0.5 * spec.dx
    d, idx = ndimage.distance_transform_edt(inside, sampling=sampling, return_indices=True)
    grid = np.indices(inside.shape)
    v = [(idx[a] - grid[a]) * sampling[a] for a in range(3)]
    r2 = np.maximum(sum(c * c for c in v), 1e-300)
    half = 0.5 * sum(v[a] * v[a] * sampling[a] for a in range(3)) / r2
    return np.asarray(d, dtype=np.float64) - np.where(inside, half, 0.0)


def check_resolution3d(eps: float, spec: GridSpec3D, *, warn: bool = True) -> list[str]:
    if eps <= math.sqrt(3.0) * spec.h * (1 + 1e-9):
        raise ValueError(
            f"ε = {eps:.4g} ≤ √3·h = {math.sqrt(3) * spec.h:.4g}: 26-bağlantılı bileşenler "
            "ε-zincirli değil; ızgarayı inceltin."
        )
    notes = []
    if eps / spec.h < MIN_RATIO_WARN_3D:
        notes.append(
            f"ε/h = {eps / spec.h:.1f} < {MIN_RATIO_WARN_3D:g}: 3B ayrıklaştırma hatası büyük"
        )
    if warn and notes:
        warnings.warn("; ".join(notes), ResolutionWarning, stacklevel=3)
    return notes


def _boundary_voxels(E: BoolArray) -> tuple[IntArray, IntArray, IntArray]:
    inner = ndimage.binary_erosion(E, structure=np.ones((3, 3, 3), bool), border_value=0)
    kk, ii, jj = np.nonzero(E & ~inner)
    return kk.astype(np.int64), ii.astype(np.int64), jj.astype(np.int64)


def _pairs_kdtree3d(
    kk: IntArray, ii: IntArray, jj: IntArray, lab: IntArray, spec: GridSpec3D, radius: float
) -> tuple[IntArray, IntArray, FloatArray]:
    empty = np.empty(0, np.int64)
    if kk.size < 2:
        return empty, empty, np.empty(0)
    dz, dy, dx = spec.spacing
    tree = cKDTree(np.column_stack([jj * dx, ii * dy, kk * dz]))
    pairs = tree.query_pairs(r=radius * (1 + 1e-9) + 1e-300, output_type="ndarray")
    if pairs.size == 0:
        return empty, empty, np.empty(0)
    a, b = pairs[:, 0], pairs[:, 1]
    keep = lab[a] != lab[b]
    a, b = a[keep], b[keep]
    d2 = (
        ((kk[a] - kk[b]).astype(np.float64) * dz) ** 2
        + ((ii[a] - ii[b]).astype(np.float64) * dy) ** 2
        + ((jj[a] - jj[b]).astype(np.float64) * dx) ** 2
    )
    ok = d2 <= radius * radius
    return a[ok], b[ok], d2[ok]


def component_graph3d(
    E: BoolArray,
    labels: NDArray[np.int32],
    n: int,
    spec: GridSpec3D,
    eps: float,
    method: GraphMethod3D = "auto",
) -> tuple[dict[tuple[int, int], float], str]:
    """Ω₋ε bileşenleri arasındaki ε-kenarları (en kısa uzaklıklarıyla) ve kullanılan yöntem."""
    if n <= 1:
        return {}, "none"
    from . import _numba_kernels as nk

    if method == "auto":
        method = "hash" if nk.available() else "kdtree"
    r = eps * (1.0 - STRICT_REL)
    if method == "hash":
        kk, ii, jj = nk.boundary_pixels3d(np.ascontiguousarray(E))
        lab = labels[kk, ii, jj].astype(np.int64)
        a, b, d2 = nk.cross_pairs_hash3d(kk, ii, jj, lab, spec.spacing, r)
    elif method == "kdtree":
        kk, ii, jj = _boundary_voxels(E)
        lab = labels[kk, ii, jj].astype(np.int64)
        a, b, d2 = _pairs_kdtree3d(kk, ii, jj, lab, spec, r)
    else:
        raise ValueError(f"bilinmeyen yöntem: {method}")
    edges: dict[tuple[int, int], float] = {}
    for p, q, v in zip(lab[a], lab[b], d2, strict=True):
        key = (int(min(p, q)), int(max(p, q)))
        dist = math.sqrt(float(v))
        if key not in edges or dist < edges[key]:
            edges[key] = dist
    return edges, method


class GridRegion3D:
    """Ω'nın voksel maskesi + EDT önbelleği."""

    def __init__(self, mask: BoolArray, spec: GridSpec3D, *, exact_volume: float | None = None):
        mask = np.asarray(mask, dtype=bool)
        if mask.shape != spec.shape:
            raise ValueError("maske biçimi (nz, ny, nx) olmalı")
        self.mask = mask
        self.spec = spec
        self.exact_volume = exact_volume
        self._dist: FloatArray | None = None

    @classmethod
    def from_function(
        cls,
        f: Callable[[FloatArray, FloatArray], ArrayLike],
        a: float,
        b: float,
        c: float,
        d: float,
        *,
        h: float,
        zmax: float | None = None,
    ) -> GridRegion3D:
        """Ω = {(x, y, z) : a < x < b, c < y < d, 0 < z < f(x, y)} (sürekli f için f₊ = f)."""
        nx = max(1, round((b - a) / h))
        ny = max(1, round((d - c) / h))
        dx, dy = (b - a) / nx, (d - c) / ny
        xc = a + (np.arange(nx) + 0.5) * dx
        yc = c + (np.arange(ny) + 0.5) * dy
        X, Y = np.meshgrid(xc, yc)
        F = np.asarray(f(X, Y), dtype=np.float64)
        if np.any(F < 0):
            raise ValueError("f negatif olmayan olmalı")
        top = float(np.max(F)) if zmax is None else zmax
        nz = max(1, round(top / h))
        dz = top / nz
        zc = (np.arange(nz) + 0.5) * dz
        mask = zc[:, None, None] < F[None, :, :]
        return cls(mask, GridSpec3D(a, c, 0.0, dx, dy, dz, nx, ny, nz))

    @classmethod
    def box(cls, w: float, d: float, height: float, *, h: float) -> GridRegion3D:
        """f ≡ height, [0, w] × [0, d] (dikdörtgenler prizması)."""
        reg = cls.from_function(lambda X, Y: np.full_like(X, height), 0.0, w, 0.0, d, h=h)
        reg.exact_volume = w * d * height
        return reg

    @classmethod
    def from_mask(cls, mask: BoolArray, spec: GridSpec3D) -> GridRegion3D:
        return cls(mask, spec)

    @property
    def volume(self) -> float:
        return float(self.mask.sum()) * self.spec.cell_volume

    def boundary_distance(self) -> FloatArray:
        if self._dist is None:
            padded = np.pad(self.mask, 1, constant_values=False)
            self._dist = corrected_edt3d(padded, self.spec)[1:-1, 1:-1, 1:-1]
        return self._dist

    def eroded(self, eps: float) -> BoolArray:
        return self.mask & (self.boundary_distance() >= eps)

    def _seed_voxels(self, seeds: ArrayLike) -> tuple[IntArray, IntArray, IntArray]:
        pts = as_points3(seeds)
        k, i, j = self.spec.index_of(pts)
        nz, ny, nx = self.spec.shape
        inside = (k >= 0) & (k < nz) & (i >= 0) & (i < ny) & (j >= 0) & (j < nx)
        ok = inside.copy()
        ok[inside] = self.mask[k[inside], i[inside], j[inside]]
        if not np.all(ok):
            raise ValueError(f"Çekirdekler Ω_h içinde olmalı; dışarıdakiler: {pts[~ok].tolist()}")
        return k, i, j

    def flow(
        self, eps: float, seeds: ArrayLike, *, graph: GraphMethod3D = "kdtree", warn: bool = True
    ) -> GridFlowResult3D:
        eps = check_eps(eps)
        notes = check_resolution3d(eps, self.spec, warn=warn)
        sk, si, sj = self._seed_voxels(seeds)
        E = self.eroded(eps)
        labels_raw, n = ndimage.label(E, structure=np.ones((3, 3, 3), bool))
        labels = np.asarray(labels_raw, dtype=np.int32)
        active = E[sk, si, sj]
        seeded = {int(v) for v in labels[sk[active], si[active], sj[active]]}
        edges, used = component_graph3d(E, labels, int(n), self.spec, eps, graph)
        reached: set[int] = set()
        if seeded:
            if edges:
                ea = np.array([p for p, _ in edges]) - 1
                eb = np.array([q for _, q in edges]) - 1
                adj = coo_matrix((np.ones(ea.size), (ea, eb)), shape=(n, n))
                _, comp = connected_components(adj, directed=False)
                good = {int(comp[s - 1]) for s in seeded}
                reached = {k + 1 for k in range(int(n)) if int(comp[k]) in good}
            else:
                reached = set(seeded)
        lut = np.zeros(int(n) + 1, bool)
        lut[list(reached)] = True
        C = lut[labels]
        A = self.mask & (corrected_edt3d(~C, self.spec) < eps) if C.any() else np.zeros_like(C)
        return GridFlowResult3D(
            eps=eps,
            spec=self.spec,
            omega=self.mask,
            eroded=E,
            labels=labels,
            n_components=int(n),
            seeded_labels=frozenset(seeded),
            reached_labels=frozenset(reached),
            edges=tuple((p, q, dd) for (p, q), dd in sorted(edges.items())),
            C_inf=C,
            A_inf=A,
            volume_omega=self.volume,
            volume_A=float(A.sum()) * self.spec.cell_volume,
            seed_active=active,
            graph_method=used,
            notes=tuple(notes),
        )


def tunnel_rooms(
    room: float, tunnel_width: float, tunnel_length: float, *, h: float
) -> GridRegion3D:
    """İki küp oda (kenar ``room``) + kare kesitli tünel (kenar w, uzunluk L), x ekseni boyunca.

    Tünel ağzının iki yanındaki Ω₋ε parçaları arası uzaklık L + 2√(ε² − w²/4) (2B koridorla
    aynı; en yakın ağız noktaları kare kenarlarının ortalarıdır).
    """
    total = 2 * room + tunnel_length
    nx = max(1, round(total / h))
    ny = nz = max(1, round(room / h))
    dx, dy, dz = total / nx, room / ny, room / nz
    xc = (np.arange(nx) + 0.5) * dx
    yc = (np.arange(ny) + 0.5) * dy
    zc = (np.arange(nz) + 0.5) * dz
    Z, Y, X = np.meshgrid(zc, yc, xc, indexing="ij")
    in_rooms = (room > X) | (room + tunnel_length < X)
    c = room / 2
    in_tunnel = (np.abs(Y - c) < tunnel_width / 2) & (np.abs(Z - c) < tunnel_width / 2)
    mask = in_rooms | in_tunnel
    return GridRegion3D(mask, GridSpec3D(0.0, 0.0, 0.0, dx, dy, dz, nx, ny, nz))
