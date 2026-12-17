"""Grafik altı bölgeler için 1B indirgeme ("umbra" motoru).

Ω = {(x, y) : a < x < b, 0 < y < f(x)} dikey olarak konvekstir; Ω₋ε de öyledir:

    Ω₋ε = {(x, y) : x ∈ J_ε,  ε ≤ y ≤ h_ε(x)},   J_ε = {x : (x, ε) ∈ Ω₋ε}.

Sonuçlar (kanıtlar docs/acik_sorular.md, §1):

* Ω₋ε'nin bağlantılı bileşenleri J_ε'nin (kapalı) aralıklarıyla birebir eşleşir.
* İki bileşen arasındaki uzaklık, aralıkları arasındaki **yatay boşluğa** eşittir
  (en yakın noktalar y = ε tabanındadır).
* Dolayısıyla ε-graf: ardışık aralıklar ⇔ boşluk < ε. Ardışık olmayan aralıklar arası uzaklık
  aradaki her boşluktan büyük olduğundan başka kenar yoktur.

Parçalı doğrusal f için J_ε, grafiğin her doğru parçasının açık ε-stadyumunun y = ε doğrusuyla
kesişiminden kapalı formda hesaplanır: yaklaşıklık (quad_segs) yoktur.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import ArrayLike

from .core import (
    BoolArray,
    BorderlineWarning,
    FloatArray,
    as_points,
    check_eps,
    validate_piecewise_linear,
)

_EMPTY_LO = np.inf
_EMPTY_HI = -np.inf


# --------------------------------------------------------------------------- geometri çekirdeği
def _linear_interval(
    a: FloatArray, b: FloatArray, lo: FloatArray | float, hi: FloatArray | float
) -> tuple[FloatArray, FloatArray]:
    """{u : lo < a·u + b < hi} açık aralığı (boşsa (inf, −inf)); a = 0 durumu dahil."""
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    lo_arr = np.broadcast_to(np.asarray(lo, float), a.shape)
    hi_arr = np.broadcast_to(np.asarray(hi, float), a.shape)
    out_lo = np.full(a.shape, _EMPTY_LO)
    out_hi = np.full(a.shape, _EMPTY_HI)
    pos, neg, zero = a > 0, a < 0, a == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        out_lo[pos] = (lo_arr[pos] - b[pos]) / a[pos]
        out_hi[pos] = (hi_arr[pos] - b[pos]) / a[pos]
        out_lo[neg] = (hi_arr[neg] - b[neg]) / a[neg]
        out_hi[neg] = (lo_arr[neg] - b[neg]) / a[neg]
    inside = zero & (lo_arr < b) & (b < hi_arr)
    out_lo[inside] = -np.inf
    out_hi[inside] = np.inf
    return out_lo, out_hi


def _stadium_on_horizontal(
    px: FloatArray, py: FloatArray, dx: FloatArray, dy: FloatArray, eps: float, c: FloatArray
) -> tuple[FloatArray, FloatArray]:
    """Açık stadyum {z : dist(z, [P, P+d]) < ε} ∩ {y = c} → u-aralığı (u = x).

    Stadyum = disk(P) ∪ disk(Q) ∪ açık dikdörtgen; konveks olduğu için kesişim tek aralıktır ve
    üç parçanın kesişimlerinin konveks zarfına eşittir.
    """
    px, py, dx, dy, c = np.broadcast_arrays(px, py, dx, dy, c)
    los, his = [], []
    for cx, cy in ((px, py), (px + dx, py + dy)):
        r2 = eps * eps - (cy - c) ** 2
        ok = r2 > 0
        r = np.sqrt(np.where(ok, r2, 0.0))
        los.append(np.where(ok, cx - r, _EMPTY_LO))
        his.append(np.where(ok, cx + r, _EMPTY_HI))
    l2 = dx * dx + dy * dy
    length = np.sqrt(l2)
    # 0 < (u − px)·dx + (c − py)·dy < L²
    t_lo, t_hi = _linear_interval(dx, -px * dx + (c - py) * dy, 0.0, l2)
    # −εL < dx·(c − py) − dy·(u − px) < εL
    n_lo, n_hi = _linear_interval(-dy, dx * (c - py) + dy * px, -eps * length, eps * length)
    r_lo, r_hi = np.maximum(t_lo, n_lo), np.minimum(t_hi, n_hi)
    ok = r_lo < r_hi
    los.append(np.where(ok, r_lo, _EMPTY_LO))
    his.append(np.where(ok, r_hi, _EMPTY_HI))
    return np.min(np.stack(los), axis=0), np.max(np.stack(his), axis=0)


def _segments(xs: FloatArray, ys: FloatArray) -> tuple[FloatArray, ...]:
    return xs[:-1], ys[:-1], np.diff(xs), np.diff(ys)


def point_polyline_distance(points: ArrayLike, xs: FloatArray, ys: FloatArray) -> FloatArray:
    """Noktaların (x_i, f(x_i)) çoklu çizgisine (f'nin grafiği) uzaklığı."""
    pts = as_points(points)
    px, py, dx, dy = _segments(xs, ys)
    qx = pts[:, 0][:, None] - px[None, :]
    qy = pts[:, 1][:, None] - py[None, :]
    l2 = dx * dx + dy * dy
    t = np.clip((qx * dx + qy * dy) / l2, 0.0, 1.0)
    distances: FloatArray = np.sqrt(((qx - t * dx) ** 2 + (qy - t * dy) ** 2).min(axis=1))
    return distances


# --------------------------------------------------------------------------- J_ε ve h_ε
def blocked_intervals(xs: FloatArray, ys: FloatArray, eps: float) -> FloatArray:
    """(x, ε) noktasının Ω₋ε dışında kaldığı x'lerin açık aralıkları (birleştirilmemiş)."""
    px, py, dx, dy = _segments(xs, ys)
    lo, hi = _stadium_on_horizontal(px, py, dx, dy, eps, np.full_like(px, eps))
    keep = lo < hi
    out = [np.column_stack([lo[keep], hi[keep]])]
    # f ≡ 0 olan parçalar: üstlerinde sütun boştur (grafiğe uzaklık tam ε olsa da).
    zero = (ys[:-1] == 0) & (ys[1:] == 0)
    if np.any(zero):
        out.append(np.column_stack([xs[:-1][zero], xs[1:][zero]]))
    return np.concatenate(out, axis=0)


def j_intervals(xs: ArrayLike, ys: ArrayLike, eps: float) -> FloatArray:
    """J_ε'yi ayrık kapalı aralıklar [l_k, r_k] (artan sırada) olarak döndür.

    Tek noktalı aralıklar (l = r) meşrudur: Ω₋ε kapalıdır ve alt-boyutlu parçalar içerebilir.
    """
    x, y = validate_piecewise_linear(xs, ys)
    eps = check_eps(eps)
    d_lo, d_hi = x[0] + eps, x[-1] - eps
    if d_lo > d_hi:
        return np.empty((0, 2))
    blocked = blocked_intervals(x, y, eps)
    blocked = blocked[np.argsort(blocked[:, 0], kind="stable")]
    pieces: list[tuple[float, float]] = []
    cur = d_lo
    for lo, hi in blocked:
        if cur > d_hi:
            break
        if lo >= cur:
            pieces.append((cur, min(lo, d_hi)))
        cur = max(cur, hi)
    if cur <= d_hi:
        pieces.append((cur, d_hi))
    return np.array(pieces, dtype=float).reshape(-1, 2)


def h_eps(xs: ArrayLike, ys: ArrayLike, eps: float, x_eval: ArrayLike) -> FloatArray:
    """Ω₋ε'nin üst sınırı h_ε(x); sütun boşsa NaN.

    Sütun {y ≥ ε} eksi açık stadyum aralıklarıdır ve (dikey konvekslik gereği) [ε, h] biçimindedir:
    h = min{lo_e : hi_e > ε}; h < ε ise sütun boştur.
    """
    x, y = validate_piecewise_linear(xs, ys)
    eps = check_eps(eps)
    xe = np.atleast_1d(np.asarray(x_eval, dtype=float))
    px, py, dx, dy = _segments(x, y)
    out = np.full(xe.shape, np.nan)
    chunk = max(1, 4_000_000 // max(1, px.size))
    for s in range(0, xe.size, chunk):
        xc = xe[s : s + chunk]
        # Dikey doğru x = X: koordinatları değiştirip yatay durumu kullan.
        lo, hi = _stadium_on_horizontal(
            py[:, None], px[:, None], dy[:, None], dx[:, None], eps, xc[None, :]
        )
        lo = np.where(hi > eps, lo, np.inf)
        out[s : s + chunk] = lo.min(axis=0)
    fx = np.interp(xe, x, y)
    bad = (out < eps) | (xe < x[0] + eps) | (xe > x[-1] - eps) | (fx <= 0)
    out[bad] = np.nan
    return out


# --------------------------------------------------------------------------- erişilebilirlik
@dataclass(frozen=True)
class ReachInfo:
    """Kesin 1B erişilebilirlik sonucu."""

    eps: float
    intervals: FloatArray  # (k, 2): J_ε'nin aralıkları
    gaps: FloatArray  # (k−1,): ardışık aralıklar arası boşluk = bileşenler arası uzaklık
    links: BoolArray  # gaps < ε
    seeded: BoolArray  # (k,)
    reached: BoolArray  # (k,)
    seed_depth: FloatArray  # (m,): dist(s, ∂Ω)
    seed_active: BoolArray  # (m,): s ∈ Ω₋ε  ⇔  depth ≥ ε
    borderline: tuple[str, ...] = field(default=())

    @property
    def reached_intervals(self) -> FloatArray:
        return self.intervals[self.reached]

    @property
    def n_components(self) -> int:
        return int(self.intervals.shape[0])


def seed_depths(xs: FloatArray, ys: FloatArray, seeds: ArrayLike) -> FloatArray:
    """dist(s, Ω^c) = min(s_x − a, b − s_x, s_y, dist(s, grafik)); s ∈ Ω olmalı."""
    pts = as_points(seeds)
    sx, sy = pts[:, 0], pts[:, 1]
    fs = np.interp(sx, xs, ys)
    inside = (sx > xs[0]) & (sx < xs[-1]) & (sy > 0) & (sy < fs)
    if not np.all(inside):
        bad = pts[~inside]
        raise ValueError(f"Çekirdekler Ω içinde olmalı (S ⊂ Ω); dışarıdakiler: {bad.tolist()}")
    d_graph = point_polyline_distance(pts, xs, ys)
    depths: FloatArray = np.min(np.stack([sx - xs[0], xs[-1] - sx, sy, d_graph]), axis=0)
    return depths


def reach(
    xs: ArrayLike,
    ys: ArrayLike,
    eps: float,
    seeds: ArrayLike,
    *,
    tol: float | None = None,
    warn: bool = True,
) -> ReachInfo:
    """C_∞^ε'nin x-izdüşümünü kesin olarak hesapla."""
    x, y = validate_piecewise_linear(xs, ys)
    eps = check_eps(eps)
    pts = as_points(seeds)
    scale = max(1.0, float(x[-1] - x[0]), float(np.max(y)))
    tol = 1e-11 * scale if tol is None else float(tol)

    iv = j_intervals(x, y, eps)
    gaps = iv[1:, 0] - iv[:-1, 1] if len(iv) > 1 else np.empty(0)
    links = gaps < eps
    notes: list[str] = []
    for i in np.flatnonzero(np.abs(gaps - eps) <= tol):
        notes.append(f"boşluk[{i}] = {gaps[i]:.15g} ≈ ε (ε-kenarı kararı sınırda)")

    depth = seed_depths(x, y, pts)
    active = depth >= eps - tol  # tolerans içi: aktif + uyarı
    for i in np.flatnonzero(np.abs(depth - eps) <= tol):
        notes.append(f"çekirdek[{i}] derinliği {depth[i]:.15g} ≈ ε (C₀ üyeliği sınırda)")

    seeded = np.zeros(len(iv), dtype=bool)
    for sx in pts[active, 0]:
        hit = np.flatnonzero((iv[:, 0] - tol <= sx) & (sx <= iv[:, 1] + tol))
        if hit.size == 0:  # yalnızca yuvarlama hatasıyla olabilir
            hit = np.array([int(np.argmin(np.abs(iv.mean(axis=1) - sx)))]) if len(iv) else hit
            notes.append(f"aktif çekirdek x={sx:.15g} hiçbir J-aralığında değil (yuvarlama)")
        seeded[hit] = True

    cluster = np.concatenate([[0], np.cumsum(~links)]) if len(iv) else np.empty(0, dtype=int)
    reached_clusters = np.unique(cluster[seeded])
    reached = np.isin(cluster, reached_clusters)

    if warn and notes:
        warnings.warn("; ".join(notes), BorderlineWarning, stacklevel=2)
    return ReachInfo(
        eps=eps,
        intervals=iv,
        gaps=gaps,
        links=links,
        seeded=seeded,
        reached=reached,
        seed_depth=depth,
        seed_active=active,
        borderline=tuple(notes),
    )


def omega_area(xs: ArrayLike, ys: ArrayLike) -> float:
    """μ(Ω) = ∫ f (parçalı doğrusal f için kesin)."""
    x, y = validate_piecewise_linear(xs, ys)
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


# --------------------------------------------------------------------------- örneklenmiş f motoru
@dataclass(frozen=True)
class SampledFlowResult:
    """Eşit aralıklı örneklenmiş f için 1B motorun sonucu (Lemma A indirgemesi)."""

    eps: float
    x: FloatArray
    f: FloatArray
    h: FloatArray  # Ω₋ε üst sınırı; sütun boşsa NaN
    runs: FloatArray  # (k, 2): J_ε'nin örnek aralıkları [x_l, x_r]
    gaps: FloatArray
    reached_runs: BoolArray
    top: FloatArray  # A sütununun üstü (−inf: örtülmüyor)
    bottom: FloatArray  # A sütununun altı
    area_omega: float
    area_A: float

    @property
    def error(self) -> float:
        return self.area_omega - self.area_A

    @property
    def n_components(self) -> int:
        return int(self.runs.shape[0])


def sampled_flow(
    x: ArrayLike, f: ArrayLike, eps: float, seeds: ArrayLike | None = None
) -> SampledFlowResult:
    """Örneklenmiş (eşit aralıklı) f üzerinde Tanım 1: J_ε, ε-sıçramaları, A sütunları.

    Hem μ(Ω) hem μ(A) aynı dikdörtgen kuralıyla toplanır (tutarlı fark). ``seeds`` verilmezse
    J_ε'nin tüm aralıkları ulaşılmış sayılır (yani min f ≥ 2ε iken A = açma). Karmaşıklık
    O(n·ε/dx); numba varsa derlenmiş çekirdekler kullanılır.
    """
    from . import _numba_kernels as nk

    xv = np.ascontiguousarray(np.asarray(x, dtype=np.float64))
    fv = np.ascontiguousarray(np.asarray(f, dtype=np.float64))
    eps = check_eps(eps)
    dx = float(xv[1] - xv[0])
    if not np.allclose(np.diff(xv), dx, rtol=1e-9, atol=0):
        raise ValueError("x eşit aralıklı olmalı")
    if eps <= 2 * dx:
        raise ValueError("ε ≥ 2·dx olmalı")
    h = np.asarray(nk.erode1d(fv, dx, eps), dtype=np.float64)
    inside = h >= eps
    # J_ε'nin aralıkları (ardışık örnek koşuları)
    edges = np.diff(np.concatenate([[0], inside.astype(np.int8), [0]]))
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1) - 1
    runs = np.column_stack([xv[starts], xv[ends]]) if starts.size else np.empty((0, 2))
    gaps = runs[1:, 0] - runs[:-1, 1] if len(runs) > 1 else np.empty(0)
    links = gaps < eps
    if seeds is None:
        seeded = np.ones(len(runs), bool)
    else:
        pts = as_points(seeds)
        seeded = np.zeros(len(runs), bool)
        for sx, sy in pts:
            i = int(np.clip(round((sx - xv[0]) / dx), 0, xv.size - 1))
            if inside[i] and eps <= sy <= h[i]:
                seeded |= (runs[:, 0] <= xv[i]) & (xv[i] <= runs[:, 1])
    cluster = np.concatenate([[0], np.cumsum(~links)]) if len(runs) else np.empty(0, int)
    reached_runs = np.isin(cluster, np.unique(cluster[seeded]))
    reached = np.zeros(xv.size, bool)
    for (s, e), ok in zip(zip(starts, ends, strict=True), reached_runs, strict=True):
        if ok:
            reached[s : e + 1] = True
    top = np.asarray(nk.dilate1d(np.where(inside, h, -np.inf), reached, dx, eps), np.float64)
    # alt sınır: ε − √(ε² − d_R²), d_R = ulaşılmış örneğe uzaklık
    idx = np.flatnonzero(reached)
    if idx.size:
        pos = np.searchsorted(idx, np.arange(xv.size))
        left = idx[np.clip(pos - 1, 0, idx.size - 1)]
        right = idx[np.clip(pos, 0, idx.size - 1)]
        d = np.minimum(np.abs(xv - xv[left]), np.abs(xv - xv[right]))
        bottom = np.where(d < eps, eps - np.sqrt(np.maximum(eps**2 - d**2, 0.0)), np.inf)
    else:
        bottom = np.full(xv.size, np.inf)
    cover = np.clip(np.minimum(top, fv) - bottom, 0.0, None)
    cover[~np.isfinite(cover)] = 0.0
    return SampledFlowResult(
        eps=eps,
        x=xv,
        f=fv,
        h=np.where(inside, h, np.nan),
        runs=runs,
        gaps=gaps,
        reached_runs=reached_runs,
        top=top,
        bottom=bottom,
        area_omega=float(np.sum(fv) * dx),
        area_A=float(np.sum(cover) * dx),
    )


def oscillation_integral(f: ArrayLike, dx: float, r: float) -> float:
    """V_f(r) = ∫ osc_{[u−r, u+r]} f du (Tricot varyasyon yöntemi), kayan max − min ile."""
    from scipy.ndimage import maximum_filter1d, minimum_filter1d

    fv = np.asarray(f, dtype=np.float64)
    size = 2 * max(1, round(r / dx)) + 1
    osc = maximum_filter1d(fv, size, mode="nearest") - minimum_filter1d(fv, size, mode="nearest")
    return float(np.sum(osc) * dx)
