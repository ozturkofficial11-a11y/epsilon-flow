"""numba çekirdekleri: uzamsal hash ile ε-komşu sınır pikseli çiftleri.

KD-Tree referansıyla **birebir** aynı çiftleri döndürür: uzaklık, tamsayı piksel ofsetlerinden
aynı formülle (di·dy)² + (dj·dx)² hesaplanır ve d² ≤ r² ile süzülür.

Hücre boyutu ≥ r olduğundan r içindeki her komşu 3×3 hücre bloğundadır. Noktalar hücre
anahtarına göre sıralanır; her nokta yalnızca kendisinden sonra gelen (sıralı indeks) noktalarla
karşılaştırılır, böylece her çift bir kez sayılır. İki geçiş: önce say, sonra doldur.
"""

from __future__ import annotations

import math

import numpy as np
from numpy.typing import NDArray

try:  # numba opsiyonel bağımlılıktır ([fast] ekstrası)
    import numba

    _HAVE_NUMBA = True
except ImportError:  # pragma: no cover
    numba = None  # type: ignore[assignment]
    _HAVE_NUMBA = False


def available() -> bool:
    return _HAVE_NUMBA


def _scan_impl(
    ci: NDArray[np.int64],
    cj: NDArray[np.int64],
    ii: NDArray[np.int64],
    jj: NDArray[np.int64],
    lab: NDArray[np.int64],
    dx: float,
    dy: float,
    r2: float,
    ukeys: NDArray[np.int64],
    starts: NDArray[np.int64],
    ncj: int,
    out_a: NDArray[np.int64],
    out_b: NDArray[np.int64],
    out_d2: NDArray[np.float64],
    fill: bool,
) -> int:
    n = ii.size
    count = 0
    nk = ukeys.size
    for p in range(n):
        for oi in range(-1, 2):
            for oj in range(-1, 2):
                key = (ci[p] + oi) * ncj + (cj[p] + oj)
                # ikili arama
                lo, hi = 0, nk
                while lo < hi:
                    mid = (lo + hi) // 2
                    if ukeys[mid] < key:
                        lo = mid + 1
                    else:
                        hi = mid
                if lo == nk or ukeys[lo] != key:
                    continue
                s, e = starts[lo], starts[lo + 1]
                for q in range(max(s, p + 1), e):
                    if lab[q] == lab[p]:
                        continue
                    di = float(ii[p] - ii[q])
                    dj = float(jj[p] - jj[q])
                    d2 = (di * dy) ** 2 + (dj * dx) ** 2
                    if d2 <= r2:
                        if fill:
                            out_a[count] = p
                            out_b[count] = q
                            out_d2[count] = d2
                        count += 1
    return count


_scan = numba.njit(cache=True, nogil=True)(_scan_impl) if _HAVE_NUMBA else _scan_impl


def cross_pairs_hash(
    ii: NDArray[np.int64],
    jj: NDArray[np.int64],
    lab: NDArray[np.int64],
    dx: float,
    dy: float,
    radius: float,
) -> tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.float64]]:
    """(a, b, d²): farklı etiketli, d ≤ radius olan sınır pikseli çiftleri (orijinal indeksler)."""
    empty_i = np.empty(0, np.int64)
    if ii.size < 2:
        return empty_i, empty_i, np.empty(0)
    cell_i = max(1, math.ceil(radius / dy))
    cell_j = max(1, math.ceil(radius / dx))
    ci = ii // cell_i + 1  # +1: komşu (−1) anahtarları negatif olmasın
    cj = jj // cell_j + 1
    ncj = int(np.max(cj)) + 2
    keys = ci * ncj + cj
    order = np.argsort(keys, kind="stable")
    ci, cj, ii_s, jj_s, lab_s, keys = (
        ci[order],
        cj[order],
        ii[order],
        jj[order],
        lab[order],
        keys[order],
    )
    ukeys, first = np.unique(keys, return_index=True)
    starts = np.append(first, keys.size).astype(np.int64)
    r2 = radius * radius
    dummy_i = np.empty(0, np.int64)
    dummy_f = np.empty(0, np.float64)
    m = _scan(
        ci, cj, ii_s, jj_s, lab_s, dx, dy, r2, ukeys, starts, ncj, dummy_i, dummy_i, dummy_f, False
    )
    a = np.empty(m, np.int64)
    b = np.empty(m, np.int64)
    d2 = np.empty(m, np.float64)
    _scan(ci, cj, ii_s, jj_s, lab_s, dx, dy, r2, ukeys, starts, ncj, a, b, d2, True)
    return order[a], order[b], d2


# --------------------------------------------------------------------------- 1B kayan pencereler
def _erode1d_impl(f: NDArray[np.float64], dx: float, eps: float) -> NDArray[np.float64]:
    """h_i = min_{|k|dx<ε} f_{i+k} − √(ε² − (k dx)²); pencere taşarsa −inf."""
    n = f.size
    w = math.ceil(eps / dx) - 1
    while (w + 1) * dx < eps:
        w += 1
    out = np.empty(n)
    for i in range(n):
        if i - w < 0 or i + w >= n:
            out[i] = -np.inf
            continue
        best = np.inf
        for k in range(-w, w + 1):
            s = eps * eps - (k * dx) ** 2
            v = f[i + k] - math.sqrt(s if s > 0.0 else 0.0)
            if v < best:
                best = v
        out[i] = best
    return out


def _dilate1d_impl(
    h: NDArray[np.float64], reached: NDArray[np.bool_], dx: float, eps: float
) -> NDArray[np.float64]:
    """T_j = max_{i ulaşılmış, |i−j|dx<ε} h_i + √(ε² − ((i−j)dx)²); yoksa −inf."""
    n = h.size
    w = math.ceil(eps / dx) - 1
    while (w + 1) * dx < eps:
        w += 1
    out = np.full(n, -np.inf)
    for i in range(n):
        if not reached[i]:
            continue
        lo = max(0, i - w)
        hi = min(n - 1, i + w)
        for j in range(lo, hi + 1):
            s = eps * eps - ((i - j) * dx) ** 2
            v = h[i] + math.sqrt(s if s > 0.0 else 0.0)
            if v > out[j]:
                out[j] = v
    return out


erode1d = numba.njit(cache=True)(_erode1d_impl) if _HAVE_NUMBA else _erode1d_impl
dilate1d = numba.njit(cache=True)(_dilate1d_impl) if _HAVE_NUMBA else _dilate1d_impl


# --------------------------------------------------------------------------- sınır pikselleri
def _boundary_impl(E: NDArray[np.bool_]) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    """E'nin 8-komşuluğunda E dışı (ya da dizi dışı) komşusu olan pikseller.

    `E & ~binary_erosion(E, ones(3,3), border_value=0)` ile birebir aynı küme, satır-öncelikli
    sırada.
    """
    ny, nx = E.shape
    count = 0
    flag = np.zeros(E.shape, np.bool_)
    for i in range(ny):
        for j in range(nx):
            if not E[i, j]:
                continue
            edge = False
            for di in range(-1, 2):
                for dj in range(-1, 2):
                    a, b = i + di, j + dj
                    if a < 0 or a >= ny or b < 0 or b >= nx or not E[a, b]:
                        edge = True
            if edge:
                flag[i, j] = True
                count += 1
    ii = np.empty(count, np.int64)
    jj = np.empty(count, np.int64)
    k = 0
    for i in range(ny):
        for j in range(nx):
            if flag[i, j]:
                ii[k] = i
                jj[k] = j
                k += 1
    return ii, jj


boundary_pixels = numba.njit(cache=True)(_boundary_impl) if _HAVE_NUMBA else _boundary_impl


# --------------------------------------------------------------------------- 3B çekirdekler
def _boundary3d_impl(
    E: NDArray[np.bool_],
) -> tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]:
    """E'nin 26-komşuluğunda E dışı (ya da dizi dışı) komşusu olan vokseller (k, i, j) sırasıyla.

    `E & ~binary_erosion(E, ones((3,3,3)), border_value=0)` ile birebir aynı küme.
    """
    nz, ny, nx = E.shape
    flag = np.zeros(E.shape, np.bool_)
    count = 0
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                if not E[k, i, j]:
                    continue
                edge = False
                for dk in range(-1, 2):
                    for di in range(-1, 2):
                        for dj in range(-1, 2):
                            a, b, c = k + dk, i + di, j + dj
                            if (
                                a < 0
                                or a >= nz
                                or b < 0
                                or b >= ny
                                or c < 0
                                or c >= nx
                                or not E[a, b, c]
                            ):
                                edge = True
                if edge:
                    flag[k, i, j] = True
                    count += 1
    kk = np.empty(count, np.int64)
    ii = np.empty(count, np.int64)
    jj = np.empty(count, np.int64)
    m = 0
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                if flag[k, i, j]:
                    kk[m] = k
                    ii[m] = i
                    jj[m] = j
                    m += 1
    return kk, ii, jj


def _scan3d_impl(
    ck: NDArray[np.int64],
    ci: NDArray[np.int64],
    cj: NDArray[np.int64],
    kk: NDArray[np.int64],
    ii: NDArray[np.int64],
    jj: NDArray[np.int64],
    lab: NDArray[np.int64],
    dz: float,
    dy: float,
    dx: float,
    r2: float,
    ukeys: NDArray[np.int64],
    starts: NDArray[np.int64],
    nci: int,
    ncj: int,
    out_a: NDArray[np.int64],
    out_b: NDArray[np.int64],
    out_d2: NDArray[np.float64],
    fill: bool,
) -> int:
    n = kk.size
    nk = ukeys.size
    count = 0
    for p in range(n):
        for ok in range(-1, 2):
            for oi in range(-1, 2):
                for oj in range(-1, 2):
                    key = ((ck[p] + ok) * nci + (ci[p] + oi)) * ncj + (cj[p] + oj)
                    lo, hi = 0, nk
                    while lo < hi:
                        mid = (lo + hi) // 2
                        if ukeys[mid] < key:
                            lo = mid + 1
                        else:
                            hi = mid
                    if lo == nk or ukeys[lo] != key:
                        continue
                    for q in range(max(starts[lo], p + 1), starts[lo + 1]):
                        if lab[q] == lab[p]:
                            continue
                        d2 = (
                            (float(kk[p] - kk[q]) * dz) ** 2
                            + (float(ii[p] - ii[q]) * dy) ** 2
                            + (float(jj[p] - jj[q]) * dx) ** 2
                        )
                        if d2 <= r2:
                            if fill:
                                out_a[count] = p
                                out_b[count] = q
                                out_d2[count] = d2
                            count += 1
    return count


boundary_pixels3d = numba.njit(cache=True)(_boundary3d_impl) if _HAVE_NUMBA else _boundary3d_impl
_scan3d = numba.njit(cache=True, nogil=True)(_scan3d_impl) if _HAVE_NUMBA else _scan3d_impl


def cross_pairs_hash3d(
    kk: NDArray[np.int64],
    ii: NDArray[np.int64],
    jj: NDArray[np.int64],
    lab: NDArray[np.int64],
    spacing: tuple[float, float, float],
    radius: float,
) -> tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.float64]]:
    """3B uzamsal hash: farklı etiketli, d ≤ radius olan sınır vokseli çiftleri (a, b, d²)."""
    empty_i = np.empty(0, np.int64)
    if kk.size < 2:
        return empty_i, empty_i, np.empty(0)
    dz, dy, dx = spacing
    sk = max(1, math.ceil(radius / dz))
    si = max(1, math.ceil(radius / dy))
    sj = max(1, math.ceil(radius / dx))
    ck, ci, cj = kk // sk + 1, ii // si + 1, jj // sj + 1
    nci = int(np.max(ci)) + 2
    ncj = int(np.max(cj)) + 2
    keys = (ck * nci + ci) * ncj + cj
    order = np.argsort(keys, kind="stable")
    arrs = [x[order] for x in (ck, ci, cj, kk, ii, jj, lab, keys)]
    ck, ci, cj, kk_s, ii_s, jj_s, lab_s, keys = arrs
    ukeys, first = np.unique(keys, return_index=True)
    starts = np.append(first, keys.size).astype(np.int64)
    r2 = radius * radius
    di, df = np.empty(0, np.int64), np.empty(0, np.float64)
    args = (ck, ci, cj, kk_s, ii_s, jj_s, lab_s, dz, dy, dx, r2, ukeys, starts, nci, ncj)
    m = _scan3d(*args, di, di, df, False)
    a = np.empty(m, np.int64)
    b = np.empty(m, np.int64)
    d2 = np.empty(m, np.float64)
    _scan3d(*args, a, b, d2, True)
    return order[a], order[b], d2
