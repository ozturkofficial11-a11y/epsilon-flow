"""Kapalı form sonuçlar: Önerme 8, Örnek 9 ve V-boğaz eşikleri.

Gösterim: çokgenin bir köşesindeki iç açı θ ise *dönme açısı* β = π − θ'dır
(dışbükey köşede β > 0, içbükey köşede β < 0; kapalı bir sınır için Σβ = 2π).
Önerme 8'deki terim bu değişkenle

    cot(θ/2) − (π − θ)/2  =  tan(β/2) − β/2  =: g(β)

olur. g tek fonksiyondur, β > 0 için pozitiftir ve g(β) = β³/24 + O(β⁵).
"""

from __future__ import annotations

import math

import numpy as np
import shapely
from numpy.typing import ArrayLike
from shapely.geometry import LineString, MultiPolygon, Polygon
from shapely.geometry.polygon import orient

from .core import FloatArray, check_eps

SQRT3 = math.sqrt(3.0)
VNECK_SHARP_CONSTANT = 4.0 - 2.0 * SQRT3
"""Yarı açısı ≤ 60° olan V-boğazlarda sıçrama eşiği ε* = (4 − 2√3)·g ≈ 0.5359·g."""


# --------------------------------------------------------------------------- köşe geometrisi
def corner_loss(beta: ArrayLike) -> FloatArray:
    """g(β) = tan(β/2) − β/2: ε = 1 için tek köşede kaybedilen alan."""
    b = np.asarray(beta, dtype=np.float64)
    out: FloatArray = np.tan(b / 2.0) - b / 2.0
    return out


def _ring_turning_angles(coords: FloatArray) -> FloatArray:
    """Bölge solda kalacak biçimde yönlendirilmiş halkanın köşe dönme açıları."""
    v = coords[:-1] if np.allclose(coords[0], coords[-1]) else coords
    d_in = v - np.roll(v, 1, axis=0)
    d_out = np.roll(v, -1, axis=0) - v
    cross = d_in[:, 0] * d_out[:, 1] - d_in[:, 1] * d_out[:, 0]
    dot = np.einsum("ij,ij->i", d_in, d_out)
    out: FloatArray = np.arctan2(cross, dot)
    return out


def polygon_turning_angles(poly: Polygon) -> FloatArray:
    """Tüm halkaların (dış + delikler) köşe dönme açıları β_i.

    ``orient(poly, 1)`` dış halkayı saat yönünün tersine, delikleri saat yönüne çevirir;
    her iki durumda da bölge kenarın solunda kalır, böylece β > 0 ⇔ dışbükey köşe.
    """
    p = orient(poly, sign=1.0)
    rings = [np.asarray(p.exterior.coords)] + [np.asarray(r.coords) for r in p.interiors]
    return np.concatenate([_ring_turning_angles(r) for r in rings])


def _polygons(geom: Polygon | MultiPolygon) -> list[Polygon]:
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    raise TypeError(f"Polygon/MultiPolygon bekleniyordu, alınan: {type(geom).__name__}")


def prop8_error(geom: Polygon | MultiPolygon, eps: float, *, convex_only: bool = True) -> float:
    """Önerme 8 hatası ε²·Σ g(β_i).

    ``convex_only=True`` (varsayılan) yalnızca dışbükey köşeleri (β > 0) toplar; bu,
    konveks olmayan çokgenler için önerdiğimiz genellemedir (bkz. docs/acik_sorular.md, Soru 1).
    ``convex_only=False`` formülü tüm köşelere körü körüne uygular (karşılaştırma için).
    """
    eps = check_eps(eps)
    betas = np.concatenate([polygon_turning_angles(p) for p in _polygons(geom)])
    if convex_only:
        betas = np.clip(betas, 0.0, None)
    return float(eps**2 * corner_loss(betas).sum())


def example9_error(eps: float) -> float:
    """Örnek 9: dikdörtgende 2ε ≤ min(w, h) için hata (4 − π)ε²."""
    eps = check_eps(eps)
    return (4.0 - math.pi) * eps**2


def _edges(poly: Polygon) -> list[tuple[FloatArray, FloatArray, int, int, int]]:
    """(başlangıç, bitiş, halka no, köşe i, köşe i+1) listesi; bölge solda."""
    p = orient(poly, sign=1.0)
    out = []
    rings = [np.asarray(p.exterior.coords)] + [np.asarray(r.coords) for r in p.interiors]
    for ri, r in enumerate(rings):
        v = r[:-1]
        n = len(v)
        for i in range(n):
            out.append((v[i], v[(i + 1) % n], ri, i, (i + 1) % n))
    return out


def prop8_eps_max(poly: Polygon) -> float:
    """Kenar koşulu: her kenarda ε·(τ_i + τ_j) ≤ L, τ = tan(β⁺/2).

    Konveks çokgende Önerme 8'in "yeterince küçük ε" koşulu tam olarak budur
    (Ω₋ε'nin hiçbir kenarı yok olmaz). Konveks olmayan durumda gereklidir ama yeterli değildir.
    """
    p = orient(poly, sign=1.0)
    rings = [np.asarray(p.exterior.coords)] + [np.asarray(r.coords) for r in p.interiors]
    best = math.inf
    for r in rings:
        v = r[:-1]
        tau = np.tan(np.clip(_ring_turning_angles(r), 0.0, None) / 2.0)
        lengths = np.linalg.norm(np.roll(v, -1, axis=0) - v, axis=1)
        denom = tau + np.roll(tau, -1)
        with np.errstate(divide="ignore"):
            cand = np.where(denom > 0, lengths / np.where(denom > 0, denom, 1.0), math.inf)
        best = min(best, float(cand.min()))
    return best


def nonadjacent_edge_distance(poly: Polygon) -> float:
    """ρ: komşu olmayan (ortak köşesi olmayan) iki kenar arasındaki en küçük uzaklık."""
    edges = _edges(poly)
    segs = [LineString([a, b]) for a, b, *_ in edges]
    best = math.inf
    for i in range(len(edges)):
        for j in range(i + 1, len(edges)):
            _, _, ri, a0, a1 = edges[i]
            _, _, rj, b0, b1 = edges[j]
            if ri == rj and len({a0, a1, b0, b1}) < 4:
                continue  # ortak köşe → komşu kenarlar
            best = min(best, float(shapely.distance(segs[i], segs[j])))
    return best


def prop8_sufficient_eps(poly: Polygon) -> float:
    """Önerme 8′ için önerdiğimiz yeterli koşul: ε ≤ min(kenar koşulu, ρ/2)."""
    return min(prop8_eps_max(poly), 0.5 * nonadjacent_edge_distance(poly))


# --------------------------------------------------------------------------- V-boğaz
def vneck_profile(
    g: float, alpha: float, *, height: float = 1.0, x0: float = 1.0, length: float = 2.0
) -> tuple[FloatArray, FloatArray]:
    """f(x) = min(H, g + |x − x0|·cot α) üzerinde [0, length]: tepe açısı 2α olan V-çukur.

    α düşeyle yapılan yarı açıdır (α → 0 iğne, α → 90° düz tavan).
    """
    if not (0.0 < g < height):
        raise ValueError("0 < g < H olmalı.")
    if not (0.0 < alpha < math.pi / 2):
        raise ValueError("0 < α < π/2 olmalı.")
    w = (height - g) * math.tan(alpha)
    if not (x0 - w > 0.0 and x0 + w < length):
        raise ValueError("V-çukur tanım aralığına sığmıyor.")
    xs = np.array([0.0, x0 - w, x0, x0 + w, length])
    ys = np.array([height, height, g, height, height])
    return xs, ys


def vneck_disconnect_eps(g: float) -> float:
    """Ω₋ε bu değerin üstünde boğazda kopar: ε > g/2 (her α < 90° için)."""
    return 0.5 * g


def vneck_hop_eps(g: float, alpha: float) -> float:
    """Zincirin boğazı atlayabildiği eşik: boğaz ε < ε*(g, α) iken geçilir.

    α ≤ 60°:  ε* = (4 − 2√3)·g   (açıdan bağımsız)
    α ≥ 60°:  ε* = 2g·sin α / (2 + 2 sin α − cos α)
    İki ifade α = 60°'de çakışır; α → 90°'de ε* → g/2.
    """
    if alpha <= math.pi / 3:
        return VNECK_SHARP_CONSTANT * g
    s, c = math.sin(alpha), math.cos(alpha)
    return 2.0 * g * s / (2.0 + 2.0 * s - c)


def vneck_gap(g: float, alpha: float, eps: float) -> float:
    """J_ε = {x : (x, ε) ∈ Ω₋ε} kümesinin boğaz altındaki boşluğu.

    Lemma A gereği bu, Ω₋ε'nin iki bileşeni arasındaki uzaklıktır.
    """
    eps = check_eps(eps)
    if eps <= 0.5 * g:
        return 0.0
    s, c = math.sin(alpha), math.cos(alpha)
    if eps <= g / (1.0 + s):  # en yakın nokta V'nin ucu
        return 2.0 * math.sqrt(g * (2.0 * eps - g))
    return 2.0 * (eps * (1.0 + s) - g * s) / c  # en yakın nokta V'nin kenarı


# --------------------------------------------------------------------------- dikdörtgen koridor
def corridor_gap(width: float, length: float, eps: float, *, floor: bool = False) -> float:
    """Genişliği w < 2ε, uzunluğu L olan koridorun iki yanındaki Ω₋ε parçaları arası uzaklık.

    * ``floor=False`` (iki oda arasında ortalanmış koridor; ağız köşeleri içbükey):
      boşluk = L + 2√(ε² − w²/4).
    * ``floor=True`` (grafik altı: tabandan yüksekliği w olan üst çentik):
      boşluk = L + 2√(ε² − (w − ε)²).

    Zincir boşluk < ε iken atlar. L ≥ ε ise hiçbir zaman atlamaz.
    """
    eps = check_eps(eps)
    if floor:
        if width >= 2 * eps:
            return 0.0
        return length + 2.0 * math.sqrt(max(eps**2 - (width - eps) ** 2, 0.0))
    if width >= 2 * eps:
        return 0.0
    return length + 2.0 * math.sqrt(eps**2 - width**2 / 4.0)


# --------------------------------------------------------------------------- yüksek boyut
def unit_ball_volume(m: int) -> float:
    """κ_m = π^{m/2} / Γ(m/2 + 1)."""
    return float(math.pi ** (m / 2) / math.gamma(m / 2 + 1))


def box_error(widths: ArrayLike, eps: float) -> float:
    """n-boyutlu kutuda (kenarlar w_i, 2ε ≤ min w_i, çekirdek Ω₋ε'de) kesin hata.

    A = K ⊕ B_ε, K = Π[ε, w_i − ε] (iç kutu, kenarları a_i = w_i − 2ε). Kutu için Steiner
    formülü μ(K ⊕ B_ε) = Σ_m κ_m ε^m e_{n−m}(a) ve μ(Ω) = Π(a_i + 2ε) = Σ_m 2^m ε^m e_{n−m}(a):

        μ(Ω) − μ(A) = Σ_{m=2}^{n} (2^m − κ_m) ε^m e_{n−m}(w − 2ε)

    (m = 1 terimi 2 − κ₁ = 0 olduğundan düşer; e_k: k. temel simetrik polinom.)
    n = 2: (4 − π)ε² (Örnek 9).  n = 3: (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³.
    """
    eps = check_eps(eps)
    w = np.asarray(widths, dtype=float).ravel()
    if np.any(w < 2 * eps):
        raise ValueError("2ε ≤ min(w_i) olmalı")
    a = w - 2 * eps
    n = a.size
    # e_k(a): (1 + a_1 t)…(1 + a_n t) polinomunun katsayıları
    e = np.array([1.0])
    for ai in a:
        e = np.convolve(e, [1.0, ai])
    return float(sum((2**m - unit_ball_volume(m)) * eps**m * e[n - m] for m in range(2, n + 1)))


def box3d_error(w: float, d: float, h: float, eps: float) -> float:
    """3B dikdörtgenler prizması: (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³."""
    eps = check_eps(eps)
    return (4 - math.pi) * (w + d + h - 6 * eps) * eps**2 + (8 - 4 * math.pi / 3) * eps**3
