"""Test ve deney bölgeleri: analitik fonksiyonlar ve hazır çokgenler."""

from __future__ import annotations

import math

import numpy as np
from numpy.typing import ArrayLike
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

from .core import FloatArray


# --------------------------------------------------------------------------- pürüzlü fonksiyonlar
def weierstrass(x: ArrayLike, a: float = 0.5, b: float = 3.0, n_terms: int = 12) -> FloatArray:
    """W(x) = Σ_{n<N} aⁿ cos(bⁿ π x),  0 < a < 1, ab > 1.

    Grafiğin kutu boyutu D = 2 + ln a / ln b (Kaplan–Mallet-Paret–Yorke). b tek tamsayı ise
    W(x + 1) = −W(x): tepeler ve vadiler simetriktir.
    """
    t = np.asarray(x, dtype=float)
    out = np.zeros_like(t)
    for n in range(n_terms):
        out += a**n * np.cos(b**n * math.pi * t)
    return out


def weierstrass_dimension(a: float, b: float) -> float:
    return 2.0 + math.log(a) / math.log(b)


def weierstrass_terms_for(dx: float, b: float, samples_per_period: float = 8.0) -> int:
    """En ince terimin periyodu (2/bⁿ) en az ``samples_per_period`` örnek içersin."""
    return max(1, math.floor(math.log(2.0 / (samples_per_period * dx)) / math.log(b)) + 1)


def takagi(x: ArrayLike, n_terms: int = 20) -> FloatArray:
    """T(x) = Σ 2⁻ⁿ dist(2ⁿx, ℤ). Süreklilik modülü ~ ε log(1/ε); kutu boyutu 1."""
    t = np.asarray(x, dtype=float)
    out = np.zeros_like(t)
    for n in range(n_terms):
        s = 2.0**n * t
        out += np.abs(s - np.round(s)) / 2.0**n
    return out


def svc_intervals(stage: int) -> list[tuple[float, float]]:
    """Smith–Volterra–Cantor kümesinin ``stage``. aşaması: [0,1]'den n. adımda 2ⁿ⁻¹ adet
    ortalanmış 1/4ⁿ uzunluklu açık aralık çıkarılır. Limit ölçü 1/2."""
    pieces = [(0.0, 1.0)]
    for n in range(1, stage + 1):
        gap = 0.25**n
        nxt = []
        for lo, hi in pieces:
            mid = 0.5 * (lo + hi)
            nxt += [(lo, mid - gap / 2), (mid + gap / 2, hi)]
        pieces = nxt
    return pieces


def svc_region(stage: int, height: float = 1.0) -> Polygon:
    """f = h·1_{K_n} grafiğinin altı: dikdörtgenlerin birleşimi (çok bileşenli Ω)."""
    return unary_union([box(lo, 0.0, hi, height) for lo, hi in svc_intervals(stage)])


def spire(x: ArrayLike, gamma: float = 0.5, top: float = 3.0) -> FloatArray:
    """f = c − |x|^γ: D = 1 olduğu hâlde E(ε) ≍ ε^{1+γ} (docs §5.3)."""
    heights: FloatArray = top - np.abs(np.asarray(x, dtype=float)) ** gamma
    return heights


# --------------------------------------------------------------------------- PL profiller
def sawtooth_profile(
    n_teeth: int, depth: float, base: float = 1.0, width: float = 4.0
) -> tuple[FloatArray, FloatArray]:
    """Testere dişi üst kenar: n diş, her biri ``depth`` derinliğinde içbükey vadi içerir."""
    xs = np.linspace(0.0, width, 2 * n_teeth + 1)
    ys = np.where(np.arange(xs.size) % 2 == 0, base + depth, base)
    return xs, ys.astype(float)


def notch_profile(
    width: float, length: float, height: float = 1.0, x0: float = 1.0, total: float = 3.0
) -> tuple[FloatArray, FloatArray]:
    """Üstten açılmış düz tabanlı çentik: x ∈ [x0, x0+L] üzerinde f = width, diğer yerlerde H.

    Tabanla çentik arasındaki koridor genişliği ``width``, uzunluğu ``length``'tir.
    """
    e = 1e-9 * total  # dikey duvarlar için ihmal edilebilir eğim (x kesin artan olmalı)
    xs = np.array([0.0, x0 - e, x0, x0 + length, x0 + length + e, total])
    ys = np.array([height, height, width, width, height, height])
    return xs, ys


# --------------------------------------------------------------------------- çokgenler
def dumbbell(
    neck_width: float,
    neck_length: float,
    room: float = 1.0,
) -> Polygon:
    """İki kare oda + ortalanmış dikdörtgen koridor (genişlik w, uzunluk L)."""
    left = box(0.0, 0.0, room, room)
    right = box(room + neck_length, 0.0, 2 * room + neck_length, room)
    yc = room / 2
    corridor = box(room, yc - neck_width / 2, room + neck_length, yc + neck_width / 2)
    return unary_union([left, corridor, right])


def l_shape(a: float = 2.0, b: float = 1.0) -> Polygon:
    return Polygon([(0, 0), (a, 0), (a, b), (b, b), (b, a), (0, a)])


def t_shape(w: float = 3.0, h: float = 3.0, t: float = 1.0) -> Polygon:
    c = w / 2
    return Polygon(
        [
            (c - t / 2, 0),
            (c + t / 2, 0),
            (c + t / 2, h - t),
            (w, h - t),
            (w, h),
            (0, h),
            (0, h - t),
            (c - t / 2, h - t),
        ]
    )


def regular_polygon(n: int, radius: float = 1.0) -> Polygon:
    th = 2 * np.pi * np.arange(n) / n
    return Polygon(np.column_stack([radius * np.cos(th), radius * np.sin(th)]))


def figure1_profile(n: int = 400) -> tuple[FloatArray, FloatArray]:
    """Makaledeki Şekil 1'e benzeyen profil: sol tümsek, tabana inen dar çukur, sağda yükseliş."""
    x = np.linspace(0.0, 4.0, n)
    hump = 0.55 + 0.45 * np.exp(-(((x - 1.0) / 1.1) ** 2))
    dip = 0.62 * np.exp(-(((x - 2.35) / 0.14) ** 2))
    rise = 0.5 * np.clip((x - 2.6) / 1.4, 0, 1)
    return x, np.clip(hump - dip + rise, 0.06, None)
