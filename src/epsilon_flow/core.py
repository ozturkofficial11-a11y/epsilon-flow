"""Ortak tipler, uyarı sınıfları ve girdi doğrulama."""

from __future__ import annotations

import math

import numpy as np
from numpy.typing import ArrayLike, NDArray

FloatArray = NDArray[np.float64]
BoolArray = NDArray[np.bool_]

DEFAULT_QUAD_SEGS = 512
"""Shapely yay yaklaşıklığı: çeyrek çember başına doğru parçası sayısı."""


class EpsilonFlowWarning(UserWarning):
    """Paketin tüm uyarılarının tabanı."""


class BorderlineWarning(EpsilonFlowWarning):
    """Bir karar (‖p−q‖ < ε, dist(s, ∂Ω) ≥ ε) sayısal tolerans içinde eşitliğe düştü."""


class DegeneracyWarning(EpsilonFlowWarning):
    """Ω₋ε'nin alt-boyutlu (alanı sıfır) parçaları vektörel motorda kayboldu."""


class ResolutionWarning(EpsilonFlowWarning):
    """Izgara çözünürlüğü ε'a göre yetersiz."""


def check_eps(eps: float) -> float:
    eps = float(eps)
    if not math.isfinite(eps) or eps <= 0.0:
        raise ValueError(f"ε pozitif ve sonlu olmalı, alınan: {eps!r}")
    return eps


def as_points(seeds: ArrayLike) -> FloatArray:
    """Çekirdekleri (m, 2) biçimli float dizisine çevir."""
    pts = np.asarray(seeds, dtype=float)
    if pts.ndim == 1:
        pts = pts.reshape(1, -1)
    if pts.ndim != 2 or pts.shape[1] != 2 or pts.shape[0] == 0:
        raise ValueError("Çekirdekler (m, 2) biçiminde en az bir nokta olmalı.")
    if not np.all(np.isfinite(pts)):
        raise ValueError("Çekirdek koordinatları sonlu olmalı.")
    return pts


def as_points3(seeds: ArrayLike) -> FloatArray:
    """3B çekirdekleri (m, 3) biçimli float dizisine çevir."""
    pts = np.asarray(seeds, dtype=float)
    if pts.ndim == 1:
        pts = pts.reshape(1, -1)
    if pts.ndim != 2 or pts.shape[1] != 3 or pts.shape[0] == 0:
        raise ValueError("3B çekirdekler (m, 3) biçiminde en az bir nokta olmalı.")
    if not np.all(np.isfinite(pts)):
        raise ValueError("Çekirdek koordinatları sonlu olmalı.")
    return pts


def validate_piecewise_linear(xs: ArrayLike, ys: ArrayLike) -> tuple[FloatArray, FloatArray]:
    """Parçalı doğrusal f'nin kırılma noktalarını doğrula: x kesin artan, f ≥ 0."""
    x = np.asarray(xs, dtype=float).ravel()
    y = np.asarray(ys, dtype=float).ravel()
    if x.shape != y.shape or x.size < 2:
        raise ValueError("xs ve ys aynı uzunlukta ve en az 2 elemanlı olmalı.")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        raise ValueError("xs ve ys sonlu olmalı.")
    if np.any(np.diff(x) <= 0):
        raise ValueError("xs kesin artan olmalı.")
    if np.any(y < 0):
        raise ValueError("f negatif olmayan olmalı (ys ≥ 0).")
    return x, y
