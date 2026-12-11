"""Shapely tabanlı vektörel motor.

Boru hattı (Tanım 1'e birebir):

1. Ω₋ε  = negatif buffer (``join_style="round"``; ``mitre`` içbükey köşelerde YANLIŞTIR).
2. C₀   = S ∩ Ω₋ε; üyelik Shapely erozyonundan değil, **kesin** dist(s, ∂Ω) ≥ ε testinden gelir.
3. C_∞  = Ω₋ε bileşenleri üzerinde ε-graf (kenar ⇔ uzaklık < ε) ile çekirdeklerden BFS.
   Bağlantılı bir bileşenin her noktası diğerine ε-zinciriyle bağlanır; iki bileşen arasında
   ‖p−q‖ < ε olan çift varsa uzaklıkları < ε'dur (kompaktlık). Yani bileşen grafı tam karşılıktır.
   Morfolojik açma KULLANILMAZ: ulaşılmayan bileşenler A'ya girmez.
4. A_∞  = C_∞ ⊕ B(ε), sonra Ω ile kesişim (teoride A ⊂ Ω; kesişim yay yaklaşıklığından
   doğan sızıntıyı keser).
5. Alan: GEOS yayları içten teğet çokgenlerle çizer; hata ∝ 1/k². k ve 2k ile Richardson.

Grafik altı (parçalı doğrusal f) bölgelerde 3. adım ``umbra.reach`` ile kapalı formda yapılır ve
Shapely grafı yalnızca çapraz doğrulama için ayrıca çalıştırılır. Ayrıca J_ε aralıklarının taban
doğruları C'ye eklenir; böylece GEOS'un attığı alt-boyutlu Ω₋ε parçaları (ör. Örnek 9'da 2ε = h)
kaybolmaz.
"""

from __future__ import annotations

import itertools
import math
import warnings
from collections import deque
from dataclasses import dataclass, field
from typing import Any, Literal

import numpy as np
import shapely
from numpy.typing import ArrayLike
from shapely.geometry import LineString, MultiPolygon, Point, Polygon
from shapely.geometry.base import BaseGeometry

from . import umbra
from .core import (
    DEFAULT_QUAD_SEGS,
    BoolArray,
    BorderlineWarning,
    DegeneracyWarning,
    FloatArray,
    as_points,
    check_eps,
    validate_piecewise_linear,
)


def _as_polygons(geom: BaseGeometry) -> list[Polygon]:
    if geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    if hasattr(geom, "geoms"):
        return [g for sub in geom.geoms for g in _as_polygons(sub)]
    return []


DEGENERATE_DELTA = 1e-3
"""Alt-boyutlu Ω₋ε kurtarmasında göreli kalınlık. δ, 2δ, 4δ ile ikinci dereceden (Lagrange)
ekstrapolasyon: kalan hata O(δ³). Daha küçük δ'de GEOS minik çokgenleri basitleştirir."""


def arc_sagitta(eps: float, quad_segs: int) -> float:
    """Çeyrek çember k parçaya bölündüğünde kiriş–yay arasındaki en büyük uzaklık."""
    return eps * (1.0 - math.cos(math.pi / (4.0 * quad_segs)))


@dataclass(frozen=True)
class Hop:
    """ε-graf kenarı: ``method="graph"`` ise Ω₋ε parça indisleri, ``"umbra"`` ise J_ε aralık
    indisleri (i, i+1) ve aralarındaki boşluk."""

    i: int
    j: int
    distance: float


@dataclass(frozen=True)
class ExactFlowResult:
    eps: float
    quad_segs: int
    method: Literal["umbra", "graph"]
    omega: BaseGeometry
    eroded_parts: tuple[Polygon, ...]
    part_component: tuple[int, ...]  # her Ω₋ε parçasının ait olduğu Ω-bileşeni
    seeded_parts: frozenset[int]
    reached_parts: frozenset[int]
    hops: tuple[Hop, ...]
    seeds: FloatArray
    seed_depth: FloatArray
    seed_active: BoolArray
    C_inf: BaseGeometry
    A_inf: BaseGeometry
    area_omega: float
    area_A: float
    area_A_uncertainty: float
    reach_info: umbra.ReachInfo | None = None
    graph_agrees: bool | None = None
    notes: tuple[str, ...] = field(default=())

    @property
    def error(self) -> float:
        """μ(Ω) − μ(A_∞^ε)."""
        return self.area_omega - self.area_A

    @property
    def reached_components(self) -> frozenset[int]:
        return frozenset(self.part_component[i] for i in self.reached_parts)


class ExactRegion:
    """Ω'nun vektörel temsili; isteğe bağlı olarak f'nin kırılma noktaları (grafik altı bölge)."""

    def __init__(
        self,
        omega: BaseGeometry,
        *,
        graph: tuple[FloatArray, FloatArray] | None = None,
    ) -> None:
        geom = omega if omega.is_valid else shapely.make_valid(omega)
        polys = _as_polygons(geom)
        if not polys:
            raise ValueError("Ω boş olamaz.")
        self.omega: BaseGeometry = polys[0] if len(polys) == 1 else MultiPolygon(polys)
        self.components: tuple[Polygon, ...] = tuple(polys)
        self.graph = graph
        self._scale = max(1.0, *(abs(v) for v in self.omega.bounds))
        self._edge_cache: tuple[FloatArray, FloatArray] | None = None

    # ------------------------------------------------------------------ kurucular
    @classmethod
    def from_piecewise_linear(cls, xs: ArrayLike, ys: ArrayLike) -> ExactRegion:
        """Ω = int G_f, f kırılma noktaları (xs, ys) olan parçalı doğrusal fonksiyon.

        Sürekli PL f için f₊ = f. f'nin sıfır olduğu kırılma noktalarında Ω ayrı bileşenlere
        bölünür (Shapely'de kendine değen halka oluşmasın diye her bileşen ayrı çokgendir).
        """
        x, y = validate_piecewise_linear(xs, ys)
        if np.all(y == 0):
            raise ValueError("f ≡ 0 ise Ω boştur.")
        cuts = sorted({0, len(x) - 1, *np.flatnonzero(y == 0).tolist()})
        polys = []
        for i, j in itertools.pairwise(cuts):
            top = [(float(x[k]), float(y[k])) for k in range(i, j + 1) if y[k] > 0]
            if not top:
                continue
            ring = [(float(x[i]), 0.0), *top, (float(x[j]), 0.0)]
            polys.append(Polygon(ring))
        omega = polys[0] if len(polys) == 1 else MultiPolygon(polys)
        return cls(omega, graph=(x, y))

    @classmethod
    def from_polygon(cls, geom: BaseGeometry) -> ExactRegion:
        """Genel çokgen bölge (grafik altı olması gerekmez; Önerme 8 testleri için)."""
        return cls(geom)

    # ------------------------------------------------------------------ temel işlemler
    @property
    def area(self) -> float:
        return float(self.omega.area)

    def seed_depths(self, seeds: ArrayLike) -> FloatArray:
        """dist(s, Ω^c) (kesin; çokgen sınırına uzaklık). S ⊂ Ω değilse ValueError."""
        pts = as_points(seeds)
        if self.graph is not None:
            return umbra.seed_depths(*self.graph, pts)
        geoms = shapely.points(pts)
        inside = shapely.contains(self.omega, geoms)
        if not np.all(inside):
            raise ValueError(f"Çekirdekler Ω içinde olmalı; dışarıdakiler: {pts[~inside].tolist()}")
        return np.asarray(shapely.distance(self.omega.boundary, geoms), dtype=float)

    def _boundary_pieces(self) -> tuple[FloatArray, FloatArray]:
        """(kenar uçları (m, 2, 2), köşeler (k, 2)) — tüm halkalar."""
        if self._edge_cache is None:
            segs, verts = [], []
            for poly in self.components:
                for ring in (poly.exterior, *poly.interiors):
                    c = np.asarray(ring.coords)[:, :2]
                    segs.append(np.stack([c[:-1], c[1:]], axis=1))
                    verts.append(c[:-1])
            self._edge_cache = (np.concatenate(segs), np.concatenate(verts))
        return self._edge_cache

    def erode(self, eps: float, *, quad_segs: int = DEFAULT_QUAD_SEGS) -> list[Polygon]:
        """Ω₋ε'nin (pozitif alanlı) bileşenleri: Ω \\ (⋃ kenar bantları ∪ ⋃ köşe diskleri).

        Kenar bandı {dist(·, [p, q]) < ε} \\ uç diskleri = dikdörtgen [p ± εn, q ± εn] (kesin);
        her köşeye tek bir disk (içten teğet çokgen) eklenir. Böylece:
        * GEOS negatif buffer'ının girdi sadeleştirmesi (~ε/100) yoktur — kenar koşulunun eşitliğe
          çok yakın olduğu durumda 1e-4 hata üreten hypothesis karşı-örneği;
        * her köşede tek, tutarlı fazlı yay vardır; hata ∝ 1/k² kalır ve Richardson geçerlidir
          (komşu kenarların ayrı yarım daire uçları faz kaymalı iki çokgen üretirdi).
        """
        eps = check_eps(eps)
        segs, verts = self._boundary_pieces()
        p, q = segs[:, 0], segs[:, 1]
        d = q - p
        length = np.hypot(d[:, 0], d[:, 1])
        keep = length > 0
        n = np.zeros_like(d)
        n[keep] = np.column_stack([-d[keep, 1], d[keep, 0]]) / length[keep, None] * eps
        quads = np.stack([p + n, q + n, q - n, p - n], axis=1)[keep]
        rects = shapely.polygons(quads)
        disks = shapely.buffer(shapely.points(verts), eps, quad_segs=quad_segs)
        band = shapely.union_all(np.concatenate([rects, disks]))
        g = shapely.difference(self.omega, band)
        return [poly for poly in _as_polygons(g) if poly.area > 0]

    def _component_of(self, geom: BaseGeometry) -> int:
        pt = geom.representative_point() if not isinstance(geom, Point) else geom
        for idx, comp in enumerate(self.components):
            if comp.covers(pt):
                return idx
        d = [comp.distance(pt) for comp in self.components]
        return int(np.argmin(d))

    # ------------------------------------------------------------------ ε-graf (genel)
    def _graph_reach(
        self, parts: list[Polygon], active_pts: FloatArray, eps: float, tol: float
    ) -> tuple[set[int], set[int], list[Hop], list[str]]:
        notes: list[str] = []
        n = len(parts)
        seeded: set[int] = set()
        if n and len(active_pts):
            dist = shapely.distance(
                np.array(parts, dtype=object)[:, None], shapely.points(active_pts)[None, :]
            )
            for s in range(dist.shape[1]):
                j = int(np.argmin(dist[:, s]))
                if dist[j, s] <= tol:
                    seeded.add(j)
                else:
                    notes.append(f"aktif çekirdek {active_pts[s].tolist()} hiçbir parçada değil")
        hops: list[Hop] = []
        adj: list[list[int]] = [[] for _ in range(n)]
        if n > 1:
            tree = shapely.STRtree(parts)
            pairs = tree.query(parts, predicate="dwithin", distance=eps + tol)
            for i, j in zip(*pairs, strict=True):
                if i >= j:
                    continue
                d = float(shapely.distance(parts[i], parts[j]))
                if abs(d - eps) <= tol:
                    notes.append(f"parça {i}–{j} uzaklığı {d:.15g} ≈ ε (kenar kararı sınırda)")
                if d < eps:
                    hops.append(Hop(int(i), int(j), d))
                    adj[i].append(int(j))
                    adj[j].append(int(i))
        reached = set(seeded)
        queue = deque(seeded)
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v not in reached:
                    reached.add(v)
                    queue.append(v)
        return seeded, reached, hops, notes

    # ------------------------------------------------------------------ tek çözünürlük koşusu
    def _run(
        self,
        eps: float,
        pts: FloatArray,
        active: BoolArray,
        k: int,
        info: umbra.ReachInfo | None,
        delta: float | None = None,
    ) -> dict[str, Any]:
        parts = self.erode(eps, quad_segs=k)
        tol = 2.0 * arc_sagitta(eps, k) + 1e-12 * self._scale
        notes: list[str] = []
        extra: list[BaseGeometry] = []
        n_regular = len(parts)
        if info is None and delta is not None:
            # GEOS'un attığı alt-boyutlu Ω₋ε parçalarını Ω₋ε(1−δ) şeritleriyle temsil et.
            parts = parts + self._lost_parts(eps, parts, k, tol, delta)
        graph_reached: set[int] | None = None

        if info is not None:
            iv = info.intervals
            part_iv = []
            for p in parts:
                x = p.representative_point().x
                hit = np.flatnonzero((iv[:, 0] - tol <= x) & (x <= iv[:, 1] + tol))
                part_iv.append(int(hit[0]) if hit.size else -1)
            spurious = [i for i, v in enumerate(part_iv) if v < 0]
            if spurious:
                notes.append(f"{len(spurious)} sahte Ω₋ε parçası (yay yaklaşıklığı) atıldı")
            seeded = {i for i, v in enumerate(part_iv) if v >= 0 and info.seeded[v]}
            reached = {i for i, v in enumerate(part_iv) if v >= 0 and info.reached[v]}
            hops = [
                Hop(int(i), int(i + 1), float(info.gaps[i])) for i in np.flatnonzero(info.links)
            ]
            xs, ys = self.graph  # type: ignore[misc]
            for li, ri in info.reached_intervals:
                if ri > li:
                    extra.append(LineString([(li, eps), (ri, eps)]))
                else:
                    h = float(umbra.h_eps(xs, ys, eps, [li])[0])
                    if math.isfinite(h) and h > eps:
                        extra.append(LineString([(li, eps), (li, h)]))
                    else:
                        extra.append(Point(li, eps))
            _, graph_reached, _, gnotes = self._graph_reach(parts, pts[active], eps, tol)
            notes += [f"[graf] {s}" for s in gnotes]
        else:
            seeded, reached, hops, gnotes = self._graph_reach(parts, pts[active], eps, tol)
            notes += gnotes

        pieces: list[BaseGeometry] = [parts[i] for i in sorted(reached)] + extra
        radii = [
            eps if i < n_regular else eps * (1.0 - (delta or 0.0)) for i in sorted(reached)
        ] + [eps] * len(extra)
        if pieces:
            C = shapely.union_all(pieces)
            disk_sum = shapely.union_all(
                [shapely.buffer(g, r, quad_segs=k) for g, r in zip(pieces, radii, strict=True)]
            )
            A = shapely.intersection(disk_sum, self.omega)
        else:
            C = Polygon()
            A = Polygon()
        return {
            "parts": parts,
            "seeded": seeded,
            "reached": reached,
            "hops": hops,
            "C": C,
            "A": A,
            "notes": notes,
            "graph_reached": graph_reached,
            "tol": tol,
        }

    def _lost_parts(
        self, eps: float, parts: list[Polygon], k: int, tol: float, delta: float
    ) -> list[Polygon]:
        """Ω₋ε(1−δ)'nin, Ω₋ε'de karşılığı olmayan parçaları.

        Bunlar GEOS'un attığı alt-boyutlu (alanı sıfır) Ω₋ε parçalarının δ-kalınlaştırmasıdır.
        """
        near = self.erode(eps * (1.0 - delta), quad_segs=k)
        if not parts:
            return near
        return [
            q
            for q in near
            if min(float(shapely.distance(q, p)) for p in parts) > tol + 10.0 * delta * eps
        ]

    # ------------------------------------------------------------------ ana giriş
    def flow(
        self,
        eps: float,
        seeds: ArrayLike,
        *,
        quad_segs: int = DEFAULT_QUAD_SEGS,
        richardson: bool = True,
        warn: bool = True,
    ) -> ExactFlowResult:
        """A_∞^ε'yi ve μ(Ω) − μ(A_∞^ε) hatasını hesapla."""
        eps = check_eps(eps)
        pts = as_points(seeds)
        depth = self.seed_depths(pts)
        tol_seed = 1e-11 * self._scale
        # Tolerans içindeki çekirdekler (dist ≈ ε) aktif sayılır ve uyarı verilir.
        active = depth >= eps - tol_seed
        notes: list[str] = [
            f"çekirdek[{i}] derinliği ≈ ε (C₀ üyeliği sınırda)"
            for i in np.flatnonzero(np.abs(depth - eps) <= tol_seed)
        ]

        info = None
        if self.graph is not None:
            info = umbra.reach(*self.graph, eps, pts, warn=False)
            notes += [f"[umbra] {s}" for s in info.borderline if "çekirdek" not in s]

        delta: float | None = None
        if info is None:
            probe = self.erode(eps, quad_segs=quad_segs)
            tol0 = 2.0 * arc_sagitta(eps, quad_segs) + 1e-12 * self._scale
            if self._lost_parts(eps, probe, quad_segs, tol0, DEGENERATE_DELTA):
                delta = DEGENERATE_DELTA
                msg = (
                    "Ω₋ε'nin alt-boyutlu parçaları GEOS'ta kayboldu; Ω₋ε(1−δ) şeritleriyle "
                    "kurtarıldı ve δ → 0'a (ikinci dereceden) ekstrapole edildi"
                )
                notes.append(msg)
                if warn:
                    warnings.warn(msg, DegeneracyWarning, stacklevel=2)

        def area_at(k: int) -> tuple[float, dict[str, Any]]:
            r1 = self._run(eps, pts, active, k, info, delta)
            if delta is None:
                return float(r1["A"].area), r1
            r2 = self._run(eps, pts, active, k, info, 2.0 * delta)
            r4 = self._run(eps, pts, active, k, info, 4.0 * delta)
            a1, a2, a4 = (float(r["A"].area) for r in (r1, r2, r4))
            return (8.0 * a1 - 6.0 * a2 + a4) / 3.0, r1

        a_k, run = area_at(quad_segs)
        notes += run["notes"]
        area_A, unc = a_k, math.nan
        if richardson:
            a_2k, run2 = area_at(2 * quad_segs)
            area_A = (4.0 * a_2k - a_k) / 3.0
            unc = abs(a_2k - a_k) / 3.0
            if len(run2["reached"]) != len(run["reached"]):
                notes.append("k ve 2k çözünürlüklerinde ulaşılan parça sayısı farklı")
            run = run2

        graph_agrees = None
        if info is not None:
            graph_agrees = run["graph_reached"] == run["reached"]
            if not graph_agrees:
                notes.append(
                    "Shapely ε-grafı ile kesin 1B erişilebilirlik farklı karar verdi "
                    "(kesin olan kullanıldı)"
                )

        border = [s for s in notes if "sınırda" in s]
        if warn and border:
            warnings.warn("; ".join(border), BorderlineWarning, stacklevel=2)

        parts = run["parts"]
        return ExactFlowResult(
            eps=eps,
            quad_segs=quad_segs,
            method="umbra" if info is not None else "graph",
            omega=self.omega,
            eroded_parts=tuple(parts),
            part_component=tuple(self._component_of(p) for p in parts),
            seeded_parts=frozenset(run["seeded"]),
            reached_parts=frozenset(run["reached"]),
            hops=tuple(run["hops"]),
            seeds=pts,
            seed_depth=depth,
            seed_active=active,
            C_inf=run["C"],
            A_inf=run["A"],
            area_omega=self.area,
            area_A=area_A,
            area_A_uncertainty=unc,
            reach_info=info,
            graph_agrees=graph_agrees,
            notes=tuple(notes),
        )
