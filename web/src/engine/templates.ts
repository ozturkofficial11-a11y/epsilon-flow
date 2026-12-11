/** Hazır şablonlar: dünya [0, 4] × [0, 2]. */

import { type Pt, type Ring, type World, rasterize, rasterizeFunction } from "./geometry";

export interface Template {
  id: string;
  name: string;
  description: string;
  /** Önerme 8 / 8′ için çokgen halkaları (yoksa null: analitik tahmin yok) */
  rings: Ring[] | null;
  mask: (world: World) => Uint8Array;
  seeds: Pt[];
}

export const WORLD_SIZE = { width: 4, height: 2 };

function weierstrass(x: number, a = 0.55, b = 3, n = 9): number {
  let s = 0;
  for (let k = 0; k < n; k++) s += a ** k * Math.cos(b ** k * Math.PI * x);
  return s;
}

function pl(xs: number[], ys: number[]): Ring {
  const top: Pt[] = xs.map((x, i) => [x, ys[i]]);
  return [[xs[0], 0], ...top, [xs[xs.length - 1], 0]];
}

const rect: Ring = [
  [0.4, 0.3],
  [3.6, 0.3],
  [3.6, 1.7],
  [0.4, 1.7],
];

// V-çukur: yarı açı 25° (≤ 60° ⇒ sıçrama eşiği (4 − 2√3)g), uç piksel merkezinde (2.2025)
// — aksi hâlde örnekleme sivri ucu ıskalar ve çukur olduğundan sığ görünür.
const NECK_G = 0.3;
const NECK_X = 2.2025;
const NECK_W = (1.3 - NECK_G) * Math.tan((25 * Math.PI) / 180);
const neck = pl(
  [0.2, 0.6, 1.2, NECK_X - NECK_W, NECK_X, NECK_X + NECK_W, 3.2, 3.8],
  [1.1, 1.45, 1.5, 1.3, NECK_G, 1.3, 1.5, 1.7],
);

const saw = pl(
  Array.from({ length: 13 }, (_, i) => 0.2 + (3.6 * i) / 12),
  Array.from({ length: 13 }, (_, i) => (i % 2 === 0 ? 1.6 : 1.1)),
);

function svcRings(stage: number): Ring[] {
  let pieces: [number, number][] = [[0, 1]];
  for (let n = 1; n <= stage; n++) {
    const gap = 0.25 ** n;
    pieces = pieces.flatMap(([lo, hi]): [number, number][] => {
      const m = (lo + hi) / 2;
      return [
        [lo, m - gap / 2],
        [m + gap / 2, hi],
      ];
    });
  }
  return pieces.map(([lo, hi]): Ring => {
    const x0 = 0.2 + 3.6 * lo;
    const x1 = 0.2 + 3.6 * hi;
    return [
      [x0, 0.2],
      [x1, 0.2],
      [x1, 1.6],
      [x0, 1.6],
    ];
  });
}

export const TEMPLATES: Template[] = [
  {
    id: "rectangle",
    name: "Dikdörtgen",
    description: "Örnek 9: 2ε ≤ min(w, h) için hata tam olarak (4 − π)ε².",
    rings: [rect],
    mask: (w) => rasterize([rect], w),
    seeds: [[2, 1]],
  },
  {
    id: "neck",
    name: "Dar boğaz",
    description: "V-çukur (g = 0.3): ε ∈ (0.150, 0.161) iken Ω₋ε kopuk ama zincir atlar; ε > 0.161 atlamaz.",
    rings: [neck],
    mask: (w) => rasterize([neck], w),
    seeds: [[0.9, 0.7]],
  },
  {
    id: "sawtooth",
    name: "İçbükey testere",
    description: "Önerme 8′: hata yalnızca dışbükey köşelerden; içbükey köşelerin katkısı sıfır.",
    rings: [saw],
    mask: (w) => rasterize([saw], w),
    seeds: [[2, 0.6]],
  },
  {
    id: "weierstrass",
    name: "Weierstrass",
    description: "Pürüzlü grafik (a = 0.55, b = 3, D ≈ 1.46): hata ε^(2−D) hızında azalır (sanı).",
    rings: null,
    mask: (w) => rasterizeFunction((x) => (x < 0.1 || x > 3.9 ? 0 : 1.15 + 0.2 * weierstrass(x / 2)), w),
    seeds: [[2, 0.5]],
  },
  {
    id: "svc",
    name: "Smith–Volterra–Cantor (n = 4)",
    description: "16 bileşen; çekirdeksiz bileşenler hiçbir ε için dolmaz (Örnek 7'nin sonlu izi).",
    rings: svcRings(4),
    mask: (w) => rasterize(svcRings(4), w),
    seeds: [[0.25, 0.9]],
  },
];
