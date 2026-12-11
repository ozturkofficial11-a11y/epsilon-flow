/**
 * Izgara üzerinde Tanım 1 (Python `epsilon_flow.grid` ile aynı ayrık semantik):
 *   E   = {p ∈ Ω : d(p) ≥ ε},   d = EDT − ½
 *   C₀  = çekirdek pikselleri ∩ E
 *   C_{n+1} = {p ∈ E : ∃ q ∈ C_n, ‖p − q‖ < ε}   (kesin; bağ ⇔ d² ≤ (ε(1 − 1e-12))²)
 *   A   = {p ∈ Ω : dist(p, C_∞) − ½ < ε}
 * C_∞: E'nin 8-bağlantılı bileşenleri + bileşenlerin sınır pikselleri arasında uzamsal hash ile
 * bulunan ε-kenarları. Morfolojik açma YOK. Tüm uzunluklar piksel birimindedir.
 */

import { distanceToOutside, distanceToSet, edtSquared } from "./edt";

export const STRICT_REL = 1e-12;

export interface Grid {
  w: number;
  h: number;
  /** satır-öncelikli, satır 0 = alt (y yukarı) */
  mask: Uint8Array;
}

export type Pixel = [row: number, col: number];

export interface Edge {
  a: number;
  b: number;
  dist: number;
}

export interface FlowResult {
  eps: number;
  eroded: Uint8Array;
  labels: Int32Array;
  nComponents: number;
  seeded: Set<number>;
  reached: Set<number>;
  edges: Edge[];
  C: Uint8Array;
  A: Uint8Array;
  areaOmega: number;
  areaA: number;
  seedActive: boolean[];
}

const distCache = new WeakMap<Uint8Array, Float64Array>();

export function boundaryDistance(grid: Grid): Float64Array {
  let d = distCache.get(grid.mask);
  if (!d) {
    d = distanceToOutside(grid.mask, grid.w, grid.h);
    distCache.set(grid.mask, d);
  }
  return d;
}

export function erode(grid: Grid, eps: number): Uint8Array {
  const d = boundaryDistance(grid);
  const E = new Uint8Array(grid.w * grid.h);
  for (let i = 0; i < E.length; i++) E[i] = grid.mask[i] && d[i] >= eps ? 1 : 0;
  return E;
}

/** 8-bağlantılı etiketleme (1..n), yığınla taşma doldurma. */
export function label8(E: Uint8Array, w: number, h: number): { labels: Int32Array; n: number } {
  const labels = new Int32Array(w * h);
  const stack = new Int32Array(w * h);
  let n = 0;
  for (let s = 0; s < w * h; s++) {
    if (!E[s] || labels[s]) continue;
    n++;
    let top = 0;
    stack[top++] = s;
    labels[s] = n;
    while (top > 0) {
      const p = stack[--top];
      const y = (p / w) | 0;
      const x = p - y * w;
      for (let dy = -1; dy <= 1; dy++) {
        const yy = y + dy;
        if (yy < 0 || yy >= h) continue;
        for (let dx = -1; dx <= 1; dx++) {
          const xx = x + dx;
          if (xx < 0 || xx >= w) continue;
          const q = yy * w + xx;
          if (E[q] && !labels[q]) {
            labels[q] = n;
            stack[top++] = q;
          }
        }
      }
    }
  }
  return { labels, n };
}

function boundaryPixels(E: Uint8Array, w: number, h: number): number[] {
  const out: number[] = [];
  for (let y = 0; y < h; y++) {
    for (let x = 0; x < w; x++) {
      const p = y * w + x;
      if (!E[p]) continue;
      let edge = false;
      for (let dy = -1; dy <= 1 && !edge; dy++)
        for (let dx = -1; dx <= 1; dx++) {
          const yy = y + dy;
          const xx = x + dx;
          if (yy < 0 || yy >= h || xx < 0 || xx >= w || !E[yy * w + xx]) {
            edge = true;
            break;
          }
        }
      if (edge) out.push(p);
    }
  }
  return out;
}

/** Farklı etiketli sınır pikselleri arasında d < ε olan en kısa kenarlar (uzamsal hash). */
export function componentEdges(E: Uint8Array, labels: Int32Array, w: number, h: number, eps: number): Edge[] {
  const pts = boundaryPixels(E, w, h);
  const r = eps * (1 - STRICT_REL);
  const r2 = r * r;
  const cell = Math.max(1, Math.ceil(r));
  const ncx = Math.ceil(w / cell) + 1;
  const buckets = new Map<number, number[]>();
  for (const p of pts) {
    const y = (p / w) | 0;
    const x = p - y * w;
    const key = ((y / cell) | 0) * ncx + ((x / cell) | 0);
    let b = buckets.get(key);
    if (!b) buckets.set(key, (b = []));
    b.push(p);
  }
  const best = new Map<string, Edge>();
  for (const p of pts) {
    const y = (p / w) | 0;
    const x = p - y * w;
    const cy = (y / cell) | 0;
    const cx = (x / cell) | 0;
    const lp = labels[p];
    for (let oy = -1; oy <= 1; oy++)
      for (let ox = -1; ox <= 1; ox++) {
        const b = buckets.get((cy + oy) * ncx + (cx + ox));
        if (!b) continue;
        for (const q of b) {
          if (q <= p) continue;
          const lq = labels[q];
          if (lq === lp) continue;
          const qy = (q / w) | 0;
          const qx = q - qy * w;
          const d2 = (y - qy) * (y - qy) + (x - qx) * (x - qx);
          if (d2 > r2) continue;
          const a = Math.min(lp, lq);
          const c = Math.max(lp, lq);
          const k = `${a},${c}`;
          const dist = Math.sqrt(d2);
          const prev = best.get(k);
          if (!prev || dist < prev.dist) best.set(k, { a, b: c, dist });
        }
      }
  }
  return [...best.values()].sort((u, v) => u.a - v.a || u.b - v.b);
}

function dilate(grid: Grid, C: Uint8Array, eps: number): Uint8Array {
  const A = new Uint8Array(grid.w * grid.h);
  let any = false;
  for (let i = 0; i < C.length; i++) if (C[i]) { any = true; break; }
  if (!any) return A;
  const d = distanceToSet(C, grid.w, grid.h);
  for (let i = 0; i < A.length; i++) A[i] = grid.mask[i] && d[i] < eps ? 1 : 0;
  return A;
}

function count(a: Uint8Array): number {
  let n = 0;
  for (let i = 0; i < a.length; i++) n += a[i];
  return n;
}

export function checkResolution(eps: number): void {
  if (eps <= Math.SQRT2 * (1 + 1e-9)) {
    throw new Error(`ε = ${eps.toFixed(3)} px ≤ √2 px: 8-bağlantılı bileşenler ε-zincirli değil`);
  }
}

export function flow(grid: Grid, eps: number, seeds: Pixel[]): FlowResult {
  checkResolution(eps);
  const { w, h } = grid;
  const E = erode(grid, eps);
  const { labels, n } = label8(E, w, h);
  const seedActive = seeds.map(([r, c]) => r >= 0 && r < h && c >= 0 && c < w && E[r * w + c] === 1);
  const seeded = new Set<number>();
  seeds.forEach(([r, c], k) => {
    if (seedActive[k]) seeded.add(labels[r * w + c]);
  });
  const edges = n > 1 ? componentEdges(E, labels, w, h, eps) : [];
  // birleşim–bul
  const parent = new Int32Array(n + 1).map((_, i) => i);
  const find = (u: number): number => {
    while (parent[u] !== u) {
      parent[u] = parent[parent[u]];
      u = parent[u];
    }
    return u;
  };
  for (const e of edges) parent[find(e.a)] = find(e.b);
  const roots = new Set([...seeded].map(find));
  const reached = new Set<number>();
  for (let k = 1; k <= n; k++) if (roots.has(find(k))) reached.add(k);
  const C = new Uint8Array(w * h);
  for (let i = 0; i < C.length; i++) C[i] = labels[i] && reached.has(labels[i]) ? 1 : 0;
  const A = dilate(grid, C, eps);
  return {
    eps,
    eroded: E,
    labels,
    nComponents: n,
    seeded,
    reached,
    edges,
    C,
    A,
    areaOmega: count(grid.mask),
    areaA: count(A),
    seedActive,
  };
}

/** C₀ ⊂ C₁ ⊂ … ⊂ C_n (adım başına bir EDT). Son eleman sabit noktadır ve flow().C ile aynıdır. */
export function chainLevels(grid: Grid, eps: number, seeds: Pixel[], maxSteps = 10_000): Uint8Array[] {
  checkResolution(eps);
  const { w, h } = grid;
  const E = erode(grid, eps);
  let C = new Uint8Array(w * h);
  for (const [r, c] of seeds) if (r >= 0 && r < h && c >= 0 && c < w && E[r * w + c]) C[r * w + c] = 1;
  const levels = [C];
  const r = eps * (1 - STRICT_REL);
  const r2 = r * r;
  for (let step = 0; step < maxSteps; step++) {
    if (!C.some((v) => v)) break;
    const d2 = edtSquared(C, w, h);
    const next = new Uint8Array(w * h);
    let changed = false;
    for (let i = 0; i < next.length; i++) {
      next[i] = E[i] && d2[i] <= r2 ? 1 : 0;
      if (next[i] !== C[i]) changed = true;
    }
    if (!changed) break;
    C = next;
    levels.push(C);
  }
  return levels;
}

export function dilateLevel(grid: Grid, C: Uint8Array, eps: number): Uint8Array {
  return dilate(grid, C, eps);
}
