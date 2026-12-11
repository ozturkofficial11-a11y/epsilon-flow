/**
 * 3B ε-akışı (Python `epsilon_flow.grid3d` ile aynı ayrık semantik, izotropik voksel):
 *   E = {p ∈ Ω : EDT₃ − ½ ≥ ε};  26-bağlantılı bileşenler;  sınır vokselleri arasında
 *   d² ≤ (ε(1 − 1e-12))² ⇒ ε-kenarı (uzamsal hash);  A = {p ∈ Ω : dist(p, C∞) − ½ < ε}.
 * İndeks: (k·ny + i)·nx + j, k = z (alt = 0), i = y, j = x. Uzunluklar voksel biriminde.
 */
import { STRICT_REL } from "./flow";

export interface Grid3D {
  nx: number;
  ny: number;
  nz: number;
  mask: Uint8Array;
}

export type Voxel = [k: number, i: number, j: number];

export interface Flow3DResult {
  eps: number;
  eroded: Uint8Array;
  labels: Int32Array;
  nComponents: number;
  reached: Set<number>;
  edges: { a: number; b: number; dist: number }[];
  C: Uint8Array;
  A: Uint8Array;
  volOmega: number;
  volA: number;
  seedActive: boolean[];
}

const INF = 1e20;

function dt1d(f: Float64Array, n: number, d: Float64Array, v: Int32Array, z: Float64Array): void {
  let k = 0;
  v[0] = 0;
  z[0] = -INF;
  z[1] = INF;
  for (let q = 1; q < n; q++) {
    let s = (f[q] + q * q - (f[v[k]] + v[k] * v[k])) / (2 * q - 2 * v[k]);
    while (s <= z[k]) {
      k--;
      s = (f[q] + q * q - (f[v[k]] + v[k] * v[k])) / (2 * q - 2 * v[k]);
    }
    k++;
    v[k] = q;
    z[k] = s;
    z[k + 1] = INF;
  }
  k = 0;
  for (let q = 0; q < n; q++) {
    while (z[k + 1] < q) k++;
    const dq = q - v[k];
    d[q] = dq * dq + f[v[k]];
  }
}

/** Hedef (target ≠ 0) vokseline kare uzaklık, üç eksende ayrılabilir. */
export function edtSquared3D(target: Uint8Array, nx: number, ny: number, nz: number): Float64Array {
  const out = new Float64Array(nx * ny * nz);
  for (let p = 0; p < out.length; p++) out[p] = target[p] ? 0 : INF;
  const n = Math.max(nx, ny, nz);
  const f = new Float64Array(n);
  const d = new Float64Array(n);
  const v = new Int32Array(n);
  const z = new Float64Array(n + 1);
  const sx = 1;
  const sy = nx;
  const sz = nx * ny;
  const pass = (len: number, stride: number, starts: number[]): void => {
    for (const s0 of starts) {
      for (let t = 0; t < len; t++) f[t] = out[s0 + t * stride];
      dt1d(f, len, d, v, z);
      for (let t = 0; t < len; t++) out[s0 + t * stride] = d[t];
    }
  };
  const startsZ: number[] = [];
  for (let i = 0; i < ny; i++) for (let j = 0; j < nx; j++) startsZ.push(i * sy + j);
  pass(nz, sz, startsZ);
  const startsY: number[] = [];
  for (let k = 0; k < nz; k++) for (let j = 0; j < nx; j++) startsY.push(k * sz + j);
  pass(ny, sy, startsY);
  const startsX: number[] = [];
  for (let k = 0; k < nz; k++) for (let i = 0; i < ny; i++) startsX.push(k * sz + i * sy);
  pass(nx, sx, startsX);
  return out;
}

const distCache = new WeakMap<Uint8Array, Float64Array>();

function boundaryDistance3D(g: Grid3D): Float64Array {
  let d = distCache.get(g.mask);
  if (d) return d;
  const X = g.nx + 2;
  const Y = g.ny + 2;
  const Z = g.nz + 2;
  const outside = new Uint8Array(X * Y * Z).fill(1);
  for (let k = 0; k < g.nz; k++)
    for (let i = 0; i < g.ny; i++)
      for (let j = 0; j < g.nx; j++)
        if (g.mask[(k * g.ny + i) * g.nx + j]) outside[((k + 1) * Y + (i + 1)) * X + (j + 1)] = 0;
  const sq = edtSquared3D(outside, X, Y, Z);
  d = new Float64Array(g.nx * g.ny * g.nz);
  for (let k = 0; k < g.nz; k++)
    for (let i = 0; i < g.ny; i++)
      for (let j = 0; j < g.nx; j++)
        d[(k * g.ny + i) * g.nx + j] = Math.sqrt(sq[((k + 1) * Y + (i + 1)) * X + (j + 1)]) - 0.5;
  distCache.set(g.mask, d);
  return d;
}

function label26(E: Uint8Array, nx: number, ny: number, nz: number): { labels: Int32Array; n: number } {
  const labels = new Int32Array(E.length);
  const stack = new Int32Array(E.length);
  let n = 0;
  for (let s = 0; s < E.length; s++) {
    if (!E[s] || labels[s]) continue;
    n++;
    let top = 0;
    stack[top++] = s;
    labels[s] = n;
    while (top > 0) {
      const p = stack[--top];
      const k = (p / (nx * ny)) | 0;
      const rem = p - k * nx * ny;
      const i = (rem / nx) | 0;
      const j = rem - i * nx;
      for (let dk = -1; dk <= 1; dk++) {
        const kk = k + dk;
        if (kk < 0 || kk >= nz) continue;
        for (let di = -1; di <= 1; di++) {
          const ii = i + di;
          if (ii < 0 || ii >= ny) continue;
          for (let dj = -1; dj <= 1; dj++) {
            const jj = j + dj;
            if (jj < 0 || jj >= nx) continue;
            const q = (kk * ny + ii) * nx + jj;
            if (E[q] && !labels[q]) {
              labels[q] = n;
              stack[top++] = q;
            }
          }
        }
      }
    }
  }
  return { labels, n };
}

function isBoundary(E: Uint8Array, nx: number, ny: number, nz: number, k: number, i: number, j: number): boolean {
  for (let dk = -1; dk <= 1; dk++)
    for (let di = -1; di <= 1; di++)
      for (let dj = -1; dj <= 1; dj++) {
        const a = k + dk;
        const b = i + di;
        const c = j + dj;
        if (a < 0 || a >= nz || b < 0 || b >= ny || c < 0 || c >= nx || !E[(a * ny + b) * nx + c]) return true;
      }
  return false;
}

export function flow3d(g: Grid3D, eps: number, seeds: Voxel[]): Flow3DResult {
  if (eps <= Math.sqrt(3) * (1 + 1e-9)) throw new Error("ε ≤ √3 voksel: 26-bağlantılı bileşenler ε-zincirli değil");
  const { nx, ny, nz } = g;
  const N = nx * ny * nz;
  const dist = boundaryDistance3D(g);
  const E = new Uint8Array(N);
  for (let p = 0; p < N; p++) E[p] = g.mask[p] && dist[p] >= eps ? 1 : 0;
  const { labels, n } = label26(E, nx, ny, nz);
  const idx = ([k, i, j]: Voxel): number => (k * ny + i) * nx + j;
  const inb = ([k, i, j]: Voxel): boolean => k >= 0 && k < nz && i >= 0 && i < ny && j >= 0 && j < nx;
  const seedActive = seeds.map((s) => inb(s) && E[idx(s)] === 1);
  const seeded = new Set<number>();
  seeds.forEach((s, t) => seedActive[t] && seeded.add(labels[idx(s)]));
  // sınır vokselleri + 3B uzamsal hash
  const r = eps * (1 - STRICT_REL);
  const r2 = r * r;
  const cell = Math.max(1, Math.ceil(r));
  const cx = Math.ceil(nx / cell) + 2;
  const cy = Math.ceil(ny / cell) + 2;
  const buckets = new Map<number, number[]>();
  const pts: number[] = [];
  if (n > 1) {
    for (let k = 0; k < nz; k++)
      for (let i = 0; i < ny; i++)
        for (let j = 0; j < nx; j++) {
          const p = (k * ny + i) * nx + j;
          if (!E[p] || !isBoundary(E, nx, ny, nz, k, i, j)) continue;
          pts.push(p);
          const key = (((k / cell) | 0) * cy + ((i / cell) | 0)) * cx + ((j / cell) | 0);
          let b = buckets.get(key);
          if (!b) buckets.set(key, (b = []));
          b.push(p);
        }
  }
  const best = new Map<string, { a: number; b: number; dist: number }>();
  for (const p of pts) {
    const k = (p / (nx * ny)) | 0;
    const rem = p - k * nx * ny;
    const i = (rem / nx) | 0;
    const j = rem - i * nx;
    const ck = (k / cell) | 0;
    const ci = (i / cell) | 0;
    const cj = (j / cell) | 0;
    for (let ok = -1; ok <= 1; ok++)
      for (let oi = -1; oi <= 1; oi++)
        for (let oj = -1; oj <= 1; oj++) {
          const b = buckets.get(((ck + ok) * cy + (ci + oi)) * cx + (cj + oj));
          if (!b) continue;
          for (const q of b) {
            if (q <= p || labels[q] === labels[p]) continue;
            const qk = (q / (nx * ny)) | 0;
            const qr = q - qk * nx * ny;
            const qi = (qr / nx) | 0;
            const qj = qr - qi * nx;
            const d2 = (k - qk) ** 2 + (i - qi) ** 2 + (j - qj) ** 2;
            if (d2 > r2) continue;
            const a = Math.min(labels[p], labels[q]);
            const c = Math.max(labels[p], labels[q]);
            const key = `${a},${c}`;
            const dd = Math.sqrt(d2);
            const prev = best.get(key);
            if (!prev || dd < prev.dist) best.set(key, { a, b: c, dist: dd });
          }
        }
  }
  const edges = [...best.values()].sort((u, w) => u.a - w.a || u.b - w.b);
  const parent = new Int32Array(n + 1).map((_, t) => t);
  const find = (u: number): number => {
    while (parent[u] !== u) u = parent[u] = parent[parent[u]];
    return u;
  };
  for (const e of edges) parent[find(e.a)] = find(e.b);
  const roots = new Set([...seeded].map(find));
  const reached = new Set<number>();
  for (let t = 1; t <= n; t++) if (roots.has(find(t))) reached.add(t);
  const C = new Uint8Array(N);
  let anyC = false;
  for (let p = 0; p < N; p++)
    if (labels[p] && reached.has(labels[p])) {
      C[p] = 1;
      anyC = true;
    }
  const A = new Uint8Array(N);
  if (anyC) {
    const sq = edtSquared3D(C, nx, ny, nz);
    for (let p = 0; p < N; p++) A[p] = g.mask[p] && Math.sqrt(sq[p]) - 0.5 < eps ? 1 : 0;
  }
  let volOmega = 0;
  let volA = 0;
  for (let p = 0; p < N; p++) {
    volOmega += g.mask[p];
    volA += A[p];
  }
  return { eps, eroded: E, labels, nComponents: n, reached, edges, C, A, volOmega, volA, seedActive };
}

/** z < f(x, y) altgrafiği; (x, y) ∈ [0, X] × [0, Y], voksel boyutu h. */
export function rasterizeSurface(
  f: (x: number, y: number) => number,
  X: number,
  Y: number,
  Z: number,
  h: number,
): Grid3D {
  const nx = Math.round(X / h);
  const ny = Math.round(Y / h);
  const nz = Math.round(Z / h);
  const mask = new Uint8Array(nx * ny * nz);
  for (let i = 0; i < ny; i++)
    for (let j = 0; j < nx; j++) {
      const top = f((j + 0.5) * h, (i + 0.5) * h);
      for (let k = 0; k < nz; k++) if ((k + 0.5) * h < top) mask[(k * ny + i) * nx + j] = 1;
    }
  return { nx, ny, nz, mask };
}
