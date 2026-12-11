/** Çokgen rasterleştirme ve Önerme 8 / 8′ formülleri (dünya koordinatları). */

export type Pt = [number, number];
export type Ring = Pt[];

export interface World {
  /** dünya genişliği/yüksekliği ve piksel boyutu */
  width: number;
  height: number;
  px: number;
}

export function gridSize(world: World): { w: number; h: number } {
  return { w: Math.round(world.width / world.px), h: Math.round(world.height / world.px) };
}

/** Çift–tek kuralıyla piksel merkezi içerme; birden fazla halka (bileşen/delik) desteklenir. */
export function rasterize(rings: Ring[], world: World): Uint8Array {
  const { w, h } = gridSize(world);
  const mask = new Uint8Array(w * h);
  for (let row = 0; row < h; row++) {
    const y = (row + 0.5) * world.px;
    const xs: number[] = [];
    for (const ring of rings) {
      for (let i = 0; i < ring.length; i++) {
        const [x1, y1] = ring[i];
        const [x2, y2] = ring[(i + 1) % ring.length];
        if (y1 > y !== y2 > y) xs.push(x1 + ((y - y1) * (x2 - x1)) / (y2 - y1));
      }
    }
    xs.sort((a, b) => a - b);
    for (let k = 0; k + 1 < xs.length; k += 2) {
      const c0 = Math.max(0, Math.ceil(xs[k] / world.px - 0.5));
      const c1 = Math.min(w - 1, Math.floor(xs[k + 1] / world.px - 0.5));
      for (let c = c0; c <= c1; c++) mask[row * w + c] ^= 1;
    }
  }
  return mask;
}

/** y < f(x) altgrafiği (her sütunun merkezinde). */
export function rasterizeFunction(f: (x: number) => number, world: World): Uint8Array {
  const { w, h } = gridSize(world);
  const mask = new Uint8Array(w * h);
  for (let c = 0; c < w; c++) {
    const top = f((c + 0.5) * world.px);
    for (let row = 0; row < h; row++) if ((row + 0.5) * world.px < top) mask[row * w + c] = 1;
  }
  return mask;
}

export function signedArea(ring: Ring): number {
  let s = 0;
  for (let i = 0; i < ring.length; i++) {
    const [x1, y1] = ring[i];
    const [x2, y2] = ring[(i + 1) % ring.length];
    s += x1 * y2 - x2 * y1;
  }
  return s / 2;
}

/** Bölge solda kalacak biçimde (CCW) köşe dönme açıları β = π − θ. */
export function turningAngles(ring: Ring): number[] {
  const r = signedArea(ring) < 0 ? [...ring].reverse() : ring;
  const n = r.length;
  return r.map((p, i) => {
    const a = r[(i - 1 + n) % n];
    const b = r[(i + 1) % n];
    const ux = p[0] - a[0];
    const uy = p[1] - a[1];
    const vx = b[0] - p[0];
    const vy = b[1] - p[1];
    return Math.atan2(ux * vy - uy * vx, ux * vx + uy * vy);
  });
}

export const cornerLoss = (beta: number): number => Math.tan(beta / 2) - beta / 2;

/** Önerme 8′: ε² Σ_{β>0} g(β) (konvekste Önerme 8'in kendisi). */
export function prop8Error(rings: Ring[], eps: number): number {
  let s = 0;
  for (const ring of rings) for (const b of turningAngles(ring)) if (b > 1e-12) s += cornerLoss(b);
  return eps * eps * s;
}

function segDist(p: Pt, q: Pt, a: Pt, b: Pt): number {
  const pointSeg = (x: Pt, u: Pt, v: Pt): number => {
    const dx = v[0] - u[0];
    const dy = v[1] - u[1];
    const l2 = dx * dx + dy * dy;
    const t = l2 > 0 ? Math.max(0, Math.min(1, ((x[0] - u[0]) * dx + (x[1] - u[1]) * dy) / l2)) : 0;
    return Math.hypot(x[0] - u[0] - t * dx, x[1] - u[1] - t * dy);
  };
  const cross = (o: Pt, u: Pt, v: Pt): number => (u[0] - o[0]) * (v[1] - o[1]) - (u[1] - o[1]) * (v[0] - o[0]);
  const d1 = cross(p, q, a);
  const d2 = cross(p, q, b);
  const d3 = cross(a, b, p);
  const d4 = cross(a, b, q);
  if (d1 * d2 < 0 && d3 * d4 < 0) return 0;
  return Math.min(pointSeg(p, a, b), pointSeg(q, a, b), pointSeg(a, p, q), pointSeg(b, p, q));
}

/** Önerme 8′'nün yeterli koşulu: ε ≤ min(kenar koşulu, ρ/2). */
export function prop8Sufficient(rings: Ring[]): number {
  let best = Infinity;
  const edges: { p: Pt; q: Pt; ring: number; i: number; j: number }[] = [];
  rings.forEach((ring0, ri) => {
    const ring = signedArea(ring0) < 0 ? [...ring0].reverse() : ring0;
    const tau = turningAngles(ring).map((b) => (b > 0 ? Math.tan(b / 2) : 0));
    const n = ring.length;
    for (let i = 0; i < n; i++) {
      const j = (i + 1) % n;
      const L = Math.hypot(ring[j][0] - ring[i][0], ring[j][1] - ring[i][1]);
      const den = tau[i] + tau[j];
      if (den > 0) best = Math.min(best, L / den);
      edges.push({ p: ring[i], q: ring[j], ring: ri, i, j });
    }
  });
  for (let a = 0; a < edges.length; a++)
    for (let b = a + 1; b < edges.length; b++) {
      const e = edges[a];
      const f = edges[b];
      if (e.ring === f.ring && new Set([e.i, e.j, f.i, f.j]).size < 4) continue;
      best = Math.min(best, segDist(e.p, e.q, f.p, f.q) / 2);
    }
  return best;
}
