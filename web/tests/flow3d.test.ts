/** 3B motor: Python `grid3d` ile bit düzeyinde eşlik + kutu formülüne yakınsama. */
import { describe, expect, it } from "vitest";
import { edtSquared3D, flow3d, rasterizeSurface } from "../src/engine/flow3d";
import { SURFACES, box3dError } from "../src/engine/surfaces";
import cases from "./fixtures/parity3d.json";

interface Case {
  name: string;
  nx: number;
  ny: number;
  nz: number;
  eps: number;
  mask: string;
  seed: [number, number, number];
  expected: { nComponents: number; reached: number[]; edges: [number, number, number][]; countE: number; countC: number; countA: number };
}

describe("Python grid3d ↔ TypeScript flow3d", () => {
  for (const c of cases as Case[]) {
    it(c.name, () => {
      const mask = Uint8Array.from(c.mask, (ch) => (ch === "1" ? 1 : 0));
      const r = flow3d({ nx: c.nx, ny: c.ny, nz: c.nz, mask }, c.eps, [c.seed]);
      const sum = (a: Uint8Array): number => a.reduce((s, v) => s + v, 0);
      expect(r.nComponents).toBe(c.expected.nComponents);
      expect([...r.reached].sort((a, b) => a - b)).toEqual(c.expected.reached);
      expect(r.edges.map((e) => [e.a, e.b])).toEqual(c.expected.edges.map((e) => [e[0], e[1]]));
      r.edges.forEach((e, i) => expect(e.dist).toBeCloseTo(c.expected.edges[i][2], 10));
      expect(sum(r.eroded)).toBe(c.expected.countE);
      expect(sum(r.C)).toBe(c.expected.countC);
      expect(sum(r.A)).toBe(c.expected.countA);
    });
  }
});

describe("3B EDT", () => {
  it("kaba kuvvetle aynı", () => {
    const [nx, ny, nz] = [7, 6, 5];
    const t = new Uint8Array(nx * ny * nz);
    [3, 50, 77, 120, 199].forEach((p) => (t[p] = 1));
    const d = edtSquared3D(t, nx, ny, nz);
    for (let p = 0; p < t.length; p++) {
      const k = Math.floor(p / (nx * ny));
      const i = Math.floor((p % (nx * ny)) / nx);
      const j = p % nx;
      let best = Infinity;
      for (let q = 0; q < t.length; q++)
        if (t[q]) {
          const qk = Math.floor(q / (nx * ny));
          const qi = Math.floor((q % (nx * ny)) / nx);
          best = Math.min(best, (k - qk) ** 2 + (i - qi) ** 2 + (j - (q % nx)) ** 2);
        }
      expect(d[p]).toBe(best);
    }
  });
});

describe("3B kutu", () => {
  it("hata (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³'e yakın", () => {
    const h = 1 / 24;
    const g = rasterizeSurface(() => 0.6, 1, 0.8, 0.6, h);
    const e = 0.0937;
    const r = flow3d(g, e / h, [[7, 9, 12]]);
    const err = (r.volOmega - r.volA) * h ** 3;
    expect(Math.abs(err / box3dError(1, 0.8, 0.6, e)! - 1)).toBeLessThan(0.1);
  });
});

describe("3B vadi boğazı şablonu (web ızgarası, h = 1/28)", () => {
  const H = 1 / 28;
  const hills = SURFACES.find((s) => s.id === "hills")!;
  const g = rasterizeSurface(hills.f, 4, 3, hills.zmax, H);
  const seed: [number, number, number] = [Math.floor(0.6 / H), Math.floor(1.5 / H), Math.floor(0.8 / H)];
  it("ε = 0.355: Ω₋ε kopuk ama zincir atlar", () => {
    const r = flow3d(g, 0.355 / H, [seed]);
    expect(r.nComponents).toBe(2);
    expect(r.edges.length).toBe(1);
    expect(r.reached.size).toBe(2);
  });
  it("ε = 0.39 > (4 − 2√3)g: atlamaz", () => {
    const r = flow3d(g, 0.39 / H, [seed]);
    expect(r.nComponents).toBe(2);
    expect(r.reached.size).toBe(1);
  });
});
