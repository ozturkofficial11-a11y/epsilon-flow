import { describe, expect, it } from "vitest";
import { chainLevels, flow } from "../src/engine/flow";
import { type Ring, type World, prop8Error, prop8Sufficient, rasterize } from "../src/engine/geometry";

const world = (width: number, height: number, px: number): World => ({ width, height, px });

function box(x0: number, y0: number, x1: number, y1: number): Ring {
  return [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
}

describe("Örnek 9: dikdörtgen", () => {
  it("hata (4 − π)ε²'ye yakınsar", () => {
    const W = world(3, 1, 1 / 400);
    const mask = rasterize([box(0, 0, 3, 1)], W);
    const r = flow({ w: 1200, h: 400, mask }, 0.1037 / W.px, [[200, 600]]);
    const err = (r.areaOmega - r.areaA) * W.px * W.px;
    const ratio = err / ((4 - Math.PI) * 0.1037 ** 2);
    // ε/h = 41.5: ayrıklaştırma hatası ~%7 (2× ve 4× çözünürlükte %1.7 / %0.9).
    expect(Math.abs(ratio - 1)).toBeLessThan(0.1);
    // Python grid motoru aynı kurulumda: 0.9262221789005257 (bkz. tests/test_cross_validation.py)
    expect(ratio).toBeCloseTo(0.9262221789005257, 9);
    expect(prop8Error([box(0, 0, 3, 1)], 0.1037)).toBeCloseTo((4 - Math.PI) * 0.1037 ** 2, 12);
  });
});

describe("dar boğaz: koridor L = 0.5ε atlar, 1.5ε atlamaz", () => {
  const eps = 0.1;
  const wNeck = 1.98 * eps;
  for (const [L, hops] of [[0.5 * eps, true], [1.5 * eps, false]] as const) {
    it(`L = ${L / eps}ε → ${hops ? "atlar" : "atlamaz"}`, () => {
      const W = world(2 + L, 1, eps / 60);
      const rings = [
        [
          [0, 0], [1, 0], [1, 0.5 - wNeck / 2], [1 + L, 0.5 - wNeck / 2], [1 + L, 0], [2 + L, 0],
          [2 + L, 1], [1 + L, 1], [1 + L, 0.5 + wNeck / 2], [1, 0.5 + wNeck / 2], [1, 1], [0, 1],
        ] as Ring,
      ];
      const w = Math.round((2 + L) / W.px);
      const h = Math.round(1 / W.px);
      const r = flow({ w, h, mask: rasterize(rings, W) }, eps / W.px, [[Math.floor(0.5 / W.px), Math.floor(0.5 / W.px)]]);
      expect(r.nComponents).toBe(2);
      expect(r.reached.size === 2).toBe(hops);
    });
  }
});

describe("çekirdeksiz bileşen", () => {
  it("ayrık ikinci kare hiçbir ε için dolmaz", () => {
    const W = world(2.01, 1, 1 / 150);
    const mask = rasterize([box(0, 0, 1, 1), box(1.01, 0, 2.01, 1)], W);
    const w = Math.round(2.01 / W.px);
    for (const e of [0.03, 0.08, 0.2, 0.45]) {
      const r = flow({ w, h: 150, mask }, e / W.px, [[75, 75]]);
      for (let y = 0; y < 150; y++)
        for (let x = Math.ceil(1.005 / W.px); x < w; x++) expect(r.A[y * w + x]).toBe(0);
    }
  });
});

describe("zincir seviyeleri", () => {
  it("C₀ ⊂ C₁ ⊂ … ve son seviye flow().C ile aynı", () => {
    const W = world(2.2, 1, 1 / 100);
    const rings = [[[0, 0], [1, 0], [1, 0.4], [1.2, 0.4], [1.2, 0], [2.2, 0], [2.2, 1], [0, 1]] as Ring];
    const grid = { w: 220, h: 100, mask: rasterize(rings, W) };
    const lv = chainLevels(grid, 9.3, [[70, 30]]);
    for (let k = 1; k < lv.length; k++) for (let i = 0; i < lv[k].length; i++) expect(lv[k][i] >= lv[k - 1][i]).toBe(true);
    expect(Array.from(lv[lv.length - 1])).toEqual(Array.from(flow(grid, 9.3, [[70, 30]]).C));
  });
  it("ε ≤ √2 piksel reddedilir", () => {
    expect(() => flow({ w: 4, h: 4, mask: new Uint8Array(16).fill(1) }, 1.2, [])).toThrow();
  });
});

describe("Önerme 8′ yeterli koşulu", () => {
  it("L-şeklinde ρ/2 = 0.5", () => {
    const L: Ring = [[0, 0], [2, 0], [2, 1], [1, 1], [1, 2], [0, 2]];
    expect(prop8Sufficient([L])).toBeCloseTo(0.5, 12);
  });
});
