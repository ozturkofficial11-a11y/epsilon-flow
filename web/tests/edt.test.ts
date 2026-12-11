import { describe, expect, it } from "vitest";
import { edtSquared } from "../src/engine/edt";

function brute(t: Uint8Array, w: number, h: number): Float64Array {
  const out = new Float64Array(w * h);
  for (let y = 0; y < h; y++)
    for (let x = 0; x < w; x++) {
      let best = 1e20;
      for (let yy = 0; yy < h; yy++)
        for (let xx = 0; xx < w; xx++)
          if (t[yy * w + xx]) best = Math.min(best, (x - xx) ** 2 + (y - yy) ** 2);
      out[y * w + x] = best;
    }
  return out;
}

describe("edtSquared", () => {
  it("rastgele maskelerde kaba kuvvetle birebir aynı", () => {
    let seed = 7;
    const rnd = (): number => ((seed = (seed * 16807) % 2147483647) / 2147483647);
    for (let trial = 0; trial < 20; trial++) {
      const w = 5 + Math.floor(rnd() * 20);
      const h = 5 + Math.floor(rnd() * 20);
      const t = new Uint8Array(w * h).map(() => (rnd() < 0.08 ? 1 : 0));
      t[0] = 1;
      expect(Array.from(edtSquared(t, w, h))).toEqual(Array.from(brute(t, w, h)));
    }
  });
});
