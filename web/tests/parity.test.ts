/** Python `epsilon_flow.grid` (KD-Tree) ile TypeScript motorunun birebir eşliği. */
import { describe, expect, it } from "vitest";
import { chainLevels, flow } from "../src/engine/flow";
import cases from "./fixtures/parity.json";

interface Case {
  name: string;
  w: number;
  h: number;
  eps: number;
  mask: string;
  seeds: [number, number][];
  expected: {
    nComponents: number;
    reached: number[];
    edges: [number, number, number][];
    countE: number;
    countC: number;
    countA: number;
    levels: number;
  };
}

describe("Python ↔ TypeScript eşliği", () => {
  for (const c of cases as Case[]) {
    it(c.name, () => {
      const mask = Uint8Array.from(c.mask, (ch) => (ch === "1" ? 1 : 0));
      const grid = { w: c.w, h: c.h, mask };
      const r = flow(grid, c.eps, c.seeds);
      const sum = (a: Uint8Array): number => a.reduce((s, v) => s + v, 0);
      expect(r.nComponents).toBe(c.expected.nComponents);
      expect([...r.reached].sort((a, b) => a - b)).toEqual(c.expected.reached);
      expect(r.edges.map((e) => [e.a, e.b])).toEqual(c.expected.edges.map((e) => [e[0], e[1]]));
      r.edges.forEach((e, i) => expect(e.dist).toBeCloseTo(c.expected.edges[i][2], 10));
      expect(sum(r.eroded)).toBe(c.expected.countE);
      expect(sum(r.C)).toBe(c.expected.countC);
      expect(sum(r.A)).toBe(c.expected.countA);
      expect(chainLevels(grid, c.eps, c.seeds).length).toBe(c.expected.levels);
    });
  }
});
