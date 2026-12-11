// @vitest-environment jsdom
import { beforeAll, describe, expect, it } from "vitest";
import { createApp } from "../src/ui/app";

beforeAll(() => {
  // jsdom'da Canvas yok: işlemsiz 2D bağlam taklidi
  const noop = (): void => {};
  const ctx = new Proxy(
    {},
    {
      get: (_t, prop) => {
        if (prop === "createImageData") return (w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4), width: w, height: h });
        return noop;
      },
      set: () => true,
    },
  );
  HTMLCanvasElement.prototype.getContext = (() => ctx) as unknown as HTMLCanvasElement["getContext"];
});

describe("UI", () => {
  it("şablon, ε kaydırıcısı ve metrikler", () => {
    const root = document.createElement("div");
    document.body.append(root);
    const app = createApp(root);
    const m = app.metrics();
    expect(Number(m["μ(Ω)"])).toBeGreaterThan(4);
    app.setEps(0.1);
    const err = Number(app.metrics()["mutlak hata"]);
    expect(err).toBeGreaterThan(0.7 * (4 - Math.PI) * 0.01);
    expect(err).toBeLessThan(1.3 * (4 - Math.PI) * 0.01);
    expect(root.querySelector("[data-testid=metrics]")?.textContent).toContain("Önerme 8′ tahmini");
    app.destroy();
  });

  it("dar boğaz: sıçrama penceresinde Ω₋ε kopuk ama zincir atlar, dışında atlamaz", () => {
    const root = document.createElement("div");
    const app = createApp(root);
    app.setTemplate("neck");
    app.setEps(0.155);
    let r = app.state.result!;
    expect(r.nComponents).toBe(2);
    expect(r.edges.length).toBe(1);
    expect(r.reached.size).toBe(2);
    app.setEps(0.17);
    r = app.state.result!;
    expect(r.nComponents).toBe(2);
    expect(r.reached.size).toBe(1);
    app.setEps(0.14);
    expect(app.state.result!.nComponents).toBe(1);
    app.destroy();
  });

  it("dar boğaz şablonunda zincir animasyonu adım gösterir", () => {
    const root = document.createElement("div");
    const app = createApp(root);
    app.setTemplate("neck");
    app.setEps(0.08);
    app.playChain();
    expect(app.metrics()["zincir adımı"]).toMatch(/^C0 \/ C\d+$/);
    app.destroy();
  });

  it("SVC: çekirdeksiz bileşenler ulaşılmaz", () => {
    const root = document.createElement("div");
    const app = createApp(root);
    app.setTemplate("svc");
    app.setEps(0.03);
    const r = app.state.result;
    expect(r).not.toBeNull();
    expect(r!.reached.size).toBe(1);
    expect(r!.nComponents).toBe(16);
    app.destroy();
  });
});
