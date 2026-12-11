/** ε-akışı laboratuvarı: şablonlar, çizim, ε kaydırıcısı, zincir animasyonu, canlı metrikler. */

import { type FlowResult, type Grid, type Pixel, chainLevels, dilateLevel, flow } from "../engine/flow";
import { type Pt, type Ring, type World, gridSize, prop8Error, prop8Sufficient, rasterize } from "../engine/geometry";
import { TEMPLATES, WORLD_SIZE } from "../engine/templates";
import { type Series, drawLogLog } from "./chart";

const THEME = {
  surface: "#191919",
  panel: "#222326",
  text: "#efefef",
  muted: "#9c9c9c",
  grid: "#33353a",
  omega: [52, 56, 64] as const, // Ω
  eroded: [156, 156, 156] as const, // Ω₋ε sınırı
  C: [132, 185, 243] as const, // C_∞ sınırı (açık mavi)
  A: [51, 140, 237] as const, // A_∞ (dark slot 1)
  hop: "#e76624", // dark slot 2
  seed: "#efefef",
};

export interface AppState {
  templateId: string;
  rings: Ring[] | null;
  grid: Grid;
  seeds: Pt[];
  epsWorld: number;
  mode: "seed" | "draw";
  drawing: Pt[];
  result: FlowResult | null;
  error: string | null;
  layers: { eroded: boolean; C: boolean; A: boolean };
  playing: number | null;
  step: number | null;
}

export interface App {
  state: AppState;
  setTemplate(id: string): void;
  setEps(epsWorld: number): void;
  update(): void;
  playChain(): void;
  metrics(): Record<string, string>;
  destroy(): void;
}

const WORLD: World = { width: WORLD_SIZE.width, height: WORLD_SIZE.height, px: 1 / 200 };

function el<K extends keyof HTMLElementTagNameMap>(
  tag: K,
  attrs: Record<string, string> = {},
  text = "",
): HTMLElementTagNameMap[K] {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text) e.textContent = text;
  return e;
}

function toPixel(p: Pt): Pixel {
  return [Math.floor(p[1] / WORLD.px), Math.floor(p[0] / WORLD.px)];
}

function fmt(v: number): string {
  if (!Number.isFinite(v)) return "—";
  const a = Math.abs(v);
  return a !== 0 && (a < 1e-3 || a >= 1e4) ? v.toExponential(3) : v.toFixed(5);
}

export function createApp(root: HTMLElement): App {
  const { w, h } = gridSize(WORLD);
  root.innerHTML = "";
  root.classList.add("lab");

  // ---------------------------------------------------------------- yerleşim
  const header = el("header");
  header.append(el("h1", {}, "ε-akışı laboratuvarı"));
  header.append(el("p", { class: "sub" }, "C₀ = S ∩ Ω₋ε · C_{n+1} = {p ∈ Ω₋ε : ‖p − q‖ < ε} · A = ⋃ B(p, ε)"));
  const controls = el("div", { class: "controls" });
  const select = el("select", { "aria-label": "Şablon", "data-testid": "template" });
  for (const t of TEMPLATES) select.append(el("option", { value: t.id }, t.name));
  select.append(el("option", { value: "custom" }, "Özel çokgen (çiz)"));
  const epsInput = el("input", {
    type: "range",
    min: "-1.9",
    max: "-0.4",
    step: "0.005",
    value: "-1.0",
    "aria-label": "log10 ε",
    "data-testid": "eps",
  });
  const epsLabel = el("output", { class: "eps-label" });
  const modeSeed = el("button", { "data-testid": "mode-seed", class: "on" }, "Çekirdek ekle");
  const modeDraw = el("button", { "data-testid": "mode-draw" }, "Çokgen çiz");
  const clearSeeds = el("button", {}, "Çekirdekleri sil");
  const play = el("button", { "data-testid": "play", class: "primary" }, "▶ Zincir adımını oynat");
  const toggles = el("div", { class: "toggles" });
  const layerBoxes: Record<string, HTMLInputElement> = {};
  for (const [key, label] of [
    ["eroded", "Ω₋ε"],
    ["C", "C∞"],
    ["A", "A∞"],
  ] as const) {
    const box = el("input", { type: "checkbox", checked: "" });
    layerBoxes[key] = box;
    const lab = el("label");
    lab.append(box, document.createTextNode(` ${label}`));
    toggles.append(lab);
  }
  controls.append(select, el("span", { class: "lbl" }, "ε"), epsInput, epsLabel, modeSeed, modeDraw, clearSeeds, play, toggles);

  const main = el("main");
  const stage = el("div", { class: "stage" });
  const canvas = el("canvas", { width: String(w), height: String(h), "data-testid": "canvas" });
  const hint = el("p", { class: "hint" });
  const desc = el("p", { class: "desc" });
  stage.append(canvas, hint, desc);
  const side = el("aside");
  const metricsBox = el("dl", { class: "metrics", "data-testid": "metrics" });
  const chartCanvas = el("canvas", { width: "320", height: "200", class: "chart" });
  const legend = el("div", { class: "legend" });
  side.append(el("h2", {}, "Canlı metrikler"), metricsBox, el("h2", {}, "Yakınsama: μ(Ω) − μ(A) – ε"), chartCanvas, legend);
  main.append(stage, side);
  root.append(header, controls, main);

  const ctx = canvas.getContext("2d") as CanvasRenderingContext2D;
  const chartCtx = chartCanvas.getContext("2d") as CanvasRenderingContext2D;

  const state: AppState = {
    templateId: TEMPLATES[0].id,
    rings: null,
    grid: { w, h, mask: new Uint8Array(w * h) },
    seeds: [],
    epsWorld: 10 ** Number(epsInput.value),
    mode: "seed",
    drawing: [],
    result: null,
    error: null,
    layers: { eroded: true, C: true, A: true },
    playing: null,
    step: null,
  };
  let sweep: Series[] = [];
  let levels: Uint8Array[] = [];

  // ---------------------------------------------------------------- hesap
  const epsPx = (): number => state.epsWorld / WORLD.px;

  function compute(): void {
    state.error = null;
    try {
      state.result = flow(state.grid, epsPx(), state.seeds.map(toPixel));
    } catch (e) {
      state.result = null;
      state.error = (e as Error).message;
    }
  }

  function computeSweep(): void {
    const lo = 10 ** Number(epsInput.min);
    const hi = 10 ** Number(epsInput.max);
    const pts: [number, number][] = [];
    const est: [number, number][] = [];
    const px2 = WORLD.px * WORLD.px;
    for (let k = 0; k < 14; k++) {
      const e = lo * (hi / lo) ** (k / 13);
      try {
        const r = flow(state.grid, e / WORLD.px, state.seeds.map(toPixel));
        pts.push([e, (r.areaOmega - r.areaA) * px2]);
      } catch {
        /* çözünürlük sınırı */
      }
      if (state.rings) est.push([e, prop8Error(state.rings, e)]);
    }
    sweep = [{ label: "ızgara E(ε)", color: `rgb(${THEME.A.join(",")})`, points: pts }];
    if (est.length) sweep.push({ label: "Önerme 8′ ε²Σg(β⁺)", color: THEME.muted, dash: [5, 4], points: est });
  }

  function metrics(): Record<string, string> {
    const r = state.result;
    const px2 = WORLD.px * WORLD.px;
    const out: Record<string, string> = {
      ε: `${fmt(state.epsWorld)} (ε/h = ${epsPx().toFixed(1)})`,
      "μ(Ω)": fmt(r ? r.areaOmega * px2 : NaN),
      "μ(A∞ε)": fmt(r ? r.areaA * px2 : NaN),
      "mutlak hata": fmt(r ? (r.areaOmega - r.areaA) * px2 : NaN),
      "Ω₋ε bileşeni": r ? String(r.nComponents) : "—",
      "ε-sıçraması": r ? String(r.edges.length) : "—",
      "ulaşılan bileşen": r ? `${r.reached.size} / ${r.nComponents}` : "—",
    };
    if (state.rings) {
      const e0 = prop8Sufficient(state.rings);
      const valid = state.epsWorld <= e0;
      out["Önerme 8′ tahmini"] = `${fmt(prop8Error(state.rings, state.epsWorld))}${valid ? "" : " (ε > ε₀: geçersiz)"}`;
      out["ε₀ (yeterli)"] = fmt(e0);
    } else {
      out["Önerme 8′ tahmini"] = "— (çokgen değil)";
    }
    if (state.step !== null) out["zincir adımı"] = `C${state.step} / C${levels.length - 1}`;
    if (epsPx() < 20) out["çözünürlük"] = `ε/h = ${epsPx().toFixed(1)} < 20: ayrıklaştırma hatası büyük`;
    if (state.error) out.uyarı = state.error;
    return out;
  }

  // ---------------------------------------------------------------- çizim
  function render(): void {
    const img = ctx.createImageData(w, h);
    const d = img.data;
    const r = state.result;
    let C: Uint8Array | null = r ? r.C : null;
    let A: Uint8Array | null = r ? r.A : null;
    if (state.step !== null && levels.length) {
      C = levels[state.step];
      A = dilateLevel(state.grid, C, epsPx());
    }
    const E = r ? r.eroded : null;
    const isEdge = (arr: Uint8Array, p: number, x: number, y: number): boolean =>
      arr[p] === 1 &&
      (x === 0 || y === 0 || x === w - 1 || y === h - 1 || !arr[p - 1] || !arr[p + 1] || !arr[p - w] || !arr[p + w]);
    for (let y = 0; y < h; y++) {
      for (let x = 0; x < w; x++) {
        const p = y * w + x;
        const o = ((h - 1 - y) * w + x) * 4; // satır 0 = alt
        let c: readonly number[] = [25, 25, 25];
        if (state.grid.mask[p]) c = THEME.omega;
        if (state.layers.A && A && A[p]) c = THEME.A;
        if (state.layers.eroded && E && isEdge(E, p, x, y)) c = THEME.eroded;
        if (state.layers.C && C && isEdge(C, p, x, y)) c = THEME.C;
        d[o] = c[0];
        d[o + 1] = c[1];
        d[o + 2] = c[2];
        d[o + 3] = 255;
      }
    }
    ctx.putImageData(img, 0, 0);
    // ε-sıçramaları: bileşenler arası kenarlar (turuncu)
    if (r && state.step === null) {
      ctx.strokeStyle = THEME.hop;
      ctx.lineWidth = 2;
      for (const e of r.edges) {
        const pa = centroid(r.labels, e.a);
        const pb = centroid(r.labels, e.b);
        if (!pa || !pb) continue;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        ctx.moveTo(pa[0], h - pa[1]);
        ctx.lineTo(pb[0], h - pb[1]);
        ctx.stroke();
      }
      ctx.setLineDash([]);
    }
    for (const s of state.seeds) {
      const [row, col] = toPixel(s);
      const active = r ? r.seedActive[state.seeds.indexOf(s)] : false;
      ctx.beginPath();
      ctx.arc(col, h - row, 4, 0, 2 * Math.PI);
      ctx.fillStyle = active ? THEME.seed : THEME.surface;
      ctx.strokeStyle = THEME.seed;
      ctx.lineWidth = 2;
      ctx.fill();
      ctx.stroke();
    }
    if (state.drawing.length) {
      ctx.strokeStyle = THEME.hop;
      ctx.lineWidth = 2;
      ctx.beginPath();
      state.drawing.forEach(([x, y], i) => {
        const X = x / WORLD.px;
        const Y = h - y / WORLD.px;
        i ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y);
      });
      ctx.stroke();
    }
    metricsBox.innerHTML = "";
    for (const [k, v] of Object.entries(metrics())) metricsBox.append(el("dt", {}, k), el("dd", {}, v));
    epsLabel.textContent = `${fmt(state.epsWorld)}`;
    const r2 = state.result;
    const px2 = WORLD.px * WORLD.px;
    drawLogLog(
      chartCtx,
      chartCanvas.width,
      chartCanvas.height,
      sweep,
      r2 ? [state.epsWorld, (r2.areaOmega - r2.areaA) * px2] : null,
      { text: THEME.text, muted: THEME.muted, grid: THEME.grid, surface: THEME.surface },
    );
    legend.innerHTML = "";
    for (const s of sweep) {
      const item = el("span", { class: "key" });
      const sw = el("i");
      sw.style.borderTop = `2px ${s.dash ? "dashed" : "solid"} ${s.color}`;
      item.append(sw, document.createTextNode(s.label));
      legend.append(item);
    }
    hint.textContent =
      state.mode === "draw"
        ? "Çizim: tıklayarak köşe ekle, çift tıkla kapat."
        : "Tıkla: çekirdek ekle (içi dolu = S ∩ Ω₋ε, boş = Ω₋ε dışında). Turuncu kesik çizgi: ε-sıçraması.";
  }

  const centroidCache = new Map<string, [number, number] | null>();
  function centroid(labels: Int32Array, k: number): [number, number] | null {
    const key = `${state.result?.eps}:${k}`;
    if (centroidCache.has(key)) return centroidCache.get(key) ?? null;
    let sx = 0;
    let sy = 0;
    let n = 0;
    for (let i = 0; i < labels.length; i++)
      if (labels[i] === k) {
        sx += i % w;
        sy += (i / w) | 0;
        n++;
      }
    const c: [number, number] | null = n ? [sx / n, sy / n] : null;
    centroidCache.set(key, c);
    return c;
  }

  // ---------------------------------------------------------------- eylemler
  function update(full = true): void {
    stopPlay();
    centroidCache.clear();
    compute();
    if (full) computeSweep();
    render();
  }

  function setTemplate(id: string): void {
    state.templateId = id;
    state.drawing = [];
    if (id === "custom") {
      state.rings = null;
      state.grid = { w, h, mask: new Uint8Array(w * h) };
      state.seeds = [];
      state.mode = "draw";
      desc.textContent = "Fareyle çokgen çiz; sonra çekirdek ekle.";
    } else {
      const t = TEMPLATES.find((x) => x.id === id) ?? TEMPLATES[0];
      state.rings = t.rings;
      state.grid = { w, h, mask: t.mask(WORLD) };
      state.seeds = t.seeds.map((p) => [p[0], p[1]] as Pt);
      state.mode = "seed";
      desc.textContent = t.description;
    }
    modeSeed.classList.toggle("on", state.mode === "seed");
    modeDraw.classList.toggle("on", state.mode === "draw");
    select.value = id;
    update();
  }

  function setEps(e: number): void {
    state.epsWorld = e;
    epsInput.value = String(Math.log10(e));
    update(false);
  }

  function stopPlay(): void {
    if (state.playing !== null) clearInterval(state.playing);
    state.playing = null;
    state.step = null;
    play.textContent = "▶ Zincir adımını oynat";
  }

  function playChain(): void {
    if (state.playing !== null) {
      stopPlay();
      render();
      return;
    }
    try {
      levels = chainLevels(state.grid, epsPx(), state.seeds.map(toPixel));
    } catch (e) {
      state.error = (e as Error).message;
      render();
      return;
    }
    state.step = 0;
    play.textContent = "■ Durdur";
    render();
    state.playing = window.setInterval(() => {
      if (state.step === null) return;
      if (state.step >= levels.length - 1) {
        if (state.playing !== null) clearInterval(state.playing);
        state.playing = null;
        play.textContent = "▶ Zincir adımını oynat";
        render();
        return;
      }
      state.step++;
      render();
    }, 140);
  }

  function worldAt(ev: MouseEvent): Pt {
    const rect = canvas.getBoundingClientRect();
    const sx = rect.width ? w / rect.width : 1;
    const sy = rect.height ? h / rect.height : 1;
    const x = (ev.clientX - rect.left) * sx;
    const y = h - (ev.clientY - rect.top) * sy;
    return [x * WORLD.px, y * WORLD.px];
  }

  canvas.addEventListener("click", (ev) => {
    const p = worldAt(ev);
    if (state.mode === "draw") {
      state.drawing.push(p);
      render();
      return;
    }
    const [row, col] = toPixel(p);
    if (row >= 0 && row < h && col >= 0 && col < w && state.grid.mask[row * w + col]) {
      state.seeds.push(p);
      update();
    }
  });
  canvas.addEventListener("dblclick", () => {
    // Çift tıklama iki ek "click" üretir: ardışık (≈ aynı) köşeleri ayıkla.
    const ring: Pt[] = [];
    for (const p of state.drawing) {
      const q = ring[ring.length - 1];
      if (!q || Math.hypot(p[0] - q[0], p[1] - q[1]) > 2 * WORLD.px) ring.push(p);
    }
    if (state.mode !== "draw" || ring.length < 3) return;
    state.rings = [ring];
    state.grid = { w, h, mask: rasterize([ring], WORLD) };
    state.drawing = [];
    state.mode = "seed";
    modeSeed.classList.add("on");
    modeDraw.classList.remove("on");
    update();
  });
  select.addEventListener("change", () => setTemplate(select.value));
  epsInput.addEventListener("input", () => setEps(10 ** Number(epsInput.value)));
  modeSeed.addEventListener("click", () => {
    state.mode = "seed";
    modeSeed.classList.add("on");
    modeDraw.classList.remove("on");
    render();
  });
  modeDraw.addEventListener("click", () => {
    state.mode = "draw";
    state.drawing = [];
    modeDraw.classList.add("on");
    modeSeed.classList.remove("on");
    render();
  });
  clearSeeds.addEventListener("click", () => {
    state.seeds = [];
    update();
  });
  play.addEventListener("click", playChain);
  for (const [key, box] of Object.entries(layerBoxes)) {
    box.addEventListener("change", () => {
      state.layers[key as keyof AppState["layers"]] = box.checked;
      render();
    });
  }

  setTemplate(state.templateId);
  return {
    state,
    setTemplate,
    setEps,
    update: () => update(),
    playChain,
    metrics,
    destroy: () => stopPlay(),
  };
}
