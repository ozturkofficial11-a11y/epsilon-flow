/** 3B sekmesi: Three.js ile yüzey, Ω₋ε çekirdek bulutu, A_∞^ε hacmi, kesit düzlemi ve ε kaydırıcısı. */

import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { type Flow3DResult, type Grid3D, flow3d, rasterizeSurface } from "../engine/flow3d";
import { SURFACES, SURF_X, SURF_Y, type Surface } from "../engine/surfaces";

const H = 1 / 28; // voksel boyutu (dünya birimi): 112 × 84 × ~56 voksel

export interface View3D {
  setSurface(id: string): void;
  setEps(e: number): void;
  setCut(fraction: number): void;
  result(): Flow3DResult | null;
  metrics(): Record<string, string>;
  dispose(): void;
}

function fmt(v: number): string {
  if (!Number.isFinite(v)) return "—";
  const a = Math.abs(v);
  return a !== 0 && (a < 1e-3 || a >= 1e4) ? v.toExponential(3) : v.toFixed(4);
}

function el<K extends keyof HTMLElementTagNameMap>(tag: K, attrs: Record<string, string> = {}, text = ""): HTMLElementTagNameMap[K] {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text) e.textContent = text;
  return e;
}

export function createView3D(root: HTMLElement): View3D {
  root.innerHTML = "";
  const controls = el("div", { class: "controls" });
  const select = el("select", { "aria-label": "3B şablon", "data-testid": "surface" });
  for (const s of SURFACES) select.append(el("option", { value: s.id }, s.name));
  const eps = el("input", { type: "range", min: "0.12", max: "0.7", step: "0.005", value: "0.4", "data-testid": "eps3d", "aria-label": "ε (3B)" });
  const epsOut = el("output", { class: "eps-label" });
  const cut = el("input", { type: "range", min: "0", max: "1", step: "0.01", value: "1", "data-testid": "cut", "aria-label": "kesit" });
  const toggles = el("div", { class: "toggles" });
  const boxes: Record<string, HTMLInputElement> = {};
  for (const [k, label] of [["surface", "yüzey"], ["core", "Ω₋ε / C∞"], ["fill", "A∞"]] as const) {
    const b = el("input", { type: "checkbox", checked: "" });
    boxes[k] = b;
    const l = el("label");
    l.append(b, document.createTextNode(` ${label}`));
    toggles.append(l);
  }
  controls.append(select, el("span", { class: "lbl" }, "ε"), eps, epsOut, el("span", { class: "lbl" }, "kesit y"), cut, toggles);
  const main = el("main");
  const stage = el("div", { class: "stage stage3d", "data-testid": "stage3d" });
  const desc = el("p", { class: "desc" });
  const side = el("aside");
  const metricsBox = el("dl", { class: "metrics", "data-testid": "metrics3d" });
  side.append(el("h2", {}, "3B metrikler"), metricsBox, el("p", { class: "hint" }, "Sürükle: döndür · tekerlek: yakınlaş · sağ tık: kaydır. Açık mavi: ulaşılan Ω₋ε (C∞); gri: çekirdeksiz Ω₋ε; mavi: A∞ sınırı."));
  main.append(stage, side);
  root.append(controls, main, desc);

  // ---------------------------------------------------------------- Three.js sahnesi
  const renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  renderer.localClippingEnabled = true;
  renderer.setClearColor(0x191919);
  stage.append(renderer.domElement);
  renderer.domElement.setAttribute("data-testid", "canvas3d");
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(40, 1, 0.05, 100);
  camera.position.set(6.2, 4.6, 6.4);
  const orbit = new OrbitControls(camera, renderer.domElement);
  orbit.target.set(SURF_X / 2, 0.7, SURF_Y / 2);
  orbit.update();
  scene.add(new THREE.AmbientLight(0xffffff, 0.55));
  const sun = new THREE.DirectionalLight(0xffffff, 1.1);
  sun.position.set(5, 8, 4);
  scene.add(sun);
  const grid = new THREE.GridHelper(6, 12, 0x3a3d44, 0x2a2c31);
  grid.position.set(SURF_X / 2, 0, SURF_Y / 2);
  scene.add(grid);
  const clip = new THREE.Plane(new THREE.Vector3(0, 0, -1), SURF_Y);
  const groups = { surface: new THREE.Group(), core: new THREE.Group(), fill: new THREE.Group() };
  for (const g of Object.values(groups)) scene.add(g);

  let surface: Surface = SURFACES[0];
  let gridData: Grid3D = rasterizeSurface(surface.f, SURF_X, SURF_Y, surface.zmax, H);
  let res: Flow3DResult | null = null;
  let error: string | null = null;
  let lastMs = 0;

  function clearGroup(g: THREE.Group): void {
    for (const c of [...g.children]) {
      g.remove(c);
      const m = c as THREE.Mesh;
      m.geometry?.dispose();
      const mat = m.material as THREE.Material | THREE.Material[] | undefined;
      if (Array.isArray(mat)) mat.forEach((x) => x.dispose());
      else mat?.dispose();
    }
  }

  function buildSurface(): void {
    clearGroup(groups.surface);
    const geo = new THREE.PlaneGeometry(SURF_X, SURF_Y, 96, 72);
    const pos = geo.attributes.position as THREE.BufferAttribute;
    for (let v = 0; v < pos.count; v++) {
      const x = pos.getX(v) + SURF_X / 2;
      const y = -pos.getY(v) + SURF_Y / 2;
      pos.setXYZ(v, x, surface.f(x, y), y);
    }
    geo.computeVertexNormals();
    const mat = new THREE.MeshStandardMaterial({ color: 0x8a93a3, transparent: true, opacity: 0.28, side: THREE.DoubleSide, depthWrite: false, clippingPlanes: [clip] });
    groups.surface.add(new THREE.Mesh(geo, mat));
    const wire = new THREE.LineSegments(new THREE.WireframeGeometry(geo), new THREE.LineBasicMaterial({ color: 0x5b6270, transparent: true, opacity: 0.35, clippingPlanes: [clip] }));
    groups.surface.add(wire);
  }

  function voxelCloud(pick: (p: number) => boolean, color: number, size: number, opacity: number, stride = 1): THREE.Points {
    const { nx, ny, nz } = gridData;
    const coords: number[] = [];
    let c = 0;
    for (let k = 0; k < nz; k++)
      for (let i = 0; i < ny; i++)
        for (let j = 0; j < nx; j++) {
          const p = (k * ny + i) * nx + j;
          if (!pick(p)) continue;
          if (c++ % stride) continue;
          coords.push((j + 0.5) * H, (k + 0.5) * H, (i + 0.5) * H);
        }
    const geo = new THREE.BufferGeometry();
    geo.setAttribute("position", new THREE.Float32BufferAttribute(coords, 3));
    const mat = new THREE.PointsMaterial({ color, size, transparent: true, opacity, depthWrite: false, clippingPlanes: [clip] });
    return new THREE.Points(geo, mat);
  }

  function boundaryOf(mask: Uint8Array): (p: number) => boolean {
    const { nx, ny, nz } = gridData;
    return (p) => {
      if (!mask[p]) return false;
      const k = (p / (nx * ny)) | 0;
      const rem = p - k * nx * ny;
      const i = (rem / nx) | 0;
      const j = rem - i * nx;
      return k === 0 || i === 0 || j === 0 || k === nz - 1 || i === ny - 1 || j === nx - 1 ||
        !mask[p - 1] || !mask[p + 1] || !mask[p - nx] || !mask[p + nx] || !mask[p - nx * ny] || !mask[p + nx * ny];
    };
  }

  function compute(): void {
    clearGroup(groups.core);
    clearGroup(groups.fill);
    const e = Number(eps.value);
    epsOut.textContent = e.toFixed(3);
    const s = surface.seed;
    const t0 = performance.now();
    try {
      res = flow3d(gridData, e / H, [[Math.floor(s[2] / H), Math.floor(s[1] / H), Math.floor(s[0] / H)]]);
      error = null;
    } catch (err) {
      res = null;
      error = (err as Error).message;
    }
    lastMs = performance.now() - t0;
    if (res) {
      const r = res;
      groups.core.add(voxelCloud((p) => r.C[p] === 1, 0x84b9f3, 0.05, 0.5, 3));
      groups.core.add(voxelCloud((p) => r.eroded[p] === 1 && r.C[p] === 0, 0x9c9c9c, 0.05, 0.5, 3));
      groups.fill.add(voxelCloud(boundaryOf(r.A), 0x338ced, 0.06, 0.55));
      const seedMesh = new THREE.Mesh(new THREE.SphereGeometry(0.06, 16, 12), new THREE.MeshStandardMaterial({ color: 0xefefef }));
      seedMesh.position.set(s[0], s[2], s[1]);
      groups.core.add(seedMesh);
    }
    renderMetrics();
  }

  function metrics(): Record<string, string> {
    const v3 = H ** 3;
    const e = Number(eps.value);
    const out: Record<string, string> = { ε: `${e.toFixed(3)} (ε/h = ${(e / H).toFixed(1)})` };
    if (res) {
      out["μ(Ω)"] = fmt(res.volOmega * v3);
      out["μ(A∞ε)"] = fmt(res.volA * v3);
      out["mutlak hata"] = fmt((res.volOmega - res.volA) * v3);
      out["Ω₋ε bileşeni"] = String(res.nComponents);
      out["ε-sıçraması"] = String(res.edges.length);
      out["ulaşılan bileşen"] = `${res.reached.size} / ${res.nComponents}`;
    }
    if (surface.exact) out["analitik hata"] = fmt(surface.exact(e) ?? NaN);
    if (e / H < 10) out["çözünürlük"] = `ε/h = ${(e / H).toFixed(1)} < 10: 3B ayrıklaştırma hatası büyük`;
    out["hesap süresi"] = `${lastMs.toFixed(0)} ms`;
    if (error) out.uyarı = error;
    return out;
  }

  function renderMetrics(): void {
    metricsBox.innerHTML = "";
    for (const [k, v] of Object.entries(metrics())) metricsBox.append(el("dt", {}, k), el("dd", {}, v));
  }

  function resize(): void {
    const w = stage.clientWidth || 800;
    const h = Math.round(w * 0.55);
    renderer.setSize(w, h, false);
    renderer.domElement.style.width = "100%";
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
  }

  let raf = 0;
  const loop = (): void => {
    raf = requestAnimationFrame(loop);
    groups.surface.visible = boxes.surface.checked;
    groups.core.visible = boxes.core.checked;
    groups.fill.visible = boxes.fill.checked;
    renderer.render(scene, camera);
  };

  function setSurface(id: string): void {
    surface = SURFACES.find((s) => s.id === id) ?? SURFACES[0];
    select.value = surface.id;
    desc.textContent = surface.description;
    gridData = rasterizeSurface(surface.f, SURF_X, SURF_Y, surface.zmax, H);
    buildSurface();
    compute();
  }

  select.addEventListener("change", () => setSurface(select.value));
  let pending = 0;
  eps.addEventListener("input", () => {
    cancelAnimationFrame(pending);
    pending = requestAnimationFrame(compute);
  });
  cut.addEventListener("input", () => {
    clip.constant = Number(cut.value) * SURF_Y;
  });
  window.addEventListener("resize", resize);

  resize();
  setSurface(SURFACES[0].id);
  loop();

  return {
    setSurface,
    setEps: (e) => {
      eps.value = String(e);
      compute();
    },
    setCut: (f) => {
      cut.value = String(f);
      clip.constant = f * SURF_Y;
    },
    result: () => res,
    metrics,
    dispose: () => {
      cancelAnimationFrame(raf);
      window.removeEventListener("resize", resize);
      orbit.dispose();
      renderer.dispose();
    },
  };
}
