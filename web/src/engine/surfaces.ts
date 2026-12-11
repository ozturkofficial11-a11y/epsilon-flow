/** 3B şablonları: z < f(x, y), (x, y) ∈ [0, 4] × [0, 3], dünya birimleri. */

export interface Surface {
  id: string;
  name: string;
  description: string;
  f: (x: number, y: number) => number;
  zmax: number;
  seed: [number, number, number];
  /** kutu için analitik hata (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³ */
  exact?: (eps: number) => number | null;
}

export const SURF_X = 4;
export const SURF_Y = 3;

const W = (t: number, a = 0.55, b = 3, n = 7): number => {
  let s = 0;
  for (let k = 0; k < n; k++) s += a ** k * Math.cos(b ** k * Math.PI * t);
  return s;
};

export function box3dError(w: number, d: number, h: number, eps: number): number | null {
  if (2 * eps > Math.min(w, d, h)) return null;
  return (4 - Math.PI) * (w + d + h - 6 * eps) * eps ** 2 + (8 - (4 * Math.PI) / 3) * eps ** 3;
}

export const SURFACES: Surface[] = [
  {
    id: "prism",
    name: "Dikdörtgenler prizması",
    description: "f ≡ 2 üzerinde [0,4]×[0,3]: hata (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³.",
    f: () => 2,
    zmax: 2,
    seed: [2, 1.5, 1],
    exact: (e) => box3dError(4, 3, 2, e),
  },
  {
    id: "hills",
    name: "İki tepe ve vadi boğazı",
    description:
      "V-vadi (g = 0.7, eğim 2): analitik pencere ε ∈ (g/2, (4−2√3)g) = (0.350, 0.375). Bu ızgarada ε ≈ 0.34–0.37 iken Ω₋ε kopuk ama zincir atlar; ε ≥ 0.375 atlamaz.",
    // uç x = 56.5/28: 1/28 vokselli ızgarada piksel merkezine hizalı (aksi hâlde örnekleme ucu ıskalar)
    f: (x, y) => Math.min(1.6 + 0.25 * Math.cos(1.2 * y), 0.7 + Math.abs(x - 56.5 / 28) * 2),
    zmax: 1.9,
    seed: [0.8, 1.5, 0.6],
  },
  {
    id: "wavy",
    name: "Dalgalı yüzey",
    description: "Düzgün dalgalı tavan: içbükey bölgeler kayıpsız, tepeler ε² mertebesinde kaybettirir.",
    f: (x, y) => 1.2 + 0.35 * Math.sin(2.2 * x) * Math.cos(2.6 * y),
    zmax: 1.6,
    seed: [2, 1.5, 0.5],
  },
  {
    id: "weierstrass",
    name: "Weierstrass yüzeyi",
    description: "W(x) + W(y): pürüzlü tavan; hata fraktal ölçeklenir.",
    f: (x, y) => 1.25 + 0.12 * (W(x / 2) + W(y / 2)),
    zmax: 1.8,
    seed: [2, 1.5, 0.4],
  },
];
