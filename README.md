# epsilon-flow

**Türkçe** · [English](README.en.md)

**İçten dışa alan hesabı: ε-akışı ve alt Darboux integrali — kesin, ızgara, 3B ve formal olarak
doğrulanmış araştırma yazılımı**

<!-- Depo yayımlandıktan sonra OWNER/REPO'yu değiştirin:
[![CI](https://github.com/OWNER/REPO/actions/workflows/ci.yml/badge.svg)](https://github.com/OWNER/REPO/actions/workflows/ci.yml)
[![Pages](https://github.com/OWNER/REPO/actions/workflows/pages.yml/badge.svg)](https://OWNER.github.io/REPO/) -->
`Python 3.11–3.13` · `Shapely 2` · `NumPy/SciPy` · `numba` · `TypeScript + Three.js` · `Lean 4 + Mathlib` · MIT

<p align="center">
  <img src="reports/figures/neck_opening.gif" width="820"
       alt="ε azalırken dar boğazın açılışı: μ(A)/μ(Ω) 0.62'den 1'e sıçrar">
</p>

Sınırlı, negatif olmayan f'nin grafiği altındaki bölge Ω = int G_f, dikey dilimler yerine
**çekirdek noktalardan zincirleme ilerleyen ε-disklerle** doldurulur:

```
Ω₋ε = {p : B(p, ε) ⊂ Ω}            C₀ = S ∩ Ω₋ε
C_{n+1} = {p ∈ Ω₋ε : ∃ q ∈ C_n, ‖p − q‖ < ε}            A_∞^ε = ⋃_{p ∈ C_∞} B(p, ε)
```

ve lim_{ε→0⁺} μ(A_∞^ε) = ∫̲ f. Yöntem morfolojik **açma değildir**: çekirdeksiz bileşenlere
asla ulaşılmaz, ancak kopuk Ω₋ε parçaları arasında uzaklık < ε ise zincir **atlar**.
Kaynak makale `docs/paper/`, yeni sürüm (TR/EN) `paper/`.

## Öne çıkanlar

| | |
|---|---|
| **Formal doğrulama** | Lean 4 + Mathlib: Lemma 2, **Lemma 3** (μ(Ω) = ∫f₊ = ∫̲f), **Teorem 4**, **monotonluk**, çekirdeksiz bileşen, A açık/ölçülebilir — **sıfır `sorry`**, 0 uyarı, yalnızca standart aksiyomlar |
| **3 + 1 motor** | Shapely vektörel (kenar bandı ∪ köşe diski erozyonu, Richardson, dejenere Ω₋ε kurtarma), 1B kapalı form, 2B EDT ızgara (KD-Tree ≡ numba hash), **3B voksel motoru** |
| **Kırıcı testler** | 196 pytest (200 örnekli `hypothesis` dahil, %97 kapsama) · 24 Vitest · 4 Playwright E2E · Python ↔ TypeScript **bit düzeyinde eşlik** (2B ve 3B) |
| **Açık sorular** | Soru 3 kanıtlandı (Lean); Soru 1 için Önerme 8′ (keskin); Soru 2 için kanıtlı üst sınır + "hız D ile belirlenmez" karşı-örneği |
| **3B** | n-boyutlu kutu formülü Σ (2ᵐ − κ_m) εᵐ e_{n−m}(w − 2ε); 3B tünel atlaması; Three.js sekmesi |
| **Makale v2** | `paper/main_tr.tex`, `paper/main_en.tex`; tablolar ve şekiller deneylerden otomatik |

## Kurulum

```bash
git clone <depo> epsilon-flow && cd epsilon-flow
python -m venv .venv && .venv/bin/pip install -e ".[dev,fast]"   # fast = numba
```

## Komut satırı

```bash
epsilon-flow run --profile vneck --eps 0.052 --seeds 0.3,0.5          # kesin motor, JSON
epsilon-flow run --engine grid --dx 0.004 --eps 0.1 --figure out.png  # ızgara motoru
epsilon-flow experiment all        # Bölüm 5 deneyleri → reports/experiments_summary.md
epsilon-flow bench --sizes 256 --sizes 1024
epsilon-flow serve --build         # web laboratuvarı http://127.0.0.1:8000
epsilon-flow verify --lean         # matematiksel öz-denetim + Lean aksiyom denetimi
```

## Python API

```python
import math
from epsilon_flow import ExactRegion
from epsilon_flow.analytic import box3d_error, vneck_profile, vneck_hop_eps
from epsilon_flow.grid3d import GridRegion3D

# Örnek 9: dikdörtgende hata tam olarak (4 − π)ε² — 2ε = h eşitlik durumu dahil
r = ExactRegion.from_piecewise_linear([0, 3], [1, 1]).flow(0.5, [(1.5, 0.5)])
print(r.error / 0.25, 4 - math.pi)                      # 0.858407346…  0.858407346…

# Dar boğaz: Ω₋ε kopuk ama zincir atlar (ε ∈ (g/2, (4 − 2√3)g))
region = ExactRegion.from_piecewise_linear(*vneck_profile(0.1, math.radians(30)))
r = region.flow(0.052, [(0.3, 0.5)])
print(len(r.eroded_parts), sorted(r.reached_parts), r.hops[0].distance)   # 2 [0, 1] 0.04

# 3B prizma: (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³
g = GridRegion3D.box(1.0, 0.8, 0.6, h=0.0937 / 18)
print(g.flow(0.0937, [(0.5, 0.4, 0.3)]).error, box3d_error(1.0, 0.8, 0.6, 0.0937))
```

<p align="center"><img src="reports/figures/figure1.png" width="820" alt="Şekil 1"></p>

## Bölüm 5'in açık soruları

Kanıtlar `docs/acik_sorular.md` ve `paper/`; sayısal raporlar `reports/experiments_summary.md`.

| Soru | Sonuç | Durum |
|---|---|---|
| **3. μ(A_∞^ε) monoton mu?** | **Evet**, küme anlamında: 0 < ε' ≤ ε ⇒ A^ε ⊂ A^{ε'}. 1000 senaryo + diferansiyel evrimde ihlal yok. | **Lean'de kanıtlı** |
| **1. Konveks olmayan PL'de hata yalnızca dışbükey köşelerden mi?** | Evet, ε ≤ min(kenar koşulu, ρ/2) için E = ε² Σ_{β>0} (tan(β/2) − β/2); içbükey katkı **tam sıfır** (≤ 1e-8). L/T/çentikte koşul **keskin**. | Kanıt taslağı + sayısal |
| **2. Pürüzlü f'de hız?** | E(ε) ≤ V_f(2ε) + 4ε² ⇒ üs ≥ 2 − D. Kule f = c − \|x\|^γ: D = 1 ama E ≍ ε^{1+γ}. Weierstrass eğimi seri kesmesiyle 2 − D'ye iner. | Üst sınır kanıtlı; sanı |

Ek yapısal sonuç: grafik altında Ω₋ε dikey olarak konvekstir (problem 1B'ye iner); V-boğaz
sıçrama eşiği **ε\* = (4 − 2√3)·g** (yarı açı ≤ 60°), Ω₋ε kopma eşiği g/2.

## Yüksek boyut

| | |
|---|---|
| n-boyutlu kutu | μ(Ω) − μ(A) = Σ_{m=2}^{n} (2ᵐ − κ_m) εᵐ e_{n−m}(w − 2ε) (Steiner) |
| 3B prizma | (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³; ızgara motoru ε/h = 18'de %2.6 |
| 3B tünel | boşluk L + 2√(ε² − w²/4); koni biçimli uç nedeniyle doğru karar için ε/h ≳ 12 |

## Benchmark (2B ızgara motoru, Apple Silicon, sabit ε = 0.02)

| ızgara | toplam (KD-Tree) | toplam (numba) | ε-graf (KD-Tree) | ε-graf (numba) | tepe bellek | sonuç aynı |
|---|---|---|---|---|---|---|
| 256² | 0.003 s | 0.002 s | 0.0010 s | 0.0007 s | 2 MB | ✓ |
| 1024² | 0.041 s | 0.034 s | 0.0106 s | 0.0044 s | 34 MB | ✓ |
| 2048² | 0.163 s | 0.138 s | 0.0365 s | 0.0123 s | 136 MB | ✓ |
| 4096² | 0.866 s | 0.742 s | 0.1400 s | 0.0336 s | 545 MB | ✓ |

## Formal doğrulama (Lean 4 + Mathlib v4.36.0)

```bash
cd formal && lake exe cache get && lake build      # 0 uyarı; Audit.lean aksiyomları yazdırır
grep -rn sorry formal --exclude-dir=.lake           # 0 sonuç
```

| Teorem | Lean adı |
|---|---|
| Lemma 2: Ω = {a < x < b, 0 < y < f₊(x)} | `EpsilonFlow.omega_eq` |
| Lemma 3: μ(Ω) = ∫ f₊ = ∫̲ f (Darboux: sup_P L(f, P)) | `lemma3`, `volume_omega_eq_lowerDarboux` |
| Teorem 4: lim μ(A^ε) = μ(Ω) (regüler μ, sonlu boyutlu normlu uzay) | `theorem4`, `theorem4_plane` |
| Teorem B (Soru 3): 0 < ε' ≤ ε ⇒ A^ε ⊂ A^{ε'} | `filled_antitone` |
| Çekirdeksiz Ω-bileşenine hiçbir ε için ulaşılamaz | `filled_disjoint_of_seedless` |
| A ⊂ Ω · açık · Borel-ölçülebilir · μ(A) ≤ μ(Ω) | `filled_subset`, `isOpen_filled`, `measurableSet_filled`, `measure_filled_le` |

Hepsi yalnızca `propext`, `Classical.choice`, `Quot.sound` aksiyomlarına dayanır.

## Web laboratuvarı

```bash
cd web && npm ci && npm run dev        # http://localhost:5173  (#3d: 3B sekmesi)
npm test && npm run e2e && npm run build
```

2B: dikdörtgen, dar boğaz, içbükey testere, Weierstrass, SVC şablonları; fareyle çokgen ve çekirdek;
logaritmik ε kaydırıcısı; "Zincir adımını oynat"; canlı metrikler ve yakınsama grafiği.
3B: prizma, vadi boğazı, dalgalı ve Weierstrass yüzeyleri; Ω₋ε/C∞ bulutu, A∞ sınırı, kesit düzlemi.
`pages.yml` her `main` push'unda GitHub Pages'a yayımlar.

## Makale

```bash
python paper/build_assets.py        # tablolar + PDF şekiller (deney çıktılarından)
python paper/check_tex.py           # TeX'siz yapısal denetim
cd paper && tectonic main_tr.tex && tectonic main_en.tex   # ya da: latexmk -pdf (pdflatex) / -xelatex
```

Önsöz motora duyarlıdır (pdflatex: `inputenc` + T1; XeLaTeX/LuaLaTeX/tectonic: `fontspec`);
her iki sürüm tectonic 0.17 ile **0 uyarıyla** derlenir (10'ar sayfa).

## Depo yapısı

```
src/epsilon_flow/   core · analytic · umbra (1B) · exact (Shapely) · grid (2B) · grid3d (3B)
                    _numba_kernels · functions · viz · cli (click)
tests/              pytest + hypothesis (196 test, %97 kapsama)
experiments/        nonconvex_error · fractal_scaling · monotonicity_hunter · run_all
benchmarks/         run_benchmarks.py
web/                Vite + TypeScript + Canvas + Three.js; Vitest + Playwright
formal/             Lean 4 + Mathlib (Region, Flow, Monotone, Theorems, Darboux, Audit)
paper/              LaTeX v2 (TR/EN), build_assets.py, check_tex.py
reports/            deney özeti, benchmark, şekiller, sınır durumları (JSON + SVG)
docs/               açık sorular üzerine notlar, makale v1
```

## Geliştirme

```bash
.venv/bin/ruff check src tests experiments benchmarks paper && .venv/bin/mypy --strict
.venv/bin/pytest --cov=epsilon_flow --cov-report=term-missing
```

Mimari kurallar ve sayısal tuzaklar: [`CLAUDE.md`](CLAUDE.md).

## Atıf

```bibtex
@software{epsilon_flow_2026,
  title   = {epsilon-flow: {\"I}{\c{c}}ten D{\i}{\c{s}}a Alan Hesab{\i} i{\c{c}}in kesin, {\i}zgara,
             3B ve formal olarak do{\u{g}}rulanm{\i}{\c{s}} ara{\c{s}}t{\i}rma yaz{\i}l{\i}m{\i}},
  author  = {{epsilon-flow contributors}},
  year    = {2026},
  version = {0.1.0},
  note    = {Python, TypeScript ve Lean 4 uygulamas{\i}}
}

@unpublished{epsilon_flow_paper_2026,
  title  = {{\"I}{\c{c}}ten D{\i}{\c{s}}a Alan Hesab{\i}: $\varepsilon$-Ak{\i}{\c{s}}{\i},
            Alt Darboux {\.I}ntegrali ve {\c{C}}ekirdekli Eri{\c{s}}ilebilirlik},
  year   = {2026},
  month  = dec,
  note   = {Makale taslağı, sürüm 2}
}
```

Lisans: MIT.
