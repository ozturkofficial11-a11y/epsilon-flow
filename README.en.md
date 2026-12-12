# epsilon-flow

[Türkçe](README.md) · **English**

**Area from the inside out with ε-flow and the lower Darboux integral**

Research software for exact and grid-based computation, 3D simulations, and formal verification.

`Python 3.11–3.13` · `Shapely 2` · `NumPy/SciPy` · `numba` · `TypeScript + Three.js` · `Lean 4 + Mathlib` · MIT

<p align="center">
  <img src="reports/figures/neck_opening.gif" width="820"
       alt="As ε decreases, the narrow neck opens and μ(A)/μ(Ω) jumps from 0.62 to 1.">
</p>

Let f be a bounded, nonnegative function and let Ω = int G_f be the interior of the region
under its graph. To measure the area of Ω, ε-flow starts at a set of seed points S and
**fills the region with chains of discs of radius ε**. This avoids slicing the region vertically.

```
Ω₋ε = {p : B(p, ε) ⊂ Ω}            C₀ = S ∩ Ω₋ε
C_{n+1} = {p ∈ Ω₋ε : ∃ q ∈ C_n, ‖p − q‖ < ε}            A_∞^ε = ⋃_{p ∈ C_∞} B(p, ε)
```

The filled area converges to the lower Darboux integral, lim_{ε→0⁺} μ(A_∞^ε) = ∫̲ f.
Two features distinguish ε-flow from **morphological opening**. The flow never reaches a
component of Ω that contains no seed. Within a seeded component, however, the chain can
**hop** between disconnected pieces of Ω₋ε if the gap between them is strictly less than ε.

The [original paper](docs/paper/) is in Turkish. Version 2 is available in
[Turkish](paper/main_tr.tex) and [English](paper/main_en.tex) in [`paper/`](paper/).

## Highlights

| | |
|---|---|
| **Formal verification** | Lean 4 + Mathlib proofs cover Lemma 2, **Lemma 3** (μ(Ω) = ∫f₊ = ∫̲f), **Theorem 4**, **monotonicity**, the exclusion of seedless components, and the openness and measurability of A. **Zero `sorry` placeholders**, 0 warnings, and only standard axioms. |
| **3 + 1 engines** | A Shapely vector engine (erosion by edge bands ∪ vertex discs, Richardson extrapolation, and recovery of degenerate Ω₋ε), a closed-form 1D engine, a 2D Euclidean distance transform (EDT) grid engine (KD-tree ≡ numba spatial hash), and a **3D voxel engine**. |
| **Stress tests** | 196 pytest tests (including 200 `hypothesis` examples, 97% coverage) · 24 Vitest tests · 4 Playwright end-to-end tests · **bitwise parity** between Python and TypeScript in 2D and 3D. |
| **Open questions** | Question 3 has a Lean proof. Proposition 8′ gives a sharp condition for Question 1. For Question 2, a proven upper bound and a counterexample show why D alone cannot determine the rate. |
| **3D** | The n-dimensional box formula Σ (2ᵐ − κ_m) εᵐ e_{n−m}(w − 2ε), hopping across a 3D tunnel, and an interactive Three.js tab. |
| **Paper v2** | [`paper/main_tr.tex`](paper/main_tr.tex) and [`paper/main_en.tex`](paper/main_en.tex). Scripts generate the tables and figures from experimental results. |

## Installation

```bash
git clone https://github.com/ozturkofficial11-a11y/epsilon-flow.git epsilon-flow && cd epsilon-flow
python -m venv .venv && .venv/bin/pip install -e ".[dev,fast]"   # fast = numba
```

## Command line

```bash
epsilon-flow run --profile vneck --eps 0.052 --seeds 0.3,0.5          # exact engine, JSON
epsilon-flow run --engine grid --dx 0.004 --eps 0.1 --figure out.png  # grid engine
epsilon-flow experiment all        # Section 5 experiments → reports/experiments_summary.md
epsilon-flow bench --sizes 256 --sizes 1024
epsilon-flow serve --build         # web lab at http://127.0.0.1:8000
epsilon-flow verify --lean         # mathematical self-checks and Lean axiom audit
```

## Python API

```python
import math
from epsilon_flow import ExactRegion
from epsilon_flow.analytic import box3d_error, vneck_profile, vneck_hop_eps
from epsilon_flow.grid3d import GridRegion3D


# Example 9: the rectangle error is exactly (4 − π)ε², including the case 2ε = h
r = ExactRegion.from_piecewise_linear([0, 3], [1, 1]).flow(0.5, [(1.5, 0.5)])
print(r.error / 0.25, 4 - math.pi)                      # 0.858407346…  0.858407346…

# Narrow neck: the chain hops even though Ω₋ε is disconnected (ε ∈ (g/2, (4 − 2√3)g))
region = ExactRegion.from_piecewise_linear(*vneck_profile(0.1, math.radians(30)))
r = region.flow(0.052, [(0.3, 0.5)])
print(len(r.eroded_parts), sorted(r.reached_parts), r.hops[0].distance)   # 2 [0, 1] 0.04

# 3D box: (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³
g = GridRegion3D.box(1.0, 0.8, 0.6, h=0.0937 / 18)
print(g.flow(0.0937, [(0.5, 0.4, 0.3)]).error, box3d_error(1.0, 0.8, 0.6, 0.0937))
```

<p align="center"><img src="reports/figures/figure1.png" width="820" alt="Figure 1. How ε-flow fills a region as the neck opens."></p>

## Open questions from Section 5

See [`docs/acik_sorular.md`](docs/acik_sorular.md) (Turkish) and the
[English paper](paper/body_en.tex) in [`paper/`](paper/) for the proofs.
[`reports/experiments_summary.md`](reports/experiments_summary.md) gives the numerical results.

| Question | Result | Status |
|---|---|---|
| **3. Is μ(A_∞^ε) monotone?** | **Yes.** The sets themselves grow as ε decreases, with 0 < ε' ≤ ε ⇒ A^ε ⊂ A^{ε'}. Neither 1000 test scenarios nor a differential evolution search found a violation. | **Proved in Lean** |
| **1. For nonconvex piecewise linear regions, do only convex vertices contribute to the error?** | Yes. For ε ≤ min(edge condition, ρ/2), E = ε² Σ_{β>0} (tan(β/2) − β/2). The contribution from reflex vertices is **exactly zero** (≤ 1e-8 numerically). The condition is **sharp** for L-shaped, T-shaped, and notched regions. | Proof sketch and numerical evidence |
| **2. How fast does the error decay for rough f?** | E(ε) ≤ V_f(2ε) + 4ε² ⇒ exponent ≥ 2 − D. For the spire f = c − \|x\|^γ, D = 1 yet E ≍ ε^{1+γ}. As the truncated Weierstrass series includes more terms, the measured slope decreases toward 2 − D. | Proven upper bound and a conjecture |

For regions under a graph, Ω₋ε is vertically convex. This reduces the problem to one dimension.
For a V-shaped neck with half-angle ≤ 60°, the hop threshold is **ε\* = (4 − 2√3)·g**.
The threshold at which Ω₋ε becomes disconnected is g/2.

## Higher dimensions

| | |
|---|---|
| n-dimensional box | μ(Ω) − μ(A) = Σ_{m=2}^{n} (2ᵐ − κ_m) εᵐ e_{n−m}(w − 2ε) (Steiner's formula) |
| 3D box | (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³. At ε/h = 18, the grid result differs from the analytic value by 2.6%. |
| 3D tunnel | The gap is L + 2√(ε² − w²/4). Resolving the conical tip well enough to decide whether the chain can hop requires ε/h ≳ 12. |

## Benchmarks (2D grid engine, Apple Silicon, fixed ε = 0.02)

| Grid | Total (KD-tree) | Total (numba) | ε-graph (KD-tree) | ε-graph (numba) | Peak memory | Identical results |
|---|---|---|---|---|---|---|
| 256² | 0.003 s | 0.002 s | 0.0010 s | 0.0007 s | 2 MB | ✓ |
| 1024² | 0.041 s | 0.034 s | 0.0106 s | 0.0044 s | 34 MB | ✓ |
| 2048² | 0.163 s | 0.138 s | 0.0365 s | 0.0123 s | 136 MB | ✓ |
| 4096² | 0.866 s | 0.742 s | 0.1400 s | 0.0336 s | 545 MB | ✓ |

## Formal verification (Lean 4 + Mathlib v4.36.0)

Run each command from the repository root.

```bash
cd formal && lake exe cache get && lake build      # 0 warnings. Audit.lean lists the axioms.
grep -rn sorry formal --exclude-dir=.lake           # 0 matches
```

| Theorem | Lean name |
|---|---|
| Lemma 2: Ω = {a < x < b, 0 < y < f₊(x)} | `EpsilonFlow.omega_eq` |
| Lemma 3: μ(Ω) = ∫ f₊ = ∫̲ f (Darboux: sup_P L(f, P)) | `lemma3`, `volume_omega_eq_lowerDarboux` |
| Theorem 4: lim μ(A^ε) = μ(Ω) (regular measure μ, finite-dimensional normed space) | `theorem4`, `theorem4_plane` |
| Theorem B (Question 3): 0 < ε' ≤ ε ⇒ A^ε ⊂ A^{ε'} | `filled_antitone` |
| No seedless component of Ω is reachable for any ε | `filled_disjoint_of_seedless` |
| A ⊂ Ω · open · Borel measurable · μ(A) ≤ μ(Ω) | `filled_subset`, `isOpen_filled`, `measurableSet_filled`, `measure_filled_le` |

All proofs use only the axioms `propext`, `Classical.choice`, and `Quot.sound`.

## Web lab

```bash
cd web && npm ci && npm run dev        # http://localhost:5173  (#3d opens the 3D tab)
npm test && npm run e2e && npm run build
```

**2D.** Choose a rectangle, narrow neck, concave sawtooth, Weierstrass, or SVC preset.
Use the mouse to draw a polygon and place seeds. Adjust ε on a logarithmic slider and
select “Zincir adımını oynat” (“Play chain step”) to follow the chain. Live metrics and
a convergence plot track the results.

**3D.** Explore a box, a valley with a narrow neck, or a wavy or Weierstrass surface.
Inspect the Ω₋ε and C∞ point clouds, the boundary of A∞, and a cross-section plane.

The [`pages.yml`](.github/workflows/pages.yml) workflow publishes the lab to GitHub Pages
on every push to `main`.

## Paper

```bash
python paper/build_assets.py        # generate tables and PDF figures from experiment outputs
python paper/check_tex.py           # check the document structure without TeX
cd paper && tectonic main_tr.tex && tectonic main_en.tex   # alternatives: latexmk -pdf (pdflatex) / -xelatex
```

The preamble selects `inputenc` and T1 for pdfLaTeX and `fontspec` for XeLaTeX, LuaLaTeX,
and tectonic. Both versions compile to 10 pages each with **0 warnings** under tectonic 0.17.

## Repository layout

```
src/epsilon_flow/   core · analytic · umbra (1D) · exact (Shapely) · grid (2D) · grid3d (3D)
                    _numba_kernels · functions · viz · cli (click)
tests/              pytest + hypothesis (196 tests, 97% coverage)
experiments/        nonconvex_error · fractal_scaling · monotonicity_hunter · run_all
benchmarks/         run_benchmarks.py
web/                Vite + TypeScript + Canvas + Three.js; Vitest + Playwright
formal/             Lean 4 + Mathlib (Region, Flow, Monotone, Theorems, Darboux, Audit)
paper/              LaTeX v2 (TR/EN), build_assets.py, check_tex.py
reports/            experiment summary, benchmarks, figures, edge cases (JSON + SVG)
docs/               notes on open questions, paper v1
```

## Development

```bash
.venv/bin/ruff check src tests experiments benchmarks paper && .venv/bin/mypy --strict
.venv/bin/pytest --cov=epsilon_flow --cov-report=term-missing
```

See [`CLAUDE.md`](CLAUDE.md) for architectural guidelines and numerical pitfalls.

## Citation

The BibTeX entries below retain the original Turkish titles and notes.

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

[MIT License](LICENSE).
