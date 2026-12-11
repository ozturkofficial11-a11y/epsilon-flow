# CLAUDE.md — epsilon-flow

Bu depo, "İçten Dışa Alan Hesabı: ε-Akışı ve Alt Darboux İntegrali" makalesindeki yöntemin
(`docs/paper/`) araştırma yazılımıdır. Matematiksel notlar: `docs/acik_sorular.md`.

## Matematiksel spesifikasyon (değiştirilemez)

- f : [a, b] → [0, ∞) sınırlı; G_f = {(x, y) : a ≤ x ≤ b, 0 ≤ y ≤ f(x)}; Ω = int G_f.
- B(p, ε) **açık** disk. Ω₋ε = {p : B(p, ε) ⊂ Ω} = {p : dist(p, Ω^c) ≥ ε} — **kapalı** küme.
- C₀ = S ∩ Ω₋ε (çekirdek Ω₋ε'ye izdüşürülmez; dışındaysa hiçbir şey başlatmaz).
- C_{n+1} = {p ∈ Ω₋ε : ∃ q ∈ C_n, ‖p − q‖ < ε} — **kesin** eşitsizlik. C_∞ = ⋃ C_n.
- A_∞^ε = ⋃_{p ∈ C_∞} B(p, ε).

### Kesin kurallar

1. Morfolojik açma (`binary_opening`, `Ω₋ε ⊕ B_ε` tüm bileşenlerle) **yasak**.
2. "Ω₋ε'nin çekirdekli bağlantılı bileşeni" **yetmez**: kopuk Ω₋ε parçaları arasında uzaklık
   < ε ise zincir atlar (V-boğazda ε ∈ (g/2, (4−2√3)g) penceresi). Gerçek ε-graf kullanılır.
3. Farklı Ω-bileşenleri arasında hiçbir zaman geçiş yoktur (uzaklık ≥ 2ε). Testlerle korunur.
4. Sınır kararları (`dist == ε`, `‖p−q‖ == ε`) tolerans içindeyse `BorderlineWarning` verilir;
   sessizce yuvarlanmaz.

## Mimari

| Modül | Görev |
|---|---|
| `core.py` | Tipler, uyarılar, girdi doğrulama |
| `analytic.py` | Önerme 8 (β = π − θ, g(β) = tan(β/2) − β/2), Örnek 9, V-boğaz eşikleri |
| `umbra.py` | Grafik altı → 1B indirgeme: J_ε aralıkları kapalı formda; kesin ε-graf; örneklenmiş f için 1B alan motoru |
| `exact.py` | Shapely: erozyon = Ω \\ (kenar dikdörtgen bantları ∪ köşe diskleri) → ε-graf (STRtree) → pozitif buffer; Richardson (k, 2k) alan |
| `grid.py` | 2B EDT + KD-Tree ε-graf (referans) ve uzamsal hash (numba) motorları; çözünürlük uyarıları |
| `grid3d.py` | 3B voksel motoru (26-komşuluk, KD-Tree ≡ numba 3B hash), `tunnel_rooms` |
| `_numba_kernels.py` | numba çekirdekleri (opsiyonel bağımlılık `[fast]`): 2B/3B hash, sınır pikseli, 1B kayan pencereler |
| `functions.py` | Weierstrass, Takagi, SVC, V-boğaz, testere, kule vb. |
| `viz.py` | Şekil 1 tarzı grafikler, boğaz animasyonu, etkileşimli kaydırıcı |
| `cli.py` | `epsilon-flow` (click): run, experiment, bench, serve, verify, figure1, animate |

Deneyler `experiments/`, benchmark `benchmarks/`, web laboratuvarı `web/` (Vite + TS +
Three.js), Lean 4 formalizasyonu `formal/`, makale v2 `paper/` (TR/EN, `build_assets.py`
deney çıktılarından tablo/şekil üretir), çıktı raporları `reports/`.

### Sayısal tuzaklar (bilinen)

- GEOS yayları içten teğet çokgenle çizer: A alanı eksik çıkar. Alan için Richardson (k, 2k);
  GEOS yay başına parça sayısını yuvarladığından kalan hata ~1/k³ — `area_A_uncertainty`.
- **Negatif buffer kullanma.** GEOS girdiyi ~ε/100 toleransla sadeleştirir; kenar koşulunun
  eşitliğe çok yakın olduğu durumda 1e-4 hata verir (hypothesis karşı-örneği). Erozyon:
  Ω \\ (⋃ kenar dikdörtgenleri ∪ ⋃ köşe diskleri). Kenar başına ayrı stadyum da KULLANMA:
  komşu kenarların yarım daire uçları faz kaymalı iki çokgen üretir, Richardson bozulur.
- 2ε = genişlik eşitliğinde Ω₋ε alt-boyutludur; GEOS atar. PL yolu J_ε taban doğrularını
  ekleyerek düzeltir; saf çokgen yolu `DegeneracyWarning` verir ve Ω₋ε(1−δ) şeritleriyle kurtarır
  (δ, 2δ, 4δ ile ikinci dereceden ekstrapolasyon, δ = 1e-3).
- Izgarada EDT piksel merkezleri arası uzaklıktır: yöne bağlı yarım adım düzeltmesi
  ½(u_x²dx + u_y²dy) uygulanır; ε/h < 20 ise `ResolutionWarning`; ε ≤ √2·h ise hata.
- Izgara **monoton değildir** (A-adımındaki ~0.7h yuvarlama): piksel ölçeğinde ihlaller
  ayrıklaştırma hatasıdır (Teorem B gerçek A'nın monotonluğunu kanıtlar). Karşı-örnek aramada
  kesin motoru kullanın.
- Sivri uçlar (dar V-çukur, w ≈ 2ε koridor ağzı) piksel merkezi içermeyebilir: uçları piksel
  merkezine hizalayın ya da çözünürlüğü artırın (TS şablonları ve benchmark bunu yapar).
- 3B'de Ω₋ε'nin tünel ağzındaki ucu koni biçiminde çok sivridir: ε/h < 12'de atlama
  kaçırılabilir. Web 3B şablonlarında V-ucu voksel merkezine hizalıdır (x = 56.5/28).
- `kdtree` ve `hash` aynı tamsayı-ofset formülünü (di·dy)² + (dj·dx)² ≤ (ε(1−1e-12))² kullanır;
  sonuçları bit düzeyinde aynı olmalıdır (tests/test_numba_regression.py). TS motoru da aynı
  semantiği izler (web/tests/parity.test.ts, Python'dan üretilmiş fikstür).

## Komutlar

```bash
python -m venv .venv && .venv/bin/pip install -e ".[dev,fast]"
.venv/bin/ruff check src tests experiments benchmarks paper && .venv/bin/ruff format --check src tests
.venv/bin/mypy --strict
.venv/bin/pytest --cov=epsilon_flow --cov-report=term-missing   # ≥ %90 (CI eşiği)
.venv/bin/epsilon-flow verify [--lean]      # matematiksel öz-denetim
.venv/bin/python experiments/run_all.py     # deneyler → reports/ (~2 dk)
.venv/bin/python benchmarks/run_benchmarks.py
.venv/bin/python paper/build_assets.py && .venv/bin/python paper/check_tex.py
.venv/bin/python -m build                   # sdist + wheel
cd web && npm ci && npm test && npm run e2e && npm run build
cd formal && lake exe cache get && lake build   # 0 uyarı; grep -rn sorry formal --exclude-dir=.lake → 0
```

Her değişiklikten sonra ruff + mypy --strict + pytest (ve ilgiliyse Vitest, Playwright,
`lake build`) sıfır hata vermeli. Lean kaynaklarında hiçbir yer tutucu kanıt yoktur ve olmamalıdır;
`Audit.lean` 10 teoremin aksiyomlarını yazdırır, CI `sorryAx` görürse başarısız olur.
`formal/EpsilonFlow/{Region,Flow}.lean` Lean modül sistemini kullanır (`module`,
`public import`, `@[expose] public section`).
