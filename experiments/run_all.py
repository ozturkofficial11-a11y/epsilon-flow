"""Tüm Bölüm 5 deneylerini çalıştır ve reports/experiments_summary.md'yi üret."""

from __future__ import annotations

import time

import fractal_scaling
import monotonicity_hunter
import nonconvex_error
import numpy as np
from common import REPORTS

from epsilon_flow import viz
from epsilon_flow.exact import ExactRegion
from epsilon_flow.functions import figure1_profile


def main() -> None:
    t0 = time.time()
    region = ExactRegion.from_piecewise_linear(*figure1_profile())
    viz.figure1(region, 0.12, [(0.8, 0.45)], REPORTS / "figures" / "figure1.png")
    viz.neck_animation(
        region,
        np.geomspace(0.2, 0.012, 36),
        [(0.8, 0.45)],
        REPORTS / "figures" / "neck_opening.gif",
    )
    q1 = nonconvex_error.run()
    q2 = fractal_scaling.run()
    q3 = monotonicity_hunter.run()
    elapsed = time.time() - t0

    md = f"""# Bölüm 5 deneyleri — özet

Bu dosya `python experiments/run_all.py` ile otomatik üretilir ({elapsed:.0f} sn).
Teorik arka plan ve kanıtlar: [`docs/acik_sorular.md`](../docs/acik_sorular.md).

![Şekil 1](figures/figure1.png)

![Dar boğazın açılışı](figures/neck_opening.gif)

---

## Soru 1 — Konveks olmayan PL bölgelerde hata

Kesin motorla (Shapely, k = 512 + Richardson) hesaplanan E(ε), iki tahminle karşılaştırıldı:
S⁺ = Σ_{{β>0}} g(β) (yalnızca dışbükey köşeler, Önerme 8′) ve S = Σ g(β) (formül tüm köşelere).
"ε₀ (ampirik)" formülün 1e-6 göreli doğrulukla geçerli kaldığı en büyük ε'dur (ikiye bölmeyle).

{q1["table"]}

![Soru 1](figures/q1_nonconvex_error.png)

**Sonuç.** ε ≤ ε_yeterli = min(kenar koşulu, ρ/2) için hata yalnızca dışbükey köşelerden gelir
(sapma ≤ 3e-9, kayan nokta tabanı). İçbükey köşelerin katkısı **tam sıfır**; formülü tüm köşelere
uygulamak %20–44 hata verir. L, T ve çentikte yeterli koşul **keskindir**
(ε₀ = ρ/2: kol genişliğinin yarısı). Testere ve rastgele PL'de %20–35 tutucudur
(orada ilk bozulma kenar taşmasından gelir).

---

## Soru 2 — Pürüzlü grafiklerde yakınsama hızı

Motor: Lemma A ile 1B'ye indirgenmiş örneklenmiş motor (`umbra.sampled_flow`, 2¹⁷ örnek, numba).
Her fonksiyonda min f ≥ 2ε (J_ε tek aralık ⇒ A = açma). V_f(r) = ∫ osc_[u−r,u+r] f du.

{q2["table"]}

![Soru 2](figures/q2_fractal_scaling.png)

**Kesme duyarlılığı.** Aynı ε penceresinde eğim, Weierstrass serisindeki terim sayısı arttıkça
monoton biçimde 2 − D'ye doğru iner; örnek sayısı (2¹⁶ ↔ 2¹⁸) eğimi değiştirmez. Yani yukarıdaki
tablodaki +0.07…0.15'lik fazlalık ayrıklaştırmadan değil sonlu kesmeden gelir:

{q2["truncation_table"]}

**Sonuç.**
* Kanıtlı üst sınır E ≤ V_f(2ε) + 4ε² her durumda sağlanıyor (E/V oranı 0.001–0.29).
* Kontroller: düzgün f eğimi 1.998 (beklenen 2), kule eğimi 1.447 (beklenen 1 + γ = 1.5;
  D = 1 olduğu hâlde ⇒ **hız D tarafından belirlenmez**).
* Weierstrass: ölçülen eğim 2 − D'nin üstünde, fakat terim sayısıyla 2 − D'ye doğru monoton
  iniyor. Sonuç E ≍ ε^(2−D) sanısıyla **tutarlı**, ama sonlu çözünürlükte **kanıtlayıcı değil**.
* b tek olduğunda yansıtılmış W, W ile σ içinde aynı eğimi veriyor (tepe/vadi simetrisi).
* Takagi (D = 1, süreklilik modülü ε log 1/ε): eğim ≈ 1.1.

### Smith–Volterra–Cantor: limitlerin sırası

Her bileşene bir çekirdek; genişliği w ≥ 2ε olan dikdörtgen (4−π)ε² kaybeder, w < 2ε olan tümüyle
kaybolur (n = 3'te kesin motorla doğrulandı).

{q2["svc_table"]}

![SVC](figures/q2_svc_limits.png)

lim_{{ε→0}} lim_{{n→∞}} μ(A_n^ε) = 0 ≠ 1/2 = lim_{{n→∞}} lim_{{ε→0}} μ(A_n^ε): Örnek 7'deki
"yöntemin alanı kaçırdığı durum"un sonlu aşamalardaki izi.

---

## Soru 3 — Monotonluk karşı-örnek avcısı

{q3["table"]}

**Sonuç.** Doğrulanmış ihlal yok; bu, Teorem B'nin (A^ε ⊂ A^{{ε'}}, ε' < ε) kanıtıyla tutarlıdır.
Ekrandaki "0" değerleri eşit alanlı (ör. her iki ε'da da boş A) çiftlerden gelir; μ(A) > 0 olan
çiftlerde ihlale en yakın fark negatiftir. En büyük sıçramalar çekirdeğin Ω₋ε'ye girişi ve boğaz
atlaması eşiklerindedir — sınır durumları `reports/near_boundary/` altında JSON + SVG olarak
kaydedildi. Izgara motoru piksel ölçeğinde sahte ihlal üretebilir (bkz. `tests/test_grid.py`);
avcı bu yüzden kesin motoru kullanır.

Ham veriler: `{q1["data"]}`, `{q2["data"]}`, `{q3["data"]}`.
"""
    (REPORTS / "experiments_summary.md").write_text(md)
    print(f"reports/experiments_summary.md yazıldı ({elapsed:.0f} sn)")


if __name__ == "__main__":
    main()
