# Bölüm 5 deneyleri — özet

Bu dosya `python experiments/run_all.py` ile otomatik üretilir (125 sn).
Teorik arka plan ve kanıtlar: [`docs/acik_sorular.md`](../docs/acik_sorular.md).

![Şekil 1](figures/figure1.png)

![Dar boğazın açılışı](figures/neck_opening.gif)

---

## Soru 1 — Konveks olmayan PL bölgelerde hata

Kesin motorla (Shapely, k = 512 + Richardson) hesaplanan E(ε), iki tahminle karşılaştırıldı:
S⁺ = Σ_{β>0} g(β) (yalnızca dışbükey köşeler, Önerme 8′) ve S = Σ g(β) (formül tüm köşelere).
"ε₀ (ampirik)" formülün 1e-6 göreli doğrulukla geçerli kaldığı en büyük ε'dur (ikiye bölmeyle).

| Bölge | dışbükey | içbükey | S⁺ | S (tümü) | ε_yeterli | ε₀ (ampirik) | ε₀/ε_yeterli | max |sapma| (ε ≤ ε_yeterli) | naif formül sapması |
|---|---|---|---|---|---|---|---|---|---|
| L-şekli | 5 | 1 | 1.073 | 0.8584 | 0.5 | 0.5 | 1 | 7.546e-12 | 0.2 |
| T-şekli | 6 | 2 | 1.288 | 0.8584 | 0.5 | 0.5 | 1 | 4.802e-11 | 0.3333 |
| Testere (6 diş) | 9 | 6 | 3.452 | 2.449 | 0.1667 | 0.1998 | 1.199 | 1.21e-09 | 0.2906 |
| Çentik | 6 | 2 | 1.288 | 0.8584 | 0.25 | 0.25 | 1 | 6.664e-11 | 0.3333 |
| Rastgele içbükey PL | 8 | 3 | 1.038 | 0.586 | 0.2502 | 0.3381 | 1.351 | 7.324e-09 | 0.4353 |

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

| fonksiyon | D | 2 − D | beklenen | eğim | ±σ | V_f eğimi | min E/V | max E/V |
|---|---|---|---|---|---|---|---|---|
| W(a=0.5, b=3) | 1.369 | 0.6309 | 0.6309 | 0.7459 | 0.01943 | 0.6331 | 0.09658 | 0.1449 |
| W(a=0.6, b=3) | 1.535 | 0.465 | 0.465 | 0.5909 | 0.02248 | 0.4905 | 0.1446 | 0.2074 |
| W(a=0.7, b=3) | 1.675 | 0.3247 | 0.3247 | 0.4747 | 0.0228 | 0.3777 | 0.1902 | 0.2657 |
| W(a=0.45, b=5) | 1.504 | 0.4961 | 0.4961 | 0.5677 | 0.0282 | 0.5047 | 0.1453 | 0.2001 |
| W(a=0.6, b=5) | 1.683 | 0.3174 | 0.3174 | 0.4089 | 0.024 | 0.3473 | 0.2196 | 0.2879 |
| −W(a=0.6, b=3) (yansıma) | 1.535 | 0.465 | 0.465 | 0.5706 | 0.02737 | 0.4905 | 0.143 | 0.2028 |
| Takagi | 1 | 1 | 1 | 1.096 | 0.02763 | 0.8705 | 0.01353 | 0.02699 |
| Kule γ=0.5 | 1 | 1 | 1.5 | 1.447 | 0.001585 | 0.9673 | 0.003968 | 0.0164 |
| Düzgün 1 + 0.3 sin πx | 1 | 1 | 2 | 1.998 | 0.001329 | 0.9861 | 0.0008309 | 0.01658 |

![Soru 2](figures/q2_fractal_scaling.png)

**Kesme duyarlılığı.** Aynı ε penceresinde eğim, Weierstrass serisindeki terim sayısı arttıkça
monoton biçimde 2 − D'ye doğru iner; örnek sayısı (2¹⁶ ↔ 2¹⁸) eğimi değiştirmez. Yani yukarıdaki
tablodaki +0.07…0.15'lik fazlalık ayrıklaştırmadan değil sonlu kesmeden gelir:

| W | örnek | terim | en ince ölçek | eğim | ±σ | 2 − D |
|---|---|---|---|---|---|---|
| a=0.5, b=3 | 2^14 | 6 | 0.00823 | 0.9667 | 0.03149 | 0.6309 |
| a=0.5, b=3 | 2^16 | 9 | 0.0003048 | 0.7422 | 0.02719 | 0.6309 |
| a=0.5, b=3 | 2^16 | 11 | 3.387e-05 | 0.7214 | 0.02575 | 0.6309 |
| a=0.5, b=3 | 2^18 | 13 | 3.763e-06 | 0.705 | 0.02489 | 0.6309 |
| a=0.6, b=3 | 2^14 | 6 | 0.00823 | 0.8437 | 0.03544 | 0.465 |
| a=0.6, b=3 | 2^16 | 9 | 0.0003048 | 0.5855 | 0.02571 | 0.465 |
| a=0.6, b=3 | 2^16 | 11 | 3.387e-05 | 0.5542 | 0.02237 | 0.465 |
| a=0.6, b=3 | 2^18 | 13 | 3.763e-06 | 0.5289 | 0.02047 | 0.465 |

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

| aşama n | bileşen | μ(K_n) | μ(A)/μ(K_n), ε=0.001 | μ(A)/μ(K_n), ε=0.003 | μ(A)/μ(K_n), ε=0.01 | μ(A)/μ(K_n), ε=0.03 |
|---|---|---|---|---|---|---|
| 0 | 1 | 1 | 1 | 1 | 0.9999 | 0.9992 |
| 1 | 2 | 0.75 | 1 | 1 | 0.9998 | 0.9979 |
| 2 | 4 | 0.625 | 1 | 1 | 0.9995 | 0.9951 |
| 3 | 8 | 0.5625 | 1 | 0.9999 | 0.9988 | 0.989 |
| 4 | 16 | 0.5312 | 1 | 0.9998 | 0.9974 | 0 |
| 5 | 32 | 0.5156 | 0.9999 | 0.9995 | 0 | 0 |
| 6 | 64 | 0.5078 | 0.9999 | 0.999 | 0 | 0 |
| 7 | 128 | 0.5039 | 0.9998 | 0 | 0 | 0 |
| 8 | 256 | 0.502 | 0 | 0 | 0 | 0 |
| 9 | 512 | 0.501 | 0 | 0 | 0 | 0 |

![SVC](figures/q2_svc_limits.png)

lim_{ε→0} lim_{n→∞} μ(A_n^ε) = 0 ≠ 1/2 = lim_{n→∞} lim_{ε→0} μ(A_n^ε): Örnek 7'deki
"yöntemin alanı kaçırdığı durum"un sonlu aşamalardaki izi.

---

## Soru 3 — Monotonluk karşı-örnek avcısı

| ölçüt | değer |
|---|---|
| senaryo (PL + çokgen) | 500 + 500 = 1000 |
| sınanan (ε₁ < ε₂) çifti | 7000 |
| DE değerlendirmesi | 2660 |
| doğrulanmış ihlal | 0 |
| taramadaki en büyük (μ(A^{ε₂}) − μ(A^{ε₁}))/μ(Ω) | 0 |
| μ(A) > 0 olan çiftlerde ihlale en yakın fark (≤ 0 beklenir) | -2.934e-08 |
| DE'nin bulduğu en büyük ihlal | -0 |
| en büyük sıçrama μ-oranı (sınır durumu) | 1 |
| ızgara: sahte ihlalli senaryo | 0 / 60 |
| ızgara: en büyük sahte ihlal (h·çevre birimi) | 0 |

**Sonuç.** Doğrulanmış ihlal yok; bu, Teorem B'nin (A^ε ⊂ A^{ε'}, ε' < ε) kanıtıyla tutarlıdır.
Ekrandaki "0" değerleri eşit alanlı (ör. her iki ε'da da boş A) çiftlerden gelir; μ(A) > 0 olan
çiftlerde ihlale en yakın fark negatiftir. En büyük sıçramalar çekirdeğin Ω₋ε'ye girişi ve boğaz
atlaması eşiklerindedir — sınır durumları `reports/near_boundary/` altında JSON + SVG olarak
kaydedildi. Izgara motoru piksel ölçeğinde sahte ihlal üretebilir (bkz. `tests/test_grid.py`);
avcı bu yüzden kesin motoru kullanır.

Ham veriler: `data/q1_nonconvex_error.json`, `data/q2_fractal_scaling.json`, `data/q3_monotonicity_hunter.json`.
