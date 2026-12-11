# §5'teki açık sorular üzerine notlar

Her iddianın yanında durumu yazılı:

- **[Kanıt]**: tam argüman burada.
- **[Kanıt taslağı]**: ana adımlar var, bazı ayrıntılar yazılmalı.
- **[Sanı]**: sayısal/sezgisel destek var, kanıt yok.
- **[Test]**: iddiayı sınayan pytest dosyası.

Gösterim makaledeki gibidir. B(p, ε) açık disk olduğundan **Ω₋ε kapalıdır**:
Ω₋ε = {p : dist(p, Ω^c) ≥ ε}. Zincir koşulu ‖p − q‖ < ε **kesin** eşitsizliktir. Bu iki seçim, aşağıda §4'teki sıçramaların hangi yönden olduğunu belirler.

---

## 1. Yapısal lemma: grafik altında problem 1B'ye iner

**Lemma A (dikey konvekslik) [Kanıt].** (x, y) ∈ Ω₋ε ve ε ≤ y' ≤ y ise (x, y') ∈ Ω₋ε.

*Kanıt.* |(u, v) − (x, y')| < ε olsun. O zaman (u, v + y − y') ∈ B((x, y), ε) ⊂ Ω olur. Buradan f₊(u) > v + (y − y') ≥ v çıkar. Ayrıca v > y' − ε ≥ 0 ve a < u < b. Yani (u, v) ∈ Ω. ∎

Buna göre Ω₋ε = {(x, y) : x ∈ J_ε, ε ≤ y ≤ h_ε(x)} biçimindedir, burada J_ε = {x : (x, ε) ∈ Ω₋ε}. Üst sınır şöyle yazılır:

  h_ε(x) = inf_{|u−x|<ε} ( f₊(u) − √(ε² − (u−x)²) )

Bu, f'nin yarım daireyle gri-ton erozyonudur ("rolling ball", Sternberg umbra).

**Sonuç A1 [Kanıt].** Ω₋ε'nin bileşenleri J_ε'nin kapalı aralıklarıdır. İki bileşen arasındaki uzaklık, aralıklar arasındaki **yatay boşluğa** eşittir.

Bunun nedeni: bileşenler I₁ × [ε, ·) ve I₂ × [ε, ·) şeritlerinde kalır, bu yüzden uzaklık ≥ boşluk. Taban noktaları (r₁, ε) ve (l₂, ε) bu değere ulaşır.

**Sonuç A2 [Kanıt].** ε-grafında yalnızca ardışık aralıklar komşu olabilir ve kenar ⇔ boşluk < ε. Dolayısıyla C_∞^ε'nin x-izdüşümü, "boşluk < ε" ile birleşen aralık kümelerinden çekirdekli olanların birleşimidir.

Parçalı doğrusal f için J_ε kapalı formda hesaplanır: grafiğin her parçasının açık ε-stadyumu ile y = ε doğrusunun kesişimi. Uygulama `umbra.py`'de.

**Sonuç A3: yöntem açmadan nerede ayrılır? [Kanıt].** J_ε'de boşluk yalnızca (x, ε) noktasının grafiğe uzaklığı < ε olduğunda oluşur. Bu da f'nin x'in ε-komşuluğunda 2ε'un altına inmesini gerektirir.

Dolayısıyla min f ≥ 2ε ise J_ε = [a+ε, b−ε] ve A_∞^ε = Ω₋ε ⊕ B(ε). Bu, ε-açmanın tam kendisidir.

Yöntemin klasik morfolojik açmadan farkı **yalnızca tabana yaklaşan çukurlarda** ortaya çıkar. Grafik altı bölgede "arkası genişleyen dar boğaz" (şişe) yoktur: üst seviye kümeleri {f > y} y arttıkça küçülür. Bu yüzden tüm boğazlar f'nin aşağı çukurlarıdır.

---

## 2. Dar boğaz sıçraması [Kanıt] [Test: `test_neck_seedless.py`]

**V-boğaz.** f(x) = min(H, g + |x − x₀| cot α). Burada α, düşeyle yapılan yarı açı.

Lemma A'ya göre boğazın altındaki J-boşluğu şöyledir:

| ε aralığı | boşluk | en yakın öğe |
|---|---|---|
| ε ≤ g/2 | 0 (Ω₋ε bağlantılı) | — |
| g/2 < ε ≤ g/(1+sin α) | 2√(g(2ε − g)) | V'nin ucu |
| ε ≥ g/(1+sin α) | 2(ε(1+sin α) − g sin α)/cos α | V'nin kenarı |

Boşluk < ε koşulundan sıçrama eşiği elde edilir:

- α ≤ 60° için: **ε\*(g, α) = (4 − 2√3)·g ≈ 0.5359·g**. Bu değer açıdan bağımsızdır, çünkü ε\* = 0.536g < g/(1+sin α) ⇔ sin α ≤ √3/2.
- α ≥ 60° için: ε\* = 2g sin α / (2 + 2 sin α − cos α). Bu ifade α → 90°'de g/2'ye iner.

Sonuçlar:

- ε ∈ (g/2, ε\*) iken **Ω₋ε kopuktur ama C_∞^ε boğazı geçer.** "Ω₋ε'nin çekirdekli bağlantılı bileşeni" yaklaşımı bu pencerede yanlış sonuç verir.
- Geçiş Ω'nun **aynı** bileşeni içindedir. Bu, makaledeki "çekirdeksiz bileşene ulaşılamaz" ifadesiyle çelişmez.
- f(x₀) = 0 olan noktalarda boşluk ≥ 2ε'dur, yani farklı Ω-bileşenleri arasında hiçbir zaman sıçrama olmaz.

Sayısal doğrulama: `umbra` motorunun hesapladığı boşluklar kapalı formla 1e-10 göreli farkla örtüşüyor. Bağımsız Shapely ε-grafı da aynı sıçrama kararlarını veriyor.

---

## 3. Soru 1: konveks olmayan PL bölgelerde hata

Önce Önerme 8'i dönme açısı β = π − θ ile yeniden yazalım:

  cot(θ/2) − (π−θ)/2 = tan(β/2) − β/2 =: g(β),   g(β) = β³/24 + O(β⁵).

g tek bir fonksiyondur. İçbükey köşede (β < 0) g(β) < 0 olur. Bu yüzden formülü tüm köşelere "körü körüne" uygulamak, içbükey köşelere negatif hata payı yazar ve yanlıştır.

**Önerme 8′ [Kanıt taslağı] [Test: `test_prop8.py::test_nonconvex_…`].** Ω basit bir çokgen (delikli de olabilir) ve S ∩ Ω₋ε ≠ ∅ olsun. Şu iki koşulu tanımlayalım:

- (E) Her kenar e = [vᵢ, vⱼ] için ε(tan(βᵢ⁺/2) + tan(βⱼ⁺/2)) ≤ |e|.
- (N) ε < ρ/2. Burada ρ, ortak köşesi olmayan kenarlar arasındaki en küçük uzaklık.

(E) ve (N) altında:

  **μ(Ω) − μ(A_∞^ε) = ε² Σ_{βᵢ > 0} g(βᵢ)**   (içbükey köşelerin katkısı tam sıfır).

*Taslak.* x ∈ Ω olsun, q en yakın sınır noktası ve d = dist(x, ∂Ω) < ε (d ≥ ε ise x ∈ Ω₋ε'dir).

- *q bir kenarın içindeyse:* c = q + ε·n (n içe normal) alınır. Bu disk, (N) sayesinde komşu olmayan kenarlara değmez.
  - Komşu kenar içbükey köşeyle bağlıysa, o kenar teğet doğrunun dış yarı düzlemindedir, yani diske değmez.
  - Dışbükey köşeyle bağlıysa, x ya köşe parçasındadır ya da kama açmasının bilinen sonucuyla örtülür. (E), teğet noktalarının kenar üzerinde kaldığını garanti eder.
- *q içbükey köşe v ise:* u = (x − v)/|x − v|, v'nin normal konisindedir. c = v + εu için kenar noktaları v + s·t, |st − εu|² = s² − 2sε⟨t, u⟩ + ε² ≥ ε² sağlar, çünkü ⟨t, u⟩ ≤ 0. Yani disk Ω'dadır ve x'i örter. **İçbükey köşede kayıp sıfırdır.**
- *Dışbükey köşe:* klasik köşe parçası kaybedilir, alanı ε²g(β).

Eksik adım: (N) altında Ω₋ε'nin bağlantılı olduğunun (ya da tamamının ε-zincirle erişilebilir olduğunun) yazılması. Sayısal olarak test ediliyor; 10 rastgele örnekte tek parça çıkıyor.

**Sayısal sonuç.** 10 rastgele konveks olmayan PL bölgede, ε ∈ {0.1, 0.5, 0.99}·ε₀ için hata formülle **1e-8 göreli** farkla örtüşüyor; kalan fark kayan nokta tabanı. Formülü tüm köşelere uygulayan "naif" sürüm ise belirgin biçimde farklı çıkıyor.

**Grafik altı yorumu.** PL f'nin içteki her kırılması, eğim azalıyorsa (yerel içbükey) Δ = arctan s_{k−1} − arctan s_k > 0 açısıyla dışbükey bir köşedir ve ε²(tan(Δ/2) − Δ/2) ≈ ε²Δ³/24 kaybettirir. Eğim artıyorsa (içbükey köşe) kayıp sıfırdır.

Düzgün içbükey bir f'yi giderek inceltilen PL ile yaklaşıklarsak ΣΔ sınırlı kalır, dolayısıyla ΣΔ³ → 0. Hata yalnızca dört sınır köşesinden gelir. Bu, eğriliği ≤ 1/ε olan düzgün bölgelerin ε-açık olmasıyla tutarlıdır.

**ε₀'ın ötesi.** Sapmalar iki kaynaktan gelir:

1. Kısa kenarlarda teğet taşması, yani (E)'nin bozulması.
2. Boğazlar, yani (N)'nin bozulması. Burada hem boğazdaki örtülmeyen alan hem de §2'deki sıçrama eşiği devreye girer.

Faz 3'teki deney bu iki eşiği ölçüp karşılaştıracak.

---

## 4. Soru 3: monotonluk. Cevap: evet [Kanıt] [**Lean 4'te kanıtlı**: `EpsilonFlow.filled_antitone`] [Test: `test_monotonicity.py`]

**Teorem B.** 0 < ε' < ε ise A_∞^ε ⊂ A_∞^{ε'}. Dolayısıyla ε ↦ μ(A_∞^ε) artmayan bir fonksiyondur; yani ε azaldıkça azalmaz.

*Kanıt.* δ = ε − ε' > 0 olsun.

**(i)** p ∈ Ω₋ε ve |p' − p| ≤ δ ise p' ∈ Ω₋ε'. Çünkü |y − p'| < ε' olduğunda |y − p| < ε' + δ = ε, dolayısıyla B(p', ε') ⊂ B(p, ε) ⊂ Ω.

**(ii)** C₀^ε = S ∩ Ω₋ε ⊂ S ∩ Ω₋ε' = C₀^{ε'}.

**(iii)** Zincirdeki bir adımı ele alalım: q, q⁺ ∈ Ω₋ε ve d = |q − q⁺| < ε. e birim yön olsun.

- d ≤ 2δ ise [q, q⁺] doğru parçasının her noktası uçlardan birine ≤ δ uzaklıktadır. (i)'ye göre parçanın tamamı Ω₋ε' içindedir, küçük adımlarla ε'-zinciri kurulur.
- d > 2δ ise u = q + δe ve v = q⁺ − δe noktaları Ω₋ε' içindedir. Uçlarına küçük adımlarla bağlanırlar. Ayrıca |u − v| = d − 2δ < ε − 2δ = 2ε' − ε < ε'.

Böylece her ε-zinciri bir ε'-zincirine dönüşür ve C_∞^ε ⊂ C_∞^{ε'} olur.

**(iv)** x ∈ B(p, ε), p ∈ C_∞^ε olsun.

- |x − p| < ε' ise x ∈ B(p, ε') olur, bitti.
- Değilse p' = p + δ(x − p)/|x − p| alınır. Bu durumda |x − p'| = |x − p| − δ < ε'. p' noktası (i)'ye göre Ω₋ε' içindedir ve p'ye doğru parçasıyla bağlıdır, dolayısıyla p' ∈ C_∞^{ε'}. ∎

**Sonuçlar.**

1. Teorem 4'teki lim = sup eşitliği kendiliğinden gelir.
2. μ(A^ε) monotondur, bu yüzden en fazla sayılabilir sayıda süreksizliği (sıçraması) vardır. Sıçramalar ε azaldıkça hep yukarı doğrudur.
3. **Sıçramaların iki türü zıt yarı-sürekliliğe sahiptir.**
   - *Tohum girişi:* C₀ ≠ ∅ ⇔ dist(s, ∂Ω) ≥ ε. Bu koşul kapalıdır, yani eşitlikte çekirdek dahil edilir. Kayıp ε'un sağ tarafında olur.
   - *Boğaz atlaması:* boşluk < ε koşulu açıktır, yani eşitlikte atlama yoktur. Kazanç ε'un sol tarafında olur.
   - Bu yüzden μ(A^ε) genel olarak ne soldan ne sağdan süreklidir. Faz 3'teki taramalar eşiklerin iki yanını da örneklemeli.
4. [Örnek taslağı] Boğaz derinlikleri gₖ → 0 olan sonsuz çukur dizisiyle sıçramalar ε → 0'da birikebilir. Teorem 4 yine geçerlidir, ama yakınsama "merdiven" biçimindedir.

Sayısal testte, 6 rastgele çukurlu profil ve 40 ε değeri üzerinde alanın monotonluğu ve A^ε ⊂ A^{ε'} içermesi yay yaklaşıklığı toleransı içinde doğrulanıyor. Ayrıca motorun ürettiği her monotonluk ihlali artık **kesin olarak** bir ayrıklaştırma hatasıdır. Bu, ızgara motoru (Faz 2) için hazır bir doğrulama ölçütü sağlıyor.

---

## 5. Soru 2: pürüzlü grafikler ve yakınsama hızı

**5.1 İndirgeme [Kanıt].** min f ≥ 2ε olsun. Sonuç A3'e göre A = açma olur ve Lemma A'ya göre A'nın her sütunu bir aralıktır:

  E(ε) := μ(Ω) − μ(A^ε) = ∫ (f − T_ε) du + (duvar terimleri),
  T_ε = (f ⊖ b_ε) ⊕ b_ε.

Burada b_ε yarım daire yapısal fonksiyonu, T_ε da f'nin gri-ton açmasıdır.

**5.2 Üst sınır [Kanıt].** T(u) ≥ h(u) + ε ≥ min_{|t−u|<ε} f(t). Bundan şu çıkar:

  f(u) − T(u) ≤ osc_{[u−ε, u+ε]} f.

Duvar şeritleri (genişlik ε) en fazla ε·osc + 2ε² ekler. Dolayısıyla:

  **E(ε) ≤ V_f(2ε) + 4ε²,   V_f(r) := ∫_a^b osc_{[u−r, u+r]} f du.**

V_f, Tricot ve arkadaşlarının "varyasyon yöntemi" büyüklüğüdür: V_f(r) = r^{2−D+o(1)}, D grafiğin kutu boyutu.

Buradan **E(ε) = O(ε^{2−D−o(1)})** elde edilir, yani hata üssü ≥ 2 − D. Weierstrass W = Σ aⁿ cos(bⁿπx) (ab > 1) için doğrudan: W, α = −ln a/ln b = 2 − D üslü Hölder olduğundan E(ε) ≤ C ε^{2−D}.

**5.3 D tek başına hızı belirlemez [Kanıt].** f(x) = c − |x|^γ, x ∈ [−1, 1], 0 < γ < 1 olsun. Her iki yarıda monoton olduğu için grafik doğrultulabilir, yani **D = 1**.

Bu f'nin tepe noktası ince bir "kule"dir: y yüksekliğindeki yatay kesit (−(c−y)^{1/γ}, (c−y)^{1/γ}).

- Ω'daki bir B(p, ε) diskinin merkezindeki yatay kirişin uzunluğu 2ε'dur. Bu kiriş Ω'nun kesitine sığmalıdır, dolayısıyla merkez derinliği ≥ ε^γ.
- Diskin içerdiği her noktanın derinliği > ε^γ − ε olur.
- Demek ki derinliği < ε^γ − ε olan bütün noktalar örtülmez:

  E(ε) ≥ ∫₀^{ε^γ−ε} 2δ^{1/γ} dδ ≍ ε^{1+γ}.

PL f için de D = 1 ama E ≍ ε². Yani **D = 1 iken hata üssü (1, 2] aralığındaki değerleri alabiliyor.** Hız, kutu boyutundan daha ince bir değişmeze bağlı.

[Test: `test_spire.py`] Sayısal olarak alt sınır **asimptotik olarak keskin**: E(ε)/alt sınır oranı ε → 0'da 1'e iniyor (γ = 0.3, 0.5, 0.7 için ε = 0.003'te sırasıyla 1.04, 1.10, 1.32). Log-log eğimi de 1+γ'ya yaklaşıyor. Dolayısıyla sanı: E(ε) ~ (2γ/(1+γ))·ε^{1+γ}.

Mekanizma §3 ile aynı: **yukarı tepeler alan kaybettirir, aşağı vadiler (içbükey köşe benzeri) neredeyse hiç kaybettirmez.** y ↦ c − y yansıması grafiğin metrik fraktal değişmezlerini korur ama tepe ile vadinin yerini değiştirir.

**5.4 Sanı (Weierstrass) [Sanı].** b tek tamsayı olsun. O zaman W(x + 1) = −W(x), yani tepeler ile vadiler istatistiksel olarak simetriktir. Bu durumda E(ε) ≍ ε^{2−D} beklenir.

Sezgisel gerekçe: ε ölçeğinde birim uzunluk başına ~1/ε tepe vardır, yükseklikleri ~ε^α'dır ve genişliği < 2ε olan uçları kaybedilir.

Bunu genel bir ölçüte çevirmek için önerim: **"açma boyutu"** D_open := 2 − lim log E(ε)/log ε tanımlansın. 5.2'ye göre D_open ≤ D. Sanı: tepe/vadi simetrik grafiklerde (Weierstrass, fBm) D_open = D.

Faz 3 deneyi şunları yapacak:

- log-log eğimini b^{−N} kesme ölçeğinin üstünde ölçecek.
- E(ε)/V_f(2ε) oranının sabite gidip gitmediğine bakacak.
- Aynı grafiği yansıtarak asimetriyi ölçecek.

**5.5 Taban çukurları.** min f < 2ε ise, ulaşılmamış aralıklar ek bir terim getirir. Bu terimin büyüklüğü, sıçrama eşiklerinin ε'a göre dağılımıyla belirlenir (§2, §4).

---

## 6. Özet

| Soru | Durum | Cevap |
|---|---|---|
| 1 | Kanıt taslağı + sayısal (1e-8) | Evet: ε < ε₀ için hata = ε² Σ_{β>0} (tan(β/2) − β/2). İçbükey köşelerin katkısı tam sıfır. |
| 2 | Üst sınır kanıtlı, alt sınır örnekli, Weierstrass için sanı | E(ε) ≤ V_f(2ε) + 4ε² = O(ε^{2−D}). Hızı D tek başına belirlemiyor (kule örneği). Weierstrass için ε^{2−D} sanısı. |
| 3 | Kanıt | Evet, küme anlamında monoton. Sıçramalar var; iki türü zıt yarı-süreklilikte. |
| — | Kanıt | Yapısal: problem 1B'ye iniyor. Yöntem açmadan yalnızca f < 2ε çukurlarında ayrılıyor. V-boğaz eşiği (4 − 2√3)g. |

**Literatür (künyeler hafızadan, doğrulanmalı; tarama yapılmadı):**

- Matheron (1975), Serra (1982): açma, r-düzgün kümeler.
- Sternberg (1983): umbra / rolling-ball.
- Dubuc, Quiniou, Roques-Carmes, Tricot, Zucker (1989): profillerin fraktal boyutu için varyasyon yöntemi.
- Maragos & Sun (1993): morfolojik örtülerle fraktal boyut.
- Kaplan, Mallet-Paret, Yorke (1984) ve Hu & Lau (1993): Weierstrass grafiğinin boyutu.

Çekirdekten zincirle erişilebilirlik (sıçrama penceresi, Teorem B'nin bu hâli) ve "açma boyutu" ile tepe/vadi asimetrisi bu listede görmediğim kısımlar. Yenilik iddiası için hedefli bir tarama gerekli.


---

## 7. Faz 2–6'dan gelen ek bulgular (Aralık 2026)

* **Teorem B formal olarak doğrulandı** (`formal/EpsilonFlow/Monotone.lean`): herhangi bir
  (yarı) normlu reel vektör uzayında, herhangi Ω ve S için 0 < ε' ≤ ε ⇒ A^ε ⊂ A^{ε'}. Yalnızca
  standart aksiyomlar (`propext`, `Classical.choice`, `Quot.sound`). Kâğıt üstü kanıttaki tek
  incelik: kırpma miktarı s = min(δ, d/2) alınarak d ≤ 2δ ve d > 2δ durumları birleştirildi.
* **Çekirdeksiz bileşene ulaşılamazlık** da formal (`filled_disjoint_of_seedless`).
* **Önerme 8′'nün yeterli koşulu keskin olabilir**: L, T ve çentikte ε₀ = ρ/2 tam olarak
  (ikiye bölmeyle 1e-9). Testere ve rastgele PL'de koşul %20–35 tutucu; orada ilk bozulma
  kenar taşmasından gelir ve E/ε² dışbükey toplamın *altına* iner.
* **Soru 2, kesme etkisi**: Weierstrass'ta ölçülen eğim 2 − D'nin 0.07–0.15 üstündedir; aynı ε
  penceresinde terim sayısı arttıkça monoton olarak 2 − D'ye iner (örnek sayısından bağımsız).
  Sanıyla tutarlı, kanıtlayıcı değil. Kule örneğinde alt sınır asimptotik olarak keskin.
* **Ayrık modelin sınırı**: ızgara motoru piksel ölçeğinde monotonluğu bozabilir (≤ 0.05·h·çevre);
  Teorem B nedeniyle bunlar ayrıklaştırma hatasıdır, sahte karşı-örnek değildir.


---

## 8. Faz 7–10'dan gelen ek bulgular

* **Teorem 4 ve Lemma 3 formal olarak doğrulandı.** Teorem 4'ün yeni kanıtı iç regülerliği
  kullanır (kompakt K ⊂ Ω, sonlu top örtüsü, tohumlara giden yollar, kalınlaştırma) ve μ(Ω) < ∞
  varsayımı gerektirmez; Lemma 3 düzgün bölüntüler + baskın yakınsama ile kanıtlanır (f₊'nın
  ölçülebilirliği yakınsamadan gelir). Lean kaynaklarında yer tutucu kanıt kalmadı.
* **Yüksek boyut:** n-boyutlu kutuda μ(Ω) − μ(A) = Σ_{m=2}^{n} (2ᵐ − κ_m) εᵐ e_{n−m}(w − 2ε);
  n = 3: (4 − π)(w + d + h − 6ε)ε² + (8 − 4π/3)ε³ (Steiner formülünden; m = 1 terimi 2 − κ₁ = 0).
* **3B tünel:** boşluk 2B koridorla aynı, L + 2√(ε² − w²/4); fakat Ω₋ε'nin ağızdaki ucu koni
  biçimlidir ve ızgarada ε/h ≈ 12'de atlama kaçırılabilir (sayısal gözlem).
* **Kırıcı test bulgusu:** hypothesis, kenar koşulunun eşitliğe çok yakın olduğu (frac = 0.99999)
  bir dörtgende GEOS negatif buffer'ının 1.8e-4 hata verdiğini buldu; neden girdi sadeleştirmesi.
  Erozyon artık kenar bantları ∪ köşe diskleriyle hesaplanıyor (hata 1.6e-9).
