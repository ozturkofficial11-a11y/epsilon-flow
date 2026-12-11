/-
# Lemma 3: μ(Ω) = ∫ f₊ = ∫̲ f (alt Darboux integrali)

Alt Darboux integrali makaledeki gibi tanımlanır: ∫̲ f = sup_P L(f, P),
L(f, P) = Σ (x_{i+1} − x_i) · inf_{[x_i, x_{i+1}]} f.

Kanıt:
* (≥) her açık hücrede m_i ≤ f₊ ⇒ L(f, P) ≤ ∫ f₊;
* (≤) düzgün bölüntülerin basamak fonksiyonları φ_N, bölüntü noktaları (sayılabilir ⇒ ölçüsü
  sıfır) dışında f₊'ya yakınsar ve 0 ≤ φ_N ≤ M; baskın yakınsama ⇒ L(f, P_N) = ∫ φ_N → ∫ f₊.
  (Bu yakınsama f₊'nın ölçülebilirliğini de verir.)
* μ(Ω): Lemma 2 ⇒ Ω = regionBetween 0 f₊ (a, b); Tonelli (`volume_regionBetween_eq_integral`).
-/
import EpsilonFlow.Region

open Set Filter Topology MeasureTheory intervalIntegral
open scoped Interval

namespace EpsilonFlow

/-- [a, b]'nin bir bölüntüsü: a = P 0 < P 1 < … < P n = b. -/
structure IsPartition (a b : ℝ) (n : ℕ) (P : ℕ → ℝ) : Prop where
  first : P 0 = a
  last : P n = b
  strict : ∀ i < n, P i < P (i + 1)

/-- m_i = inf_{[P i, P (i+1)]} f. -/
noncomputable def cellInf (f : ℝ → ℝ) (P : ℕ → ℝ) (i : ℕ) : ℝ :=
  sInf (f '' Icc (P i) (P (i + 1)))

/-- Alt Darboux toplamı L(f, P). -/
noncomputable def lowerSum (f : ℝ → ℝ) (P : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ i ∈ Finset.range n, (P (i + 1) - P i) * cellInf f P i

/-- Alt Darboux integrali ∫̲ f = sup_P L(f, P). -/
noncomputable def lowerDarboux (a b : ℝ) (f : ℝ → ℝ) : ℝ :=
  sSup {L | ∃ n P, IsPartition a b n P ∧ L = lowerSum f P n}

variable {a b M : ℝ} {f : ℝ → ℝ}

section Bounds

variable (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M)
include hf0

lemma bddBelow_image (s : Set ℝ) : BddBelow (f '' s) :=
  ⟨0, by rintro _ ⟨t, _, rfl⟩; exact hf0 t⟩

lemma cellInf_le {P : ℕ → ℝ} {i : ℕ} {t : ℝ} (ht : t ∈ Icc (P i) (P (i + 1))) :
    cellInf f P i ≤ f t :=
  csInf_le (bddBelow_image hf0 _) (mem_image_of_mem f ht)

lemma cellInf_nonneg {P : ℕ → ℝ} {i : ℕ} (hP : P i ≤ P (i + 1)) : 0 ≤ cellInf f P i :=
  le_csInf ((nonempty_Icc.2 hP).image f) (by rintro _ ⟨t, _, rfl⟩; exact hf0 t)

include hfM in
lemma cellInf_le_M {P : ℕ → ℝ} {i : ℕ} (hP : P i ≤ P (i + 1)) : cellInf f P i ≤ M :=
  (cellInf_le hf0 (left_mem_Icc.2 hP)).trans (hfM _)

include hfM in
lemma bddAbove_env {x : ℝ} (hx : x ∈ Icc a b) :
    BddAbove (range fun r : Ioi (0 : ℝ) => ⨅ t : nbhdPts a b x r, f t.1) := by
  refine ⟨M, ?_⟩
  rintro _ ⟨r, rfl⟩
  have := nbhdPts_nonempty hx r
  exact (ciInf_le ⟨0, by rintro _ ⟨t, rfl⟩; exact hf0 _⟩ ⟨x, hx, by
    rw [sub_self, abs_zero]; exact r.2⟩).trans (hfM x)

include hfM in
lemma lowerEnv_nonneg {x : ℝ} (hx : x ∈ Icc a b) : 0 ≤ lowerEnv a b f x := by
  let one : Ioi (0 : ℝ) := ⟨1, mem_Ioi.2 one_pos⟩
  have := nbhdPts_nonempty hx one
  refine le_trans ?_ (le_ciSup (bddAbove_env hf0 hfM hx) one)
  exact le_ciInf fun t => hf0 _

include hfM in
lemma lowerEnv_le {x : ℝ} (hx : x ∈ Icc a b) : lowerEnv a b f x ≤ M := by
  apply ciSup_le
  intro r
  have := nbhdPts_nonempty hx r
  exact (ciInf_le ⟨0, by rintro _ ⟨t, rfl⟩; exact hf0 _⟩ ⟨x, hx, by
    rw [sub_self, abs_zero]; exact r.2⟩).trans (hfM x)

include hfM in
/-- Açık hücrede m_i ≤ f₊(x). -/
lemma cellInf_le_lowerEnv {P : ℕ → ℝ} {i : ℕ} {x : ℝ} (hx : x ∈ Ioo (P i) (P (i + 1)))
    (hab : Icc (P i) (P (i + 1)) ⊆ Icc a b) : cellInf f P i ≤ lowerEnv a b f x := by
  have hxab : x ∈ Icc a b := hab (Ioo_subset_Icc_self hx)
  set r := min (x - P i) (P (i + 1) - x) with hr
  have hrpos : 0 < r := lt_min (by linarith [hx.1]) (by linarith [hx.2])
  let r' : Ioi (0 : ℝ) := ⟨r, hrpos⟩
  have := nbhdPts_nonempty hxab r'
  refine le_trans ?_ (le_ciSup (bddAbove_env hf0 hfM hxab) r')
  refine le_ciInf fun t => cellInf_le hf0 ?_
  have ht := t.2.2
  rw [abs_lt] at ht
  have h1 : r ≤ x - P i := min_le_left _ _
  have h2 : r ≤ P (i + 1) - x := min_le_right _ _
  exact ⟨by linarith [ht.1], by linarith [ht.2]⟩

end Bounds

lemma IsPartition.ge {n : ℕ} {P : ℕ → ℝ} (h : IsPartition a b n P) : ∀ i ≤ n, a ≤ P i := by
  intro i
  induction i with
  | zero => intro _; rw [h.first]
  | succ i ih => intro hi; exact (ih (Nat.le_of_succ_le hi)).trans (h.strict i hi).le

lemma IsPartition.le {n : ℕ} {P : ℕ → ℝ} (h : IsPartition a b n P) : ∀ i ≤ n, P i ≤ b := by
  have key : ∀ j i, i + j = n → P i ≤ b := by
    intro j
    induction j with
    | zero => intro i hi; rw [Nat.add_zero] at hi; rw [hi, h.last]
    | succ j ih =>
      intro i hi
      exact (h.strict i (by omega)).le.trans (ih (i + 1) (by omega))
  intro i hi
  exact key (n - i) i (by omega)

/-- Düzgün bölüntü U_N(i) = a + i(b − a)/N. -/
noncomputable def unif (a b : ℝ) (N : ℕ) (i : ℕ) : ℝ := a + i * (b - a) / N

/-- φ_N(x) = m_⌊(x − a)N/(b − a)⌋ (düzgün bölüntünün basamak fonksiyonu). -/
noncomputable def stepFun (a b : ℝ) (f : ℝ → ℝ) (N : ℕ) (x : ℝ) : ℝ :=
  cellInf f (unif a b N) ⌊(x - a) * N / (b - a)⌋₊

lemma unif_succ_sub (N i : ℕ) (hN : 0 < N) : unif a b N (i + 1) - unif a b N i = (b - a) / N := by
  simp only [unif]
  push_cast
  field_simp
  ring

lemma unif_isPartition (hab : a < b) {N : ℕ} (hN : 0 < N) : IsPartition a b N (unif a b N) where
  first := by simp [unif]
  last := by simp only [unif]; field_simp; ring
  strict i _ := by
    have := unif_succ_sub (a := a) (b := b) N i hN
    have : 0 < (b - a) / N := div_pos (by linarith) (by exact_mod_cast hN)
    linarith

/-- (x − a)N/(b − a) ile hücre ilişkisi. -/
lemma unif_lt_iff (hab : a < b) {N : ℕ} (hN : 0 < N) (i : ℕ) (x : ℝ) :
    unif a b N i < x ↔ (i : ℝ) < (x - a) * N / (b - a) := by
  have hba : 0 < b - a := by linarith
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  simp only [unif]
  rw [lt_div_iff₀ hba, ← sub_pos, ← sub_pos (a := _ * _)]
  constructor <;> intro h
  · have : 0 < (x - (a + i * (b - a) / N)) * N := mul_pos h hNr
    have e : (x - (a + i * (b - a) / N)) * N = (x - a) * N - i * (b - a) := by
      field_simp; ring
    linarith
  · have e : (x - a) * N - i * (b - a) = (x - (a + i * (b - a) / N)) * N := by
      field_simp; ring
    rw [e] at h
    exact pos_of_mul_pos_left h hNr.le

lemma lt_unif_iff (hab : a < b) {N : ℕ} (hN : 0 < N) (i : ℕ) (x : ℝ) :
    x < unif a b N i ↔ (x - a) * N / (b - a) < i := by
  have hba : 0 < b - a := by linarith
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  simp only [unif]
  rw [div_lt_iff₀ hba]
  have e : (i * (b - a) - (x - a) * N) = (a + i * (b - a) / N - x) * N := by field_simp; ring
  constructor <;> intro h
  · have : 0 < (a + i * (b - a) / N - x) * N := mul_pos (by linarith) hNr
    linarith
  · have h' : 0 < (a + i * (b - a) / N - x) * N := by linarith
    have := pos_of_mul_pos_left h' hNr.le
    linarith

lemma stepFun_eq (hab : a < b) {N i : ℕ} (hN : 0 < N) {x : ℝ}
    (hx : x ∈ Ioo (unif a b N i) (unif a b N (i + 1))) :
    stepFun a b f N x = cellInf f (unif a b N) i := by
  simp only [stepFun]
  congr 1
  have h1 := (unif_lt_iff hab hN i x).1 hx.1
  have h2 := (lt_unif_iff hab hN (i + 1) x).1 hx.2
  push_cast at h2
  rw [Nat.floor_eq_iff (le_trans (Nat.cast_nonneg i) h1.le)]
  exact ⟨h1.le, h2⟩

lemma unif_mono (hab : a < b) (N i : ℕ) : unif a b N i ≤ unif a b N (i + 1) := by
  simp only [unif]
  push_cast
  have : (i : ℝ) * (b - a) / N ≤ (i + 1) * (b - a) / N := by
    apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg N)
    nlinarith
  linarith

lemma ae_ne (c : ℝ) : ∀ᵐ x ∂(volume : Measure ℝ), x ≠ c := by
  rw [ae_iff]
  simp only [ne_eq, not_not, ofPred_eq_eq_singleton]
  exact measure_singleton c

lemma intervalIntegrable_of_bounded {g : ℝ → ℝ} {u v : ℝ} (huv : u ≤ v)
    (hg : AEStronglyMeasurable g (volume.restrict (Ioc u v))) (hb : ∀ x, |g x| ≤ M) :
    IntervalIntegrable g volume u v := by
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le huv]
  exact Integrable.of_bound hg M (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact hb x)

/-- Her alt toplam ∫ f₊'yı aşmaz. -/
lemma lowerSum_le_integral (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) {n : ℕ} {P : ℕ → ℝ}
    (hP : IsPartition a b n P) (hint : IntervalIntegrable (lowerEnv a b f) volume a b) :
    lowerSum f P n ≤ ∫ x in a..b, lowerEnv a b f x := by
  have hab : a ≤ b := by have := hP.ge n le_rfl; rwa [hP.last] at this
  have hsub : ∀ k < n, Icc (P k) (P (k + 1)) ⊆ Icc a b := fun k hk =>
    Icc_subset_Icc (hP.ge k hk.le) (hP.le (k + 1) hk)
  have hint' : ∀ k < n, IntervalIntegrable (lowerEnv a b f) volume (P k) (P (k + 1)) :=
    fun k hk => hint.mono_set (by
      rw [uIcc_of_le (hP.strict k hk).le, uIcc_of_le hab]; exact hsub k hk)
  have hsum := sum_integral_adjacent_intervals hint'
  rw [hP.first, hP.last] at hsum
  rw [← hsum, lowerSum]
  refine Finset.sum_le_sum fun k hk => ?_
  have hk := Finset.mem_range.1 hk
  have hle := (hP.strict k hk).le
  have hc : ∫ _ in P k..P (k + 1), cellInf f P k = (P (k + 1) - P k) * cellInf f P k := by
    rw [intervalIntegral.integral_const, smul_eq_mul]
  rw [← hc]
  refine intervalIntegral.integral_mono_ae_restrict hle intervalIntegrable_const (hint' k hk) ?_
  rw [EventuallyLE, ae_restrict_iff' measurableSet_Icc]
  filter_upwards [ae_ne (P k), ae_ne (P (k + 1))] with x h1 h2 hx
  exact cellInf_le_lowerEnv hf0 hfM ⟨lt_of_le_of_ne hx.1 (Ne.symm h1),
    lt_of_le_of_ne hx.2 h2⟩ (hsub k hk)

lemma measurable_stepFun (N : ℕ) : Measurable (stepFun a b f N) := by
  unfold stepFun
  have h1 : Measurable fun x : ℝ => (x - a) * (N : ℝ) / (b - a) :=
    (by fun_prop : Continuous fun x : ℝ => (x - a) * (N : ℝ) / (b - a)).measurable
  exact (measurable_from_nat (f := fun i => cellInf f (unif a b N) i)).comp
    (Nat.measurable_floor.comp h1)

lemma stepFun_bounds (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) (N : ℕ) (x : ℝ) :
    0 ≤ stepFun a b f N x ∧ stepFun a b f N x ≤ M :=
  ⟨cellInf_nonneg hf0 (unif_mono hab N _), cellInf_le_M hf0 hfM (unif_mono hab N _)⟩

/-- ∫ φ_N = L(f, U_N). -/
lemma integral_stepFun (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) {N : ℕ}
    (hN : 0 < N) : ∫ x in a..b, stepFun a b f N x = lowerSum f (unif a b N) N := by
  have hP := unif_isPartition hab hN
  have hint : ∀ k < N, IntervalIntegrable (stepFun a b f N) volume (unif a b N k)
      (unif a b N (k + 1)) := fun k _ =>
    intervalIntegrable_of_bounded (unif_mono hab N k) (measurable_stepFun N).aestronglyMeasurable
      fun x => by
        rw [abs_of_nonneg (stepFun_bounds hab hf0 hfM N x).1]
        exact (stepFun_bounds hab hf0 hfM N x).2
  have hsum := sum_integral_adjacent_intervals hint
  rw [hP.first, hP.last] at hsum
  rw [← hsum, lowerSum]
  refine Finset.sum_congr rfl fun k hk => ?_
  have hk := Finset.mem_range.1 hk
  rw [intervalIntegral.integral_congr_ae (g := fun _ => cellInf f (unif a b N) k),
    intervalIntegral.integral_const, smul_eq_mul]
  filter_upwards [ae_ne (unif a b N (k + 1))] with x hx hxI
  rw [uIoc_of_le (unif_mono hab N k)] at hxI
  exact stepFun_eq hab hN ⟨hxI.1, lt_of_le_of_ne hxI.2 hx⟩

/-- Bölüntü noktası olmayan her x ∈ (a, b) için φ_N(x) → f₊(x). -/
lemma tendsto_stepFun (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) {x : ℝ}
    (hx : x ∈ Ioo a b) (hD : ∀ N i, x ≠ unif a b N i) :
    Tendsto (fun N => stepFun a b f N x) atTop (𝓝 (lowerEnv a b f x)) := by
  have hxI : x ∈ Icc a b := Ioo_subset_Icc_self hx
  have hba : 0 < b - a := by linarith
  -- N ≥ 1 için x'in hücresi
  have cell : ∀ N, 0 < N → ∃ i < N, x ∈ Ioo (unif a b N i) (unif a b N (i + 1)) ∧
      stepFun a b f N x = cellInf f (unif a b N) i := by
    intro N hN
    have hNr : (0 : ℝ) < N := by exact_mod_cast hN
    set y := (x - a) * N / (b - a) with hy
    have hy0 : 0 ≤ y := div_nonneg (mul_nonneg (by linarith [hx.1]) hNr.le) hba.le
    refine ⟨⌊y⌋₊, ?_, ⟨?_, ?_⟩, rfl⟩
    · have : y < N := by
        rw [hy, div_lt_iff₀ hba]; nlinarith [hx.2]
      exact_mod_cast (Nat.floor_le hy0).trans_lt this
    · rw [unif_lt_iff hab hN]
      refine lt_of_le_of_ne (Nat.floor_le hy0) fun h => hD N ⌊y⌋₊ ?_
      have hn := (unif_lt_iff hab hN ⌊y⌋₊ x).not.2 (by rw [← h]; exact lt_irrefl _)
      have hm := (lt_unif_iff hab hN ⌊y⌋₊ x).not.2 (by rw [← h]; exact lt_irrefl _)
      exact le_antisymm (not_lt.1 hn) (not_lt.1 hm)
    · rw [lt_unif_iff hab hN]; push_cast; exact Nat.lt_floor_add_one y
  refine tendsto_order.2 ⟨fun y hy => ?_, fun y hy => ?_⟩
  · obtain ⟨r, hr, y', hy', hbound⟩ := (lt_lowerEnv_iff hf0 hfM hxI).1 hy
    obtain ⟨N₀, hN₀⟩ := exists_nat_gt ((b - a) / r)
    refine eventually_atTop.2 ⟨N₀ + 1, fun N hN => ?_⟩
    have hN : 0 < N := by omega
    have hNr : (0 : ℝ) < N := by exact_mod_cast hN
    obtain ⟨i, hi, hxi, heq⟩ := cell N hN
    rw [heq]
    have hlen : (b - a) / N < r := by
      rw [div_lt_iff₀ hNr]
      have : (N₀ : ℝ) < N := by exact_mod_cast (show N₀ < N by omega)
      rw [div_lt_iff₀ hr] at hN₀
      nlinarith
    have hP := unif_isPartition hab hN
    refine lt_of_lt_of_le hy' (le_csInf ((nonempty_Icc.2 (unif_mono hab N i)).image f) ?_)
    rintro _ ⟨t, ht, rfl⟩
    apply hbound t (Icc_subset_Icc (hP.ge i hi.le) (hP.le (i + 1) hi) ht)
    have hw := unif_succ_sub (a := a) (b := b) N i hN
    rw [abs_lt]
    constructor <;> linarith [ht.1, ht.2, hxi.1, hxi.2]
  · refine eventually_atTop.2 ⟨1, fun N hN => ?_⟩
    obtain ⟨i, hi, hxi, heq⟩ := cell N hN
    rw [heq]
    have hP := unif_isPartition hab hN
    exact lt_of_le_of_lt (cellInf_le_lowerEnv hf0 hfM hxi
      (Icc_subset_Icc (hP.ge i hi.le) (hP.le (i + 1) hi))) hy

/-- Bölüntü noktaları sayılabilir ⇒ hemen her x bölüntü noktası değildir. -/
lemma ae_not_unif : ∀ᵐ x ∂(volume : Measure ℝ), ∀ N i, x ≠ unif a b N i := by
  have hc : (range fun p : ℕ × ℕ => unif a b p.1 p.2).Countable := countable_range _
  filter_upwards [hc.ae_notMem volume] with x hx N i hxe
  exact hx ⟨(N, i), hxe.symm⟩

lemma ae_tendsto (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) :
    ∀ᵐ x ∂(volume : Measure ℝ), x ∈ Ι a b →
      Tendsto (fun N => stepFun a b f N x) atTop (𝓝 (lowerEnv a b f x)) := by
  filter_upwards [ae_not_unif (a := a) (b := b), ae_ne b] with x hD hb hx
  rw [uIoc_of_le hab.le] at hx
  exact tendsto_stepFun hab hf0 hfM ⟨hx.1, lt_of_le_of_ne hx.2 hb⟩ hD

lemma intervalIntegrable_lowerEnv (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) :
    IntervalIntegrable (lowerEnv a b f) volume a b := by
  have hmeas : AEStronglyMeasurable (lowerEnv a b f) (volume.restrict (Ioc a b)) := by
    refine aestronglyMeasurable_of_tendsto_ae atTop
      (fun N => (measurable_stepFun (a := a) (b := b) (f := f) N).aestronglyMeasurable) ?_
    rw [ae_restrict_iff' measurableSet_Ioc]
    filter_upwards [ae_tendsto hab hf0 hfM] with x hx hxI
    exact hx (by rwa [uIoc_of_le hab.le])
  -- |f₊| ≤ M hemen her yerde (Ioc'de); sınır noktası dışında
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hab.le]
  refine Integrable.of_bound hmeas M ?_
  rw [ae_restrict_iff' measurableSet_Ioc]
  exact Eventually.of_forall fun x hx => by
    have hxI : x ∈ Icc a b := Ioc_subset_Icc_self hx
    rw [Real.norm_eq_abs, abs_of_nonneg (lowerEnv_nonneg hf0 hfM hxI)]
    exact lowerEnv_le hf0 hfM hxI

/-- ∫ φ_N → ∫ f₊ (baskın yakınsama, sınır M). -/
lemma tendsto_integral_stepFun (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) :
    Tendsto (fun N => ∫ x in a..b, stepFun a b f N x) atTop
      (𝓝 (∫ x in a..b, lowerEnv a b f x)) :=
  intervalIntegral.tendsto_integral_filter_of_dominated_convergence (fun _ => M)
    (Eventually.of_forall fun N => (measurable_stepFun N).aestronglyMeasurable)
    (Eventually.of_forall fun N => Eventually.of_forall fun x _ => by
      rw [Real.norm_eq_abs, abs_of_nonneg (stepFun_bounds hab hf0 hfM N x).1]
      exact (stepFun_bounds hab hf0 hfM N x).2)
    intervalIntegrable_const (ae_tendsto hab hf0 hfM)

/-- ∫_a^b f₊ = ∫̲ f. -/
theorem integral_lowerEnv_eq_lowerDarboux (hab : a < b) (hf0 : ∀ t, 0 ≤ f t)
    (hfM : ∀ t, f t ≤ M) : ∫ x in a..b, lowerEnv a b f x = lowerDarboux a b f := by
  have hint := intervalIntegrable_lowerEnv hab hf0 hfM
  have hne : {L | ∃ n P, IsPartition a b n P ∧ L = lowerSum f P n}.Nonempty :=
    ⟨_, 1, unif a b 1, unif_isPartition hab one_pos, rfl⟩
  have hbdd : BddAbove {L | ∃ n P, IsPartition a b n P ∧ L = lowerSum f P n} :=
    ⟨_, by rintro _ ⟨n, P, hP, rfl⟩; exact lowerSum_le_integral hf0 hfM hP hint⟩
  refine le_antisymm ?_ (csSup_le hne ?_)
  · refine le_of_tendsto (tendsto_integral_stepFun hab hf0 hfM)
      (eventually_atTop.2 ⟨1, fun N hN => ?_⟩)
    rw [integral_stepFun hab hf0 hfM hN]
    exact le_csSup hbdd ⟨N, unif a b N, unif_isPartition hab hN, rfl⟩
  · rintro _ ⟨n, P, hP, rfl⟩
    exact lowerSum_le_integral hf0 hfM hP hint

/-- **Lemma 3.** μ(Ω) = ∫_{(a,b)} f₊ = ∫̲ f (Lebesgue ölçüsü, ℝ × ℝ). -/
theorem lemma3 (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) :
    volume (omega a b f) = ENNReal.ofReal (∫ x in a..b, lowerEnv a b f x) ∧
      ∫ x in a..b, lowerEnv a b f x = lowerDarboux a b f := by
  refine ⟨?_, integral_lowerEnv_eq_lowerDarboux hab hf0 hfM⟩
  have hint := intervalIntegrable_lowerEnv hab hf0 hfM
  have hreg : omega a b f = regionBetween (fun _ => (0 : ℝ)) (lowerEnv a b f) (Ioo a b) := by
    rw [omega_eq hf0 hfM]
    ext p
    simp only [regionBetween, Set.mem_ofPred_eq, mem_Ioo]
    tauto
  have hIoo : IntegrableOn (lowerEnv a b f) (Ioo a b) volume :=
    ((intervalIntegrable_iff_integrableOn_Ioc_of_le hab.le).1 hint).mono_set Ioo_subset_Ioc_self
  rw [hreg, Measure.volume_eq_prod, volume_regionBetween_eq_integral integrableOn_zero hIoo
    measurableSet_Ioo fun x hx => lowerEnv_nonneg hf0 hfM (Ioo_subset_Icc_self hx)]
  simp only [sub_zero, Pi.sub_apply]
  rw [intervalIntegral.integral_of_le hab.le, integral_Ioc_eq_integral_Ioo]

/-- **Lemma 3 (Darboux biçimi).** μ(Ω) = ∫̲ f. -/
theorem volume_omega_eq_lowerDarboux (hab : a < b) (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) :
    volume (omega a b f) = ENNReal.ofReal (lowerDarboux a b f) := by
  obtain ⟨h1, h2⟩ := lemma3 hab hf0 hfM
  rw [h1, h2]

end EpsilonFlow
