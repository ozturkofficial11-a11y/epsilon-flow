/-
# Teorem B (Soru 3): A_∞^ε, ε azalırken küme anlamında büyür

0 < ε' ≤ ε ⇒ A_∞^ε ⊂ A_∞^{ε'} — herhangi bir (yarı) normlu reel vektör uzayında, herhangi
Ω, S için. Kanıt (`docs/acik_sorular.md` §4), δ = ε − ε':
(i)   p ∈ Ω₋ε, d(p, p') ≤ δ ⇒ p' ∈ Ω₋ε'                       (`closedBall_subset_eroded`)
(ii)  C₀^ε ⊂ C₀^{ε'}
(iii) bir ε-adımı q → p, iki uçtan s = min(δ, d/2) kırpılınca ε'-zincirine dönüşür
(iv)  x ∈ B(p, ε) ⇒ p'ten x'e doğru s kadar kaydırılmış merkezin ε'-diski x'i içerir.
-/
import EpsilonFlow.Flow

open Set Metric

namespace EpsilonFlow

variable {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E]
variable {Ω S : Set E}

/-- ε-zincirinin tek adımı (iki uç da Ω₋ε'de, uzaklık < ε). Simetriktir. -/
def step (Ω : Set E) (ε : ℝ) (p q : E) : Prop :=
  p ∈ eroded Ω ε ∧ q ∈ eroded Ω ε ∧ dist p q < ε

omit [NormedSpace ℝ E] in
lemma step_symm {ε : ℝ} {a b : E} (h : step Ω ε a b) : step Ω ε b a :=
  ⟨h.2.1, h.1, by rw [dist_comm]; exact h.2.2⟩

omit [NormedSpace ℝ E] in
/-- Adım ilişkisi simetrik olduğundan erişilebilirlik de simetriktir. -/
lemma reach_symm {ε : ℝ} {a b : E} (h : Relation.ReflTransGen (step Ω ε) a b) :
    Relation.ReflTransGen (step Ω ε) b a := by
  induction h with
  | refl => exact Relation.ReflTransGen.refl
  | tail _ hbc ih => exact Relation.ReflTransGen.head (step_symm hbc) ih

omit [NormedSpace ℝ E] in
/-- C_∞ adım ilişkisinin yansımalı-geçişli kapanışı altında kapalıdır. -/
lemma mem_chainInf_of_reach {ε : ℝ} {p q : E} (hp : p ∈ chainInf Ω S ε)
    (h : Relation.ReflTransGen (step Ω ε) p q) : q ∈ chainInf Ω S ε := by
  induction h with
  | refl => exact hp
  | tail _ hst ih =>
    obtain ⟨n, hn⟩ := mem_iUnion.1 ih
    exact mem_iUnion.2 ⟨n + 1, hst.2.1, _, hn, by rw [dist_comm]; exact hst.2.2⟩

/-- Doğru parçası tümüyle Ω₋ε içindeyse uçları ε-zinciriyle bağlıdır (N eşit adım). -/
lemma reach_of_segment {ε : ℝ} (hε : 0 < ε) {x y : E}
    (hseg : ∀ t ∈ Icc (0 : ℝ) 1, x + t • (y - x) ∈ eroded Ω ε) :
    Relation.ReflTransGen (step Ω ε) x y := by
  obtain ⟨N, hN⟩ := exists_nat_gt (‖y - x‖ / ε)
  have hNpos : (0 : ℝ) < N := lt_of_le_of_lt (div_nonneg (norm_nonneg _) hε.le) hN
  have hN' : ‖y - x‖ < N * ε := (div_lt_iff₀ hε).1 hN
  let w : ℕ → E := fun k => x + ((k : ℝ) / N) • (y - x)
  have hmem : ∀ k ≤ N, w k ∈ eroded Ω ε := fun k hk =>
    hseg _ ⟨div_nonneg (Nat.cast_nonneg k) hNpos.le,
      (div_le_one hNpos).2 (by exact_mod_cast hk)⟩
  have hdist : ∀ k, dist (w k) (w (k + 1)) < ε := by
    intro k
    have hsub : w k - w (k + 1) = (-(1 : ℝ) / N) • (y - x) := by
      simp only [w]
      push_cast
      rw [add_sub_add_left_eq_sub, ← sub_smul]
      congr 1
      field_simp
      ring
    rw [dist_eq_norm, hsub, norm_smul, Real.norm_eq_abs, abs_div, abs_neg, abs_one,
      abs_of_pos hNpos, div_mul_eq_mul_div, one_mul, div_lt_iff₀ hNpos]
    linarith
  have key : ∀ k ≤ N, Relation.ReflTransGen (step Ω ε) x (w k) := by
    intro k
    induction k with
    | zero =>
      intro _
      simp only [w, Nat.cast_zero, zero_div, zero_smul, add_zero]
      exact Relation.ReflTransGen.refl
    | succ k ih =>
      intro hk
      exact (ih (Nat.le_of_succ_le hk)).tail
        ⟨hmem k (Nat.le_of_succ_le hk), hmem (k + 1) hk, hdist k⟩
  have hwN : w N = y := by simp [w, hNpos.ne']
  simpa [hwN] using key N le_rfl

/-- x ∈ Ω₋ε ve d(y, x) ≤ ε − ε' ise x ile y bir ε'-zinciriyle bağlıdır. -/
lemma reach_within {ε ε' : ℝ} (hε' : 0 < ε') {x y : E} (hx : x ∈ eroded Ω ε)
    (hy : dist y x ≤ ε - ε') : Relation.ReflTransGen (step Ω ε') x y := by
  apply reach_of_segment hε'
  intro t ht
  apply closedBall_subset_eroded hx
  rw [mem_closedBall, dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs,
    abs_of_nonneg ht.1]
  rw [dist_eq_norm] at hy
  nlinarith [norm_nonneg (y - x), ht.2]

/-- (ii)+(iii): her C_n^ε noktası C_∞^{ε'} içindedir. -/
theorem chain_subset_chainInf {ε ε' : ℝ} (hε' : 0 < ε') (h : ε' ≤ ε) :
    ∀ n, chain Ω S ε n ⊆ chainInf Ω S ε' := by
  intro n
  induction n with
  | zero =>
    rintro p ⟨hS, he⟩
    exact mem_iUnion.2 ⟨0, hS, eroded_antitone h he⟩
  | succ n ih =>
    rintro p ⟨hpe, q, hq, hd⟩
    have hqe : q ∈ eroded Ω ε := chain_subset_eroded n hq
    have hqi : q ∈ chainInf Ω S ε' := ih hq
    apply mem_chainInf_of_reach hqi
    set d := dist p q with hd_def
    set δ := ε - ε' with hδ
    rcases eq_or_lt_of_le (dist_nonneg : 0 ≤ d) with hd0 | hdpos
    · -- d = 0: tek adım yeter
      refine Relation.ReflTransGen.single ⟨eroded_antitone h hqe, eroded_antitone h hpe, ?_⟩
      have hqp : dist q p = 0 := by rw [dist_comm]; exact hd0.symm
      show dist q p < ε'
      rw [hqp]
      exact hε'
    set s := min δ (d / 2) with hs
    have hs0 : 0 ≤ s := le_min (by linarith) (by linarith)
    have hsδ : s ≤ δ := min_le_left _ _
    have hsd : s ≤ d / 2 := min_le_right _ _
    set c := s / d with hc
    have hc0 : 0 ≤ c := div_nonneg hs0 hdpos.le
    have hc1 : 2 * c ≤ 1 := by
      rw [hc, mul_div_assoc', div_le_one hdpos]; linarith
    have hnorm : ‖p - q‖ = d := by rw [hd_def, dist_eq_norm]
    let u : E := q + c • (p - q)
    let v : E := p + c • (q - p)
    have hu : dist u q = s := by
      simp only [u]
      rw [dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs, abs_of_nonneg hc0,
        hnorm, hc, div_mul_cancel₀ _ hdpos.ne']
    have hv : dist v p = s := by
      simp only [v]
      rw [dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs, abs_of_nonneg hc0,
        norm_sub_rev, hnorm, hc, div_mul_cancel₀ _ hdpos.ne']
    have huv : dist u v = d - 2 * s := by
      have : u - v = (1 - 2 * c) • (q - p) := by simp only [u, v]; module
      rw [dist_eq_norm, this, norm_smul, Real.norm_eq_abs, abs_of_nonneg (by linarith),
        norm_sub_rev, hnorm, hc, sub_mul, one_mul, mul_assoc, div_mul_cancel₀ _ hdpos.ne']
    have hlt : d - 2 * s < ε' := by
      rcases le_total δ (d / 2) with h1 | h1
      · rw [hs, min_eq_left h1]; linarith
      · rw [hs, min_eq_right h1]; linarith
    have hue : u ∈ eroded Ω ε' := by
      apply closedBall_subset_eroded hqe
      rw [mem_closedBall, hu]
      exact hsδ
    have hve : v ∈ eroded Ω ε' := by
      apply closedBall_subset_eroded hpe
      rw [mem_closedBall, hv]
      exact hsδ
    have h1 : Relation.ReflTransGen (step Ω ε') q u := reach_within hε' hqe (by rw [hu]; exact hsδ)
    have h2 : Relation.ReflTransGen (step Ω ε') p v := reach_within hε' hpe (by rw [hv]; exact hsδ)
    exact (h1.tail ⟨hue, hve, by rw [huv]; exact hlt⟩).trans
      (reach_symm h2)

/-- **Teorem B.** 0 < ε' ≤ ε ⇒ A_∞^ε ⊂ A_∞^{ε'}. -/
theorem filled_antitone {ε ε' : ℝ} (hε' : 0 < ε') (h : ε' ≤ ε) :
    filled Ω S ε ⊆ filled Ω S ε' := by
  intro x hx
  obtain ⟨p, hp, hxp⟩ := mem_iUnion₂.1 hx
  obtain ⟨n, hn⟩ := mem_iUnion.1 hp
  have hpe : p ∈ eroded Ω ε := chain_subset_eroded n hn
  have hpi : p ∈ chainInf Ω S ε' := chain_subset_chainInf hε' h n hn
  set r := dist x p with hr
  rcases lt_or_ge r ε' with hrε | hrε
  · exact mem_iUnion₂.2 ⟨p, hpi, hrε⟩
  have hrpos : 0 < r := lt_of_lt_of_le hε' hrε
  set s := min (ε - ε') r with hs
  have hs0 : 0 ≤ s := le_min (by linarith) hrpos.le
  set c := s / r with hc
  have hc0 : 0 ≤ c := div_nonneg hs0 hrpos.le
  have hc1 : c ≤ 1 := (div_le_one hrpos).2 (min_le_right _ _)
  have hnorm : ‖x - p‖ = r := by rw [hr, dist_eq_norm]
  let p' : E := p + c • (x - p)
  have hp' : dist p' p = s := by
    simp only [p']
    rw [dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs, abs_of_nonneg hc0,
      hnorm, hc, div_mul_cancel₀ _ hrpos.ne']
  have hp'i : p' ∈ chainInf Ω S ε' :=
    mem_chainInf_of_reach hpi (reach_within hε' hpe (by rw [hp']; exact min_le_left _ _))
  have hxp' : dist x p' = r - s := by
    have : x - p' = (1 - c) • (x - p) := by simp only [p']; module
    rw [dist_eq_norm, this, norm_smul, Real.norm_eq_abs, abs_of_nonneg (by linarith), hnorm, hc,
      sub_mul, one_mul, div_mul_cancel₀ _ hrpos.ne']
  refine mem_iUnion₂.2 ⟨p', hp'i, ?_⟩
  rw [mem_ball, hxp']
  have hxε : r < ε := by rw [hr]; exact hxp
  rcases le_total (ε - ε') r with h1 | h1
  · rw [hs, min_eq_left h1]; linarith
  · rw [hs, min_eq_right h1]; linarith

end EpsilonFlow
