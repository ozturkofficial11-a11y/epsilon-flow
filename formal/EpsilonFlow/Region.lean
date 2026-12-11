/-
# Bölge, alt zarf ve Lemma 2

f : ℝ → ℝ, [a, b] üzerinde sınırlı ve negatif olmayan. Bu dosyada (ℝ × ℝ çarpım topolojisinde)

* `graphRegion a b f` = G_f = {(x, y) : a ≤ x ≤ b, 0 ≤ y ≤ f x},
* `omega a b f`       = Ω = int G_f,
* `lowerEnv a b f x`  = f₊(x) = sup_{r>0} inf {f t : t ∈ [a, b], |t − x| < r}

tanımlanır ve **Lemma 2** (Ω = {a < x < b, 0 < y < f₊(x)}) eksiksiz kanıtlanır.
-/
module

public import Mathlib

@[expose] public section

open Set Metric

namespace EpsilonFlow

variable (a b : ℝ) (f : ℝ → ℝ)

/-- G_f -/
def graphRegion : Set (ℝ × ℝ) :=
  {p | a ≤ p.1 ∧ p.1 ≤ b ∧ 0 ≤ p.2 ∧ p.2 ≤ f p.1}

/-- Ω = int G_f -/
def omega : Set (ℝ × ℝ) :=
  interior (graphRegion a b f)

/-- x'in r-komşuluğundaki [a, b] noktaları (alt tip). -/
def nbhdPts (x r : ℝ) : Type :=
  {t : ℝ // t ∈ Icc a b ∧ |t - x| < r}

/-- Alt zarf (alttan yarı sürekli düzenleme) f₊. -/
noncomputable def lowerEnv (x : ℝ) : ℝ :=
  ⨆ r : Ioi (0 : ℝ), ⨅ t : nbhdPts a b x r, f t.1

variable {a b f}

/-- [a, b] içindeki x, kendi her r-komşuluğundadır. -/
lemma nbhdPts_nonempty {x : ℝ} (hx : x ∈ Icc a b) (r : Ioi (0 : ℝ)) :
    Nonempty (nbhdPts a b x r) :=
  ⟨⟨x, hx, by rw [sub_self, abs_zero]; exact r.2⟩⟩

/-- f₊ için temel eşdeğerlik: y < f₊(x) ⇔ bir komşulukta f, y'nin kesin üstündeki bir y'
ile alttan sınırlı. (f ≥ 0 ve f ≤ M varsayımları koşullu tam kafes lemmaları için.) -/
lemma lt_lowerEnv_iff {M : ℝ} (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) {x y : ℝ}
    (hx : x ∈ Icc a b) :
    y < lowerEnv a b f x ↔
      ∃ r > 0, ∃ y' > y, ∀ t ∈ Icc a b, |t - x| < r → y' ≤ f t := by
  have hbddBelow : ∀ r : Ioi (0 : ℝ), BddBelow (range fun t : nbhdPts a b x r => f t.1) :=
    fun r => ⟨0, by rintro _ ⟨t, rfl⟩; exact hf0 _⟩
  have hbddAbove : BddAbove (range fun r : Ioi (0 : ℝ) => ⨅ t : nbhdPts a b x r, f t.1) := by
    refine ⟨M, ?_⟩
    rintro _ ⟨r, rfl⟩
    have := nbhdPts_nonempty hx r
    exact (ciInf_le (hbddBelow r) ⟨x, hx, by rw [sub_self, abs_zero]; exact r.2⟩).trans (hfM x)
  constructor
  · intro h
    obtain ⟨r, hr⟩ := (lt_ciSup_iff hbddAbove).1 h
    refine ⟨r.1, r.2, _, hr, fun t ht htx => ?_⟩
    exact ciInf_le (hbddBelow r) ⟨t, ht, htx⟩
  · rintro ⟨r, hr, y', hy', hbound⟩
    let r' : Ioi (0 : ℝ) := ⟨r, hr⟩
    have := nbhdPts_nonempty hx r'
    have hle : y' ≤ ⨅ t : nbhdPts a b x r', f t.1 :=
      le_ciInf fun t => hbound t.1 t.2.1 t.2.2
    exact lt_of_lt_of_le hy' (hle.trans (le_ciSup hbddAbove r'))

/-- **Lemma 2.** Ω = {(x, y) : a < x < b, 0 < y < f₊(x)}. -/
theorem omega_eq {M : ℝ} (hf0 : ∀ t, 0 ≤ f t) (hfM : ∀ t, f t ≤ M) :
    omega a b f = {p | a < p.1 ∧ p.1 < b ∧ 0 < p.2 ∧ p.2 < lowerEnv a b f p.1} := by
  ext p
  simp only [omega, Set.mem_ofPred_eq]
  constructor
  · intro hp
    obtain ⟨δ, hδ, hball⟩ := Metric.mem_nhds_iff.1 (mem_interior_iff_mem_nhds.1 hp)
    rw [← ball_prod_same] at hball
    have mem : ∀ u v : ℝ, |u - p.1| < δ → |v - p.2| < δ → (u, v) ∈ graphRegion a b f := by
      intro u v hu hv
      apply hball
      exact ⟨by simpa [Real.dist_eq] using hu, by simpa [Real.dist_eq] using hv⟩
    have hδ2 : |δ / 2| < δ := by rw [abs_of_pos (half_pos hδ)]; linarith
    have hδ2' : |-(δ / 2)| < δ := by rwa [abs_neg]
    have h0 : |(0 : ℝ)| < δ := by simpa using hδ
    have hl := mem (p.1 - δ / 2) p.2 (by simpa using hδ2') (by simpa using h0)
    have hr := mem (p.1 + δ / 2) p.2 (by simpa using hδ2) (by simpa using h0)
    have hd := mem p.1 (p.2 - δ / 2) (by simpa using h0) (by simpa using hδ2')
    have hx : p.1 ∈ Icc a b := ⟨(mem p.1 p.2 (by simpa using h0) (by simpa using h0)).1,
      (mem p.1 p.2 (by simpa using h0) (by simpa using h0)).2.1⟩
    refine ⟨by linarith [hl.1], by linarith [hr.2.1], by linarith [hd.2.2.1], ?_⟩
    refine (lt_lowerEnv_iff hf0 hfM hx).2 ⟨δ, hδ, p.2 + δ / 2, by linarith, ?_⟩
    intro t _ htx
    exact (mem t (p.2 + δ / 2) htx (by simpa using hδ2)).2.2.2
  · rintro ⟨ha, hb, h0, hlt⟩
    have hx : p.1 ∈ Icc a b := ⟨ha.le, hb.le⟩
    obtain ⟨r, hr, y', hy', hbound⟩ := (lt_lowerEnv_iff hf0 hfM hx).1 hlt
    let U : Set (ℝ × ℝ) := (Ioo a b ∩ ball p.1 r) ×ˢ Ioo 0 y'
    have hU : IsOpen U := (isOpen_Ioo.inter isOpen_ball).prod isOpen_Ioo
    have hpU : p ∈ U := ⟨⟨⟨ha, hb⟩, mem_ball_self hr⟩, ⟨h0, hy'⟩⟩
    have hUG : U ⊆ graphRegion a b f := by
      rintro q ⟨⟨⟨hqa, hqb⟩, hqr⟩, ⟨hq0, hqy⟩⟩
      refine ⟨hqa.le, hqb.le, hq0.le, hqy.le.trans ?_⟩
      exact hbound q.1 ⟨hqa.le, hqb.le⟩ (by simpa [Real.dist_eq] using hqr)
    exact interior_maximal hUG hU hpU

end EpsilonFlow
