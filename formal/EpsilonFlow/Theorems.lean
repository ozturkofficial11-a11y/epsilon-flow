/-
# Teorem 4: lim_{ε→0⁺} μ(A_∞^ε) = μ(Ω)

Sonlu boyutlu reel normlu uzayda, açık Ω, Ω'nın her bağlantılı bileşeniyle kesişen S ve
**regüler** herhangi bir ölçü μ (ör. Lebesgue ölçüsü) için. Makaledeki kanıttan farkı:
sayılabilir bileşen ayrıştırması yerine doğrudan iç regülerlik kullanılır, bu nedenle μ(Ω) < ∞
varsayımı da gerekmez.

Kanıt adımları:
1. `reach_of_path`          — yol Ω₋ε içinde kalıyorsa uçları ε-zinciriyle bağlıdır
                              (yol düzgün süreklidir; [0, 1]'in eşit bölüntüsü).
2. `compact_subset_chainInf` — K ⊂ Ω kompaktsa yeterince küçük ε için K ⊂ C_∞^ε
                              (sonlu top örtüsü + merkezleri tohumlara bağlayan yollar + kalınlaştırma).
3. `theorem4`               — iç regülerlik: a < μ(Ω) ⇒ a < μ(K) ≤ μ(A^ε); üstten μ(A^ε) ≤ μ(Ω).
-/
import EpsilonFlow.Monotone

open Set Metric MeasureTheory Filter Topology

namespace EpsilonFlow

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {Ω S : Set E}

omit [NormedSpace ℝ E] in
/-- Yol Ω₋ε içinde kalıyorsa uçları ε-zinciriyle bağlıdır. -/
theorem reach_of_path {ε : ℝ} (hε : 0 < ε) {x y : E} (γ : Path x y)
    (hγ : ∀ t, γ t ∈ eroded Ω ε) : Relation.ReflTransGen (step Ω ε) x y := by
  obtain ⟨δ, hδ, hδγ⟩ :=
    Metric.uniformContinuous_iff.1 (CompactSpace.uniformContinuous_of_continuous γ.continuous)
      ε hε
  obtain ⟨N, hN⟩ := exists_nat_gt (1 / δ)
  have hNpos : (0 : ℝ) < N := lt_trans (by positivity) hN
  have hstep : (1 : ℝ) / N < δ := by
    rw [div_lt_iff₀ hNpos]
    rw [div_lt_iff₀ hδ] at hN
    linarith
  let t : ℕ → unitInterval := fun k =>
    ⟨min ((k : ℝ) / N) 1, le_min (by positivity) zero_le_one, min_le_right _ _⟩
  have key : ∀ k ≤ N, Relation.ReflTransGen (step Ω ε) x (γ (t k)) := by
    intro k
    induction k with
    | zero =>
      intro _
      have : t 0 = 0 := by ext; simp [t]
      rw [this, γ.source]
    | succ k ih =>
      intro hk
      refine (ih (Nat.le_of_succ_le hk)).tail ⟨hγ _, hγ _, ?_⟩
      apply hδγ
      have hk1 : ((k : ℝ) + 1) / N ≤ 1 := (div_le_one hNpos).2 (by exact_mod_cast hk)
      have hk0 : (k : ℝ) / N ≤ 1 := le_trans (by gcongr; linarith) hk1
      rw [Subtype.dist_eq]
      simp only [t, Nat.cast_succ, min_eq_left hk0, min_eq_left hk1, Real.dist_eq]
      rw [show (k : ℝ) / N - (k + 1) / N = -(1 / N) by field_simp; ring, abs_neg,
        abs_of_pos (by positivity)]
      exact hstep
  have hN1 : t N = 1 := by ext; simp [t, hNpos.ne']
  simpa [hN1, γ.target] using key N le_rfl

variable [FiniteDimensional ℝ E]

/-- K ⊂ Ω kompakt ve her bileşen bir tohum içeriyorsa, yeterince küçük ε için K ⊂ C_∞^ε. -/
theorem compact_subset_chainInf (hΩ : IsOpen Ω)
    (hseed : ∀ x ∈ Ω, (connectedComponentIn Ω x ∩ S).Nonempty) {K : Set E} (hK : IsCompact K)
    (hKΩ : K ⊆ Ω) : ∃ ε₀ > 0, ∀ ε, 0 < ε → ε < ε₀ → K ⊆ chainInf Ω S ε := by
  -- her x ∈ K için Ω içinde bir top
  have hr : ∀ x : K, ∃ r > 0, ball (x : E) r ⊆ Ω := fun x => Metric.isOpen_iff.1 hΩ x (hKΩ x.2)
  choose r hrpos hrΩ using hr
  -- sonlu alt örtü
  obtain ⟨t, ht⟩ := hK.elim_finite_subcover (fun x : K => ball (x : E) (r x / 2))
    (fun _ => isOpen_ball) (fun x hx => mem_iUnion.2 ⟨⟨x, hx⟩, mem_ball_self (half_pos (hrpos _))⟩)
  -- her merkez için bileşenindeki bir tohum ve tohumdan merkeze Ω içinde bir yol
  have hpath : ∀ x : K, ∃ s ∈ S, ∃ γ : Path s (x : E), ∀ τ, γ τ ∈ Ω := by
    intro x
    obtain ⟨s, hsC, hsS⟩ := hseed x (hKΩ x.2)
    have hC : IsPathConnected (connectedComponentIn Ω (x : E)) :=
      (hΩ.connectedComponentIn.isConnected_iff_isPathConnected).1
        (isConnected_connectedComponentIn_iff.2 (hKΩ x.2))
    have hj := hC.joinedIn s hsC x (mem_connectedComponentIn (hKΩ x.2))
    exact ⟨s, hsS, hj.somePath, fun τ => connectedComponentIn_subset _ _ (hj.somePath_mem τ)⟩
  choose s hsS γ hγΩ using hpath
  -- L = ⋃ (kapalı top ∪ yol izi): kompakt ve Ω içinde
  let L : Set E := ⋃ i ∈ t, (closedBall (i : E) (r i / 2) ∪ range (γ i))
  have hLc : IsCompact L := t.isCompact_biUnion fun i _ =>
    (isCompact_closedBall _ _).union (isCompact_range (γ i).continuous)
  have hLΩ : L ⊆ Ω := by
    intro y hy
    obtain ⟨i, _, hy⟩ := mem_iUnion₂.1 hy
    rcases hy with hy | ⟨τ, rfl⟩
    · exact hrΩ i (closedBall_subset_ball (half_lt_self (hrpos i)) hy)
    · exact hγΩ i τ
  obtain ⟨δ, hδ, hthick⟩ := hLc.exists_thickening_subset_open hΩ hLΩ
  refine ⟨δ, hδ, fun ε hε hεδ x hx => ?_⟩
  -- L ⊂ Ω₋ε
  have hLe : ∀ y ∈ L, y ∈ eroded Ω ε := fun y hy z hz =>
    hthick (mem_thickening_iff.2 ⟨y, hy, lt_trans (mem_ball.1 hz) hεδ⟩)
  have memL : ∀ i ∈ t, ∀ y ∈ closedBall (i : E) (r i / 2), y ∈ L := fun i hi y hy =>
    mem_iUnion₂.2 ⟨i, hi, Or.inl hy⟩
  obtain ⟨i, hi, hxi⟩ := mem_iUnion₂.1 (ht hx)
  -- tohum C₀'da, yol boyunca merkez C_∞'da, doğru parçasıyla x C_∞'da
  have hs0 : s i ∈ chainInf Ω S ε := by
    have hsL : s i ∈ L := mem_iUnion₂.2 ⟨i, hi, Or.inr ⟨0, (γ i).source⟩⟩
    exact mem_iUnion.2 ⟨0, hsS i, hLe _ hsL⟩
  have hci : (i : E) ∈ chainInf Ω S ε := by
    refine mem_chainInf_of_reach hs0 (reach_of_path hε (γ i) fun τ => hLe _ ?_)
    exact mem_iUnion₂.2 ⟨i, hi, Or.inr ⟨τ, rfl⟩⟩
  refine mem_chainInf_of_reach hci (reach_of_segment hε fun τ hτ => hLe _ (memL i hi _ ?_))
  rw [mem_closedBall, dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs,
    abs_of_nonneg hτ.1]
  have hxi' : ‖x - (i : E)‖ ≤ r i / 2 := by
    rw [← dist_eq_norm]; exact (mem_ball.1 hxi).le
  nlinarith [norm_nonneg (x - (i : E)), hτ.2]

omit [NormedSpace ℝ E] [FiniteDimensional ℝ E] in
/-- C_∞^ε ⊂ A_∞^ε (ε > 0). -/
lemma chainInf_subset_filled {ε : ℝ} (hε : 0 < ε) : chainInf Ω S ε ⊆ filled Ω S ε :=
  fun p hp => mem_iUnion₂.2 ⟨p, hp, mem_ball_self hε⟩

/-- **Teorem 4.** Ω açık, S Ω'nın her bağlantılı bileşeniyle kesişiyor, μ regüler ⇒
lim_{ε→0⁺} μ(A_∞^ε) = μ(Ω). -/
theorem theorem4 [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.Regular]
    (hΩ : IsOpen Ω) (hseed : ∀ x ∈ Ω, (connectedComponentIn Ω x ∩ S).Nonempty) :
    Tendsto (fun ε => μ (filled Ω S ε)) (𝓝[>] 0) (𝓝 (μ Ω)) := by
  refine tendsto_order.2 ⟨fun a ha => ?_, fun a ha => ?_⟩
  · obtain ⟨K, hKΩ, hK, haK⟩ := hΩ.exists_lt_isCompact ha
    obtain ⟨ε₀, hε₀, hsub⟩ := compact_subset_chainInf hΩ hseed hK hKΩ
    filter_upwards [Ioo_mem_nhdsGT hε₀] with ε hε
    exact lt_of_lt_of_le haK
      (measure_mono ((hsub ε hε.1 hε.2).trans (chainInf_subset_filled hε.1)))
  · exact Eventually.of_forall fun ε => lt_of_le_of_lt (measure_filled_le μ) ha

/-- Düzlemde (Lebesgue ölçüsü). -/
theorem theorem4_plane {Ω S : Set (EuclideanSpace ℝ (Fin 2))} (hΩ : IsOpen Ω)
    (hseed : ∀ x ∈ Ω, (connectedComponentIn Ω x ∩ S).Nonempty) :
    Tendsto (fun ε => volume (filled Ω S ε)) (𝓝[>] 0) (𝓝 (volume Ω)) :=
  theorem4 volume hΩ hseed

end EpsilonFlow
