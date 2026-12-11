/-
# ε-akışı: Ω₋ε, C_n^ε, C_∞^ε, A_∞^ε

Tanımlar genel bir metrik uzayda verilir (uygulamada `EuclideanSpace ℝ (Fin 2)`); B(p, ε)
**açık** toptur (`Metric.ball`), zincir koşulu **kesin** eşitsizliktir (`dist p q < ε`).

Eksiksiz kanıtlananlar:
* `filled_subset`        : A_∞^ε ⊂ Ω
* `isOpen_filled`        : A_∞^ε açıktır
* `measurableSet_filled` : A_∞^ε Borel-ölçülebilirdir
* `chain_mono`           : C_n ⊂ C_{n+1}            (ε > 0)
* `eroded_antitone`, `closedBall_subset_eroded`  : Teorem B'nin (i) adımı
* `chain_subset_component` / `filled_disjoint_of_seedless` : normlu uzayda zincir hiçbir zaman
  çekirdeksiz bir Ω-bileşenine geçemez (makaledeki "Çekirdek koşulu gereklidir" paragrafı).
-/
module

public import Mathlib

@[expose] public section

open Set Metric MeasureTheory

namespace EpsilonFlow

section Metric

variable {X : Type*} [PseudoMetricSpace X]

/-- Güvenli merkezler (erozyon): Ω₋ε = {p : B(p, ε) ⊂ Ω}. -/
def eroded (Ω : Set X) (ε : ℝ) : Set X :=
  {p | ball p ε ⊆ Ω}

/-- C_0^ε = S ∩ Ω₋ε,  C_{n+1}^ε = {p ∈ Ω₋ε : ∃ q ∈ C_n^ε, ‖p − q‖ < ε}. -/
def chain (Ω S : Set X) (ε : ℝ) : ℕ → Set X
  | 0 => S ∩ eroded Ω ε
  | n + 1 => {p | p ∈ eroded Ω ε ∧ ∃ q ∈ chain Ω S ε n, dist p q < ε}

/-- C_∞^ε = ⋃ₙ C_n^ε. -/
def chainInf (Ω S : Set X) (ε : ℝ) : Set X :=
  ⋃ n, chain Ω S ε n

/-- A_∞^ε = ⋃_{p ∈ C_∞^ε} B(p, ε). -/
def filled (Ω S : Set X) (ε : ℝ) : Set X :=
  ⋃ p ∈ chainInf Ω S ε, ball p ε

variable {Ω S : Set X} {ε : ℝ}

lemma chain_subset_eroded : ∀ n, chain Ω S ε n ⊆ eroded Ω ε
  | 0 => inter_subset_right
  | _ + 1 => fun _ hp => hp.1

lemma chainInf_subset_eroded : chainInf Ω S ε ⊆ eroded Ω ε :=
  iUnion_subset chain_subset_eroded

/-- A_∞^ε ⊂ Ω. -/
theorem filled_subset : filled Ω S ε ⊆ Ω :=
  iUnion₂_subset fun _ hp => chainInf_subset_eroded hp

/-- A_∞^ε açıktır. -/
theorem isOpen_filled : IsOpen (filled Ω S ε) :=
  isOpen_biUnion fun _ _ => isOpen_ball

/-- A_∞^ε Borel-ölçülebilirdir. -/
theorem measurableSet_filled [MeasurableSpace X] [OpensMeasurableSpace X] :
    MeasurableSet (filled Ω S ε) :=
  isOpen_filled.measurableSet

/-- μ(A_∞^ε) ≤ μ(Ω): Teorem 4'ün kolay yarısı. -/
theorem measure_filled_le [MeasurableSpace X] (μ : Measure X) :
    μ (filled Ω S ε) ≤ μ Ω :=
  measure_mono filled_subset

/-- ε > 0 iken zincir büyür: C_n ⊂ C_{n+1}. -/
theorem chain_mono (hε : 0 < ε) (n : ℕ) : chain Ω S ε n ⊆ chain Ω S ε (n + 1) :=
  fun p hp => ⟨chain_subset_eroded n hp, p, hp, by simpa using hε⟩

/-- Erozyon ε'da azalır. -/
theorem eroded_antitone {ε' : ℝ} (h : ε' ≤ ε) : eroded Ω ε ⊆ eroded Ω ε' :=
  fun _ hp => (ball_subset_ball h).trans hp

/-- Teorem B'nin (i) adımı: p ∈ Ω₋ε ve d(p, p') ≤ ε − ε' ise p' ∈ Ω₋ε'. -/
theorem closedBall_subset_eroded {ε' : ℝ} {p : X} (hp : p ∈ eroded Ω ε) :
    closedBall p (ε - ε') ⊆ eroded Ω ε' := by
  intro p' hp' y hy
  apply hp
  rw [mem_ball] at hy ⊢
  rw [mem_closedBall] at hp'
  calc dist y p ≤ dist y p' + dist p' p := dist_triangle _ _ _
    _ < ε' + (ε - ε') := add_lt_add_of_lt_of_le hy hp'
    _ = ε := by ring

/-- Çekirdek kümesi büyüdükçe A büyür. -/
theorem filled_mono_seeds {S' : Set X} (h : S ⊆ S') : filled Ω S ε ⊆ filled Ω S' ε := by
  have hc : ∀ n, chain Ω S ε n ⊆ chain Ω S' ε n := by
    intro n
    induction n with
    | zero => exact inter_subset_inter_left _ h
    | succ n ih => exact fun p ⟨he, q, hq, hd⟩ => ⟨he, q, ih hq, hd⟩
  exact biUnion_subset_biUnion_left (iUnion_mono hc)

end Metric

section Normed

variable {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E]
variable {Ω S : Set E} {ε : ℝ}

/-- Her zincir noktası, bir çekirdeğin Ω-bağlantılı bileşenindedir.
(Yeni merkez önceki diskin içindedir ve disk konveks ⇒ bağlantılı ⇒ aynı bileşen.) -/
theorem chain_subset_component (hε : 0 < ε) :
    ∀ n, ∀ p ∈ chain Ω S ε n, ∃ s ∈ S, p ∈ connectedComponentIn Ω s := by
  intro n
  induction n with
  | zero =>
    rintro p ⟨hS, he⟩
    exact ⟨p, hS, mem_connectedComponentIn (he (mem_ball_self hε))⟩
  | succ n ih =>
    rintro p ⟨_, q, hq, hd⟩
    obtain ⟨s, hs, hqs⟩ := ih q hq
    have hqe : ball q ε ⊆ Ω := chain_subset_eroded n hq
    have hsub : ball q ε ⊆ connectedComponentIn Ω q :=
      (convex_ball q ε).isPreconnected.subset_connectedComponentIn (mem_ball_self hε) hqe
    have hp : p ∈ ball q ε := by rwa [mem_ball]
    refine ⟨s, hs, ?_⟩
    rw [connectedComponentIn_eq hqs]
    exact hsub hp

/-- A_∞^ε, çekirdeklerin Ω-bileşenlerinin birleşimindedir. -/
theorem filled_subset_components (hε : 0 < ε) :
    filled Ω S ε ⊆ ⋃ s ∈ S, connectedComponentIn Ω s := by
  intro x hx
  obtain ⟨p, hp, hxp⟩ := mem_iUnion₂.1 hx
  obtain ⟨n, hn⟩ := mem_iUnion.1 hp
  obtain ⟨s, hs, hps⟩ := chain_subset_component hε n p hn
  have hpe : ball p ε ⊆ Ω := chain_subset_eroded n hn
  have hsub : ball p ε ⊆ connectedComponentIn Ω p :=
    (convex_ball p ε).isPreconnected.subset_connectedComponentIn (mem_ball_self hε) hpe
  refine mem_iUnion₂.2 ⟨s, hs, ?_⟩
  rw [connectedComponentIn_eq hps]
  exact hsub hxp

/-- **Çekirdeksiz bileşene hiçbir ε için ulaşılamaz.** -/
theorem filled_disjoint_of_seedless (hε : 0 < ε) {x : E}
    (hfree : ∀ s ∈ S, s ∉ connectedComponentIn Ω x) :
    Disjoint (filled Ω S ε) (connectedComponentIn Ω x) := by
  rw [Set.disjoint_left]
  intro y hy hyx
  obtain ⟨s, hs, hys⟩ := mem_iUnion₂.1 (filled_subset_components hε hy)
  apply hfree s hs
  rw [connectedComponentIn_eq hyx, ← connectedComponentIn_eq hys]
  exact mem_connectedComponentIn (connectedComponentIn_nonempty_iff.1 ⟨y, hys⟩)

end Normed

end EpsilonFlow
