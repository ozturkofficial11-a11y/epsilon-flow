/-
# Aksiyom denetimi

`lake build` çıktısında her teoremin dayandığı aksiyomlar yazdırılır. Listede yalnızca
`propext`, `Classical.choice` ve `Quot.sound` bulunması, kanıtın hiçbir boşluk (yer tutucu
aksiyom) içermediğini gösterir.
-/
import EpsilonFlow.Region
import EpsilonFlow.Flow
import EpsilonFlow.Monotone
import EpsilonFlow.Theorems
import EpsilonFlow.Darboux

#print axioms EpsilonFlow.omega_eq                      -- Lemma 2
#print axioms EpsilonFlow.lemma3                        -- Lemma 3: μ(Ω) = ∫ f₊ = ∫̲ f
#print axioms EpsilonFlow.volume_omega_eq_lowerDarboux  -- Lemma 3 (Darboux biçimi)
#print axioms EpsilonFlow.filled_subset                 -- A ⊂ Ω
#print axioms EpsilonFlow.isOpen_filled                 -- A açık
#print axioms EpsilonFlow.measurableSet_filled          -- A ölçülebilir
#print axioms EpsilonFlow.filled_disjoint_of_seedless   -- çekirdeksiz bileşen
#print axioms EpsilonFlow.filled_antitone               -- Teorem B (Soru 3)
#print axioms EpsilonFlow.theorem4                      -- Teorem 4
#print axioms EpsilonFlow.theorem4_plane                -- Teorem 4 (düzlem, Lebesgue)
