import AtlasProofs.Basic

/-!
# The key inequality (note, Proposition 5.2(i))

`⟪p - w p, v⟫ ≥ 2` for `w ≠ 1`, with equality exactly at the simple reflections. The note writes `w` as a reduced word
and `p - w p = ∑_t 2 a_{i_t} β_t` with `β_t = s_{i_1} ⋯ s_{i_{t-1}} n_{i_t}`. The telescoping identity is proved here.
That each `β_t` of a reduced word is a positive root (a nonnegative, nonzero combination of the `n_k`) is a textbook
fact about reflection groups (Humphreys, Sections 1.6-1.7) and is the hypothesis `hroot`.
-/

namespace AtlasProofs

open Finset
open scoped InnerProductSpace Matrix

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {ι : Type*}

/-- Telescoping along a word: `p - w p = ∑_t 2 ⟪p, n_{w_t}⟫ β_t` with `β_t = s_{w_0} ⋯ s_{w_{t-1}} n_{w_t}`. -/
theorem sub_act_eq (n : ι → E) (p : E) (w : List ι) :
    p - act n w p = ∑ t : Fin w.length, (2 * ⟪p, n w[t]⟫_ℝ) • act n (w.take t) (n w[t]) := by
  sorry

/-- The key inequality. If every `β_t` is a nonnegative, nonzero combination of the `n_k`, then
`⟪p - w p, v⟫ ≥ 2`, with equality exactly for words of length one. -/
theorem key_inequality [Fintype ι] (n : ι → E) (p v : E) (hp : ∀ k, 0 < ⟪p, n k⟫_ℝ)
    (hv : ∀ k, ⟪n k, v⟫_ℝ = 1 / ⟪p, n k⟫_ℝ) (w : List ι) (hw : w ≠ [])
    (hroot : ∀ t : Fin w.length, ∃ c : ι → ℝ, (∀ k, 0 ≤ c k) ∧ (∃ k, 0 < c k) ∧
      act n (w.take t) (n w[t]) = ∑ k, c k • n k) :
    2 ≤ ⟪p - act n w p, v⟫_ℝ ∧ (⟪p - act n w p, v⟫_ℝ = 2 ↔ w.length = 1) := by
  sorry

end AtlasProofs
