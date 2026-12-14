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

/-- `refl n` as a linear map. -/
def reflL (n : E) : E →ₗ[ℝ] E where
  toFun := refl n
  map_add' x y := by
    simp only [refl, inner_add_left, mul_add, add_smul]
    abel
  map_smul' c x := by
    simp only [refl, real_inner_smul_left, smul_sub, smul_smul, RingHom.id_apply]
    ring_nf

/-- Telescoping along a word: `p - w p = ∑_t 2 ⟪p, n_{w_t}⟫ β_t` with `β_t = s_{w_0} ⋯ s_{w_{t-1}} n_{w_t}`. -/
theorem sub_act_eq (n : ι → E) (p : E) (w : List ι) :
    p - act n w p = ∑ t : Fin w.length, (2 * ⟪p, n w[t]⟫_ℝ) • act n (w.take t) (n w[t]) := by
  induction w with
  | nil => simp [act]
  | cons i w ih =>
    show p - refl (n i) (act n w p) = ∑ t : Fin (w.length + 1), _
    rw [Fin.sum_univ_succ]
    simp only [Fin.val_zero, List.take_zero, Fin.val_succ, List.take_succ_cons, act]
    have h1 : p - refl (n i) (act n w p) = (p - refl (n i) p) + reflL (n i) (p - act n w p) := by
      rw [map_sub]
      simp only [reflL, LinearMap.coe_mk, AddHom.coe_mk]
      abel
    rw [h1, ih, map_sum]
    congr 1
    · simp [refl]
    · refine Finset.sum_congr rfl fun t _ => ?_
      rw [map_smul]
      rfl

/-- The key inequality. If every `β_t` is a nonnegative, nonzero combination of the `n_k`, then
`⟪p - w p, v⟫ ≥ 2`, with equality exactly for words of length one. -/
theorem key_inequality [Fintype ι] (n : ι → E) (p v : E) (hp : ∀ k, 0 < ⟪p, n k⟫_ℝ)
    (hv : ∀ k, ⟪n k, v⟫_ℝ = 1 / ⟪p, n k⟫_ℝ) (w : List ι) (hw : w ≠ [])
    (hroot : ∀ t : Fin w.length, ∃ c : ι → ℝ, (∀ k, 0 ≤ c k) ∧ (∃ k, 0 < c k) ∧
      act n (w.take t) (n w[t]) = ∑ k, c k • n k) :
    2 ≤ ⟪p - act n w p, v⟫_ℝ ∧ (⟪p - act n w p, v⟫_ℝ = 2 ↔ w.length = 1) := by
  classical
  set f : Fin w.length → ℝ :=
    fun t => (2 * ⟪p, n w[t]⟫_ℝ) * ⟪act n (w.take t) (n w[t]), v⟫_ℝ with hf
  have hsum : ⟪p - act n w p, v⟫_ℝ = ∑ t, f t := by
    rw [sub_act_eq, sum_inner]
    refine Finset.sum_congr rfl fun t _ => ?_
    rw [real_inner_smul_left]
  have hpos : ∀ t, 0 < f t := by
    intro t
    obtain ⟨c, hc0, ⟨k0, hk0⟩, hβ⟩ := hroot t
    have hin : 0 < ⟪act n (w.take t) (n w[t]), v⟫_ℝ := by
      rw [hβ, sum_inner]
      simp only [real_inner_smul_left, hv]
      apply Finset.sum_pos' (fun k _ => mul_nonneg (hc0 k) (by have := hp k; positivity))
      exact ⟨k0, Finset.mem_univ _, mul_pos hk0 (by have := hp k0; positivity)⟩
    have := hp w[t]
    positivity
  have hlen : 0 < w.length := List.length_pos_iff.mpr hw
  let t0 : Fin w.length := ⟨0, hlen⟩
  have hf0 : f t0 = 2 := by
    simp only [hf, t0, List.take_zero, act]
    rw [hv]
    have h0 := (hp (w[(⟨0, hlen⟩ : Fin w.length)])).ne'
    field_simp
  have hsplit : ∑ t, f t = f t0 + ∑ t ∈ univ.erase t0, f t :=
    (Finset.add_sum_erase _ _ (Finset.mem_univ t0)).symm
  have hrest : 0 ≤ ∑ t ∈ univ.erase t0, f t := Finset.sum_nonneg fun t _ => (hpos t).le
  rw [hsum, hsplit, hf0]
  refine ⟨by linarith, ⟨fun h => ?_, fun h => ?_⟩⟩
  · by_contra hne
    have hne' : (univ.erase t0).Nonempty := by
      rw [← Finset.card_pos, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ,
        Fintype.card_fin]
      omega
    have := Finset.sum_pos (fun t _ => hpos t) hne'
    linarith
  · have : univ.erase t0 = ∅ := by
      rw [← Finset.card_eq_zero, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ,
        Fintype.card_fin, h]
    rw [this, Finset.sum_empty, add_zero]

end AtlasProofs
