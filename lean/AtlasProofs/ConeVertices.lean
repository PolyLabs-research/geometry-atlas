import AtlasProofs.Basic

/-!
# The tangent cone of a generic rotation orbit (note, Proposition 5.2(ii))

Setting: unit normals `n_k`, dual weights `ω_k` (`⟪n_j, ω_k⟫ = δ_jk`), distances `a_k = ⟪p, n_k⟫ > 0`, and `v` with
`⟪n_k, v⟫ = 1 / a_k`. The note's cone is `K_p = {x : ⟪x, ω_k⟫ ≤ 0, ⟪x, s_m v⟫ ≤ 0}`. In the coordinates `x = ∑ z_k n_k`,
`u = -z`, its section `∑ u_k / a_k = 2` is `P_p = {u ≥ 0 : ∑ u_k / a_k = 2, C u ≤ a}`, with `C` the Gram matrix of the
`n_k` (unit diagonal, entries `≤ 0` off it). The note's claim: every vertex of `P_p` has support `{i, j}`, with
`(C u)_i = a_i` or `(C u)_j = a_j`.
-/

namespace AtlasProofs

open Finset
open scoped InnerProductSpace Matrix

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The section `P_p = {u ≥ 0 : ∑ u_k / a_k = 2, C u ≤ a}` of the tangent cone. -/
def coneSection (C : Matrix ι ι ℝ) (a : ι → ℝ) : Set (ι → ℝ) :=
  {u | (∀ k, 0 ≤ u k) ∧ ∑ k, u k / a k = 2 ∧ ∀ m, (C *ᵥ u) m ≤ a m}

/-- The change of coordinates. With `x = ∑ z_j n_j` and `u = -z`, `x ∈ K_p` exactly when `u ≥ 0` and
`(C u)_m ≤ (a_m / 2) ∑ u_k / a_k` for all `m`, where `C_ij = ⟪n_i, n_j⟫`. -/
theorem cone_coordinates {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (n ω : ι → E) (a : ι → ℝ) (ha : ∀ k, 0 < a k) (v : E)
    (hv : ∀ k, ⟪n k, v⟫_ℝ = 1 / a k) (hdual : ∀ j k, ⟪n j, ω k⟫_ℝ = if j = k then 1 else 0)
    (z : ι → ℝ) :
    ((∀ k, ⟪∑ j, z j • n j, ω k⟫_ℝ ≤ 0) ∧ ∀ m, ⟪∑ j, z j • n j, refl (n m) v⟫_ℝ ≤ 0) ↔
      ((∀ k, 0 ≤ -z k) ∧
        ∀ m, (Matrix.of (fun i j => ⟪n i, n j⟫_ℝ) *ᵥ (-z)) m ≤ a m / 2 * ∑ k, -z k / a k) := by
  sorry

/-- No point of the section has fewer than two nonzero coordinates. -/
theorem two_le_card_supp (C : Matrix ι ι ℝ) (a : ι → ℝ) (ha : ∀ k, 0 < a k)
    (hdiag : ∀ i, C i i = 1) {u : ι → ℝ} (hu : u ∈ coneSection C a) :
    2 ≤ (supp u).card := by
  sorry

/-- The vertices. Every extreme point of the section has exactly two nonzero coordinates `i ≠ j`, and
`(C u)_i = a_i` or `(C u)_j = a_j`. -/
theorem extreme_point_support (C : Matrix ι ι ℝ) (a : ι → ℝ) (ha : ∀ k, 0 < a k)
    (hdiag : ∀ i, C i i = 1) (hoff : ∀ i j, i ≠ j → C i j ≤ 0) {u : ι → ℝ}
    (hu : u ∈ (coneSection C a).extremePoints ℝ) :
    ∃ i j, i ≠ j ∧ supp u = {i, j} ∧ ((C *ᵥ u) i = a i ∨ (C *ᵥ u) j = a j) := by
  sorry

/-- Control: the sign condition `C i j ≤ 0` cannot be dropped. With every off-diagonal entry `1/4` and `a = 1`,
`u = (2/3, 2/3, 2/3)` is an extreme point of the section with three nonzero coordinates. -/
theorem control_sign_needed :
    (fun _ => (2 : ℝ) / 3) ∈
        (coneSection (fun i j : Fin 3 => if i = j then (1 : ℝ) else 1 / 4) fun _ => 1).extremePoints ℝ ∧
      (supp fun _ : Fin 3 => (2 : ℝ) / 3).card = 3 := by
  sorry

/-- Non-vacuity: for the Gram matrix of `A_3` and `a = (1, 1, 1)`, the point `(4/3, 2/3, 0)` is an extreme point of
the section. -/
theorem example_A3 :
    ![4 / 3, 2 / 3, 0] ∈
      (coneSection !![1, -1 / 2, 0; -1 / 2, 1, -1 / 2; 0, -1 / 2, 1] fun _ : Fin 3 => (1 : ℝ)).extremePoints ℝ := by
  sorry

end AtlasProofs
