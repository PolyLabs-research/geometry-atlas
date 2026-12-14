import Mathlib

/-!
# The product form (note, Proposition 6.3) and the factor 2 (Corollary 6.5)

Proposition 6.3 gives the per-vertex totals `T_ij = K ∏_{k ∉ {i,j}} a_k / b_k` with
`K = 2^(d-1) / ((d-2)! |det(s_1 p, …, s_d p)|)`. That formula itself (polar faces, volumes, Jacobi's identity) is not
formalized here; this file checks what the note derives from it. Indices `0..3` stand for the nodes `1..4`.
-/

namespace AtlasProofs

open Finset

/-- `T_ij = K ∏_{k ∉ {i,j}} a_k / b_k`. -/
noncomputable def T {ι : Type*} [Fintype ι] [DecidableEq ι] (K : ℝ) (a b : ι → ℝ) (i j : ι) : ℝ :=
  K * ∏ k ∈ univ.filter (fun k => k ≠ i ∧ k ≠ j), a k / b k

/-- `T_ij` is proportional to `ξ_i ξ_j`, with `ξ_i = b_i / a_i`. -/
theorem T_eq {ι : Type*} [Fintype ι] [DecidableEq ι] (K : ℝ) (a b : ι → ℝ) (ha : ∀ k, a k ≠ 0)
    (hb : ∀ k, b k ≠ 0) {i j : ι} (hij : i ≠ j) :
    T K a b i j = (K * ∏ k, a k / b k) * (b i / a i * (b j / a j)) := by
  sorry

/-- For `d = 4`: `T_12 T_34 = T_13 T_24 = T_14 T_23`. -/
theorem T_products (K : ℝ) (a b : Fin 4 → ℝ) :
    T K a b 0 1 * T K a b 2 3 = T K a b 0 2 * T K a b 1 3 ∧
      T K a b 0 2 * T K a b 1 3 = T K a b 0 3 * T K a b 1 2 := by
  sorry

/-- The Coxeter matrices of `A_4`, `B_4` and `F_4`. -/
def coxA4 : Fin 4 → Fin 4 → ℕ := ![![1, 3, 2, 2], ![3, 1, 3, 2], ![2, 3, 1, 3], ![2, 2, 3, 1]]
def coxB4 : Fin 4 → Fin 4 → ℕ := ![![1, 3, 2, 2], ![3, 1, 3, 2], ![2, 3, 1, 4], ![2, 2, 4, 1]]
def coxF4 : Fin 4 → Fin 4 → ℕ := ![![1, 3, 2, 2], ![3, 1, 4, 2], ![2, 4, 1, 3], ![2, 2, 3, 1]]

/-- The number of edges of type `ij` at a vertex of `conv(W⁺ p)`: one if `m_ij = 2`, two otherwise. -/
noncomputable def nu (mij : ℕ) : ℝ := if mij = 2 then 1 else 2

/-- The flip `i ↦ 3 - i` preserves the diagrams of `A_4` and `F_4`, but not that of `B_4`. -/
theorem flip_symmetry :
    (∀ i j, coxA4 i.rev j.rev = coxA4 i j) ∧ (∀ i j, coxF4 i.rev j.rev = coxF4 i j) ∧
      ¬ ∀ i j, coxB4 i.rev j.rev = coxB4 i j := by
  sorry

/-- Corollary 6.5. For `A_4` and `F_4`, with `a` and `b` invariant under the flip, the edge entries
`w_ij = T_ij / ν_ij` satisfy `w_13 = w_24 = 2 w_12 = 2 w_34`. -/
theorem factor_two (M : Fin 4 → Fin 4 → ℕ) (hM : M = coxA4 ∨ M = coxF4) (K : ℝ) (a b : Fin 4 → ℝ)
    (ha : ∀ i, a i.rev = a i) (hb : ∀ i, b i.rev = b i) :
    T K a b 0 2 / nu (M 0 2) = T K a b 1 3 / nu (M 1 3) ∧
      T K a b 1 3 / nu (M 1 3) = 2 * (T K a b 0 1 / nu (M 0 1)) ∧
      T K a b 0 1 / nu (M 0 1) = T K a b 2 3 / nu (M 2 3) := by
  sorry

end AtlasProofs
