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
  unfold T
  have hsplit := Finset.prod_filter_mul_prod_filter_not (s := univ) (p := fun k => k ≠ i ∧ k ≠ j)
    (f := fun k => a k / b k)
  have hc : univ.filter (fun k => ¬(k ≠ i ∧ k ≠ j)) = {i, j} := by
    ext k
    simp only [mem_filter, mem_univ, true_and, mem_insert, mem_singleton]
    tauto
  rw [hc, prod_pair hij] at hsplit
  rw [← hsplit]
  have hai := ha i
  have hbi := hb i
  have haj := ha j
  have hbj := hb j
  field_simp

/-- For `d = 4`: `T_12 T_34 = T_13 T_24 = T_14 T_23`. -/
theorem T_products (K : ℝ) (a b : Fin 4 → ℝ) :
    T K a b 0 1 * T K a b 2 3 = T K a b 0 2 * T K a b 1 3 ∧
      T K a b 0 2 * T K a b 1 3 = T K a b 0 3 * T K a b 1 2 := by
  simp only [T, Finset.prod_filter, Fin.prod_univ_four]
  norm_num
  constructor <;> ring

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
  refine ⟨by decide, by decide, by decide⟩

/-- Corollary 6.5. For `A_4` and `F_4`, with `a` and `b` invariant under the flip, the edge entries
`w_ij = T_ij / ν_ij` satisfy `w_13 = w_24 = 2 w_12 = 2 w_34`. -/
theorem factor_two (M : Fin 4 → Fin 4 → ℕ) (hM : M = coxA4 ∨ M = coxF4) (K : ℝ) (a b : Fin 4 → ℝ)
    (ha : ∀ i, a i.rev = a i) (hb : ∀ i, b i.rev = b i) :
    T K a b 0 2 / nu (M 0 2) = T K a b 1 3 / nu (M 1 3) ∧
      T K a b 1 3 / nu (M 1 3) = 2 * (T K a b 0 1 / nu (M 0 1)) ∧
      T K a b 0 1 / nu (M 0 1) = T K a b 2 3 / nu (M 2 3) := by
  have h30 : a 3 = a 0 := ha 0
  have h21 : a 2 = a 1 := ha 1
  have g30 : b 3 = b 0 := hb 0
  have g21 : b 2 = b 1 := hb 1
  have e : ∀ i j : Fin 4, T K a b i j = K * ∏ k, (if k ≠ i ∧ k ≠ j then a k / b k else 1) := by
    intro i j
    simp only [T, Finset.prod_filter]
  have hnu : nu (M 0 2) = 1 ∧ nu (M 1 3) = 1 ∧ nu (M 0 1) = 2 ∧ nu (M 2 3) = 2 := by
    rcases hM with rfl | rfl <;> simp [nu, coxA4, coxF4]
  obtain ⟨n02, n13, n01, n23⟩ := hnu
  rw [n02, n13, n01, n23, e, e, e, e]
  simp only [Fin.prod_univ_four]
  simp (config := { decide := true }) only [ite_true, ite_false]
  rw [h30, h21, g30, g21]
  refine ⟨by ring, by ring, by ring⟩

end AtlasProofs
