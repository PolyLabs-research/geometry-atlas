import Mathlib

/-!
# The exponent law: the general-position lemmas (docs/symmetry/exponent-law-predictions.md, X4)

The slowest vibration of a Wythoffian polytope is built from gradients of basic invariants at the base corner. In the
coordinate models of types A, B and D these gradients are powers of the corner's block values:
* type A: the power sums give all powers `x^t`;
* type B: the even power sums give the odd powers `x^(2k-1)`;
* type D: as B, plus the Pfaffian `x_1⋯x_n`, whose gradient `e_n(x)/x_j` behaves like the power `-1`;
* with a flip of the diagram (types A and D), only the odd powers of antisymmetric values survive.
The lemmas below say that the matrices of these powers are nonsingular: the general-position step of the exponent law in
these types. The last one is the parity rule: an isometry fixing `p*` and reversing a gradient makes them orthogonal.

The statements are `Prop` definitions, registered before any proof (Michael's rule: no placeholder proofs, ever). Each is
proved later as `theorem name : Statement`.
-/

namespace AtlasProofs

open scoped InnerProductSpace

/-- Type A: the powers `0, …, n-1` of distinct reals form a nonsingular matrix (Vandermonde). -/
def PowersNonsingular : Prop :=
  ∀ (n : ℕ) (v : Fin n → ℝ), Function.Injective v →
    (Matrix.of fun (i k : Fin n) => v i ^ (k : ℕ)).det ≠ 0

/-- Types B (and A, D under a flip): the odd powers `1, 3, …, 2n-1` of nonzero reals with distinct squares form a
nonsingular matrix. -/
def OddPowersNonsingular : Prop :=
  ∀ (n : ℕ) (v : Fin n → ℝ), (∀ i, v i ≠ 0) → Function.Injective (fun i => v i ^ 2) →
    (Matrix.of fun (i k : Fin n) => v i ^ (2 * (k : ℕ) + 1)).det ≠ 0

/-- Type D: the power `-1` (the Pfaffian's gradient) together with the odd powers `1, 3, …, 2n-1` of nonzero reals with
distinct squares form a nonsingular matrix. -/
def PfaffianPowersNonsingular : Prop :=
  ∀ (n : ℕ) (v : Fin (n + 1) → ℝ), (∀ i, v i ≠ 0) → Function.Injective (fun i => v i ^ 2) →
    (Matrix.of fun (i k : Fin (n + 1)) => if (k : ℕ) = 0 then (v i)⁻¹ else v i ^ (2 * (k : ℕ) - 1)).det ≠ 0

/-- The parity rule: a linear isometry fixing `p` and reversing `g` makes them orthogonal. -/
def ParityOrthogonal : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (h : E →ₗᵢ[ℝ] E) (p g : E),
    h p = p → h g = -g → ⟪p, g⟫_ℝ = 0

/-! ## Proofs (the statements above were registered in 09d2a00, before any proof) -/

theorem powers_nonsingular : PowersNonsingular := by
  intro n v hv
  have h : (Matrix.of fun (i k : Fin n) => v i ^ (k : ℕ)) = Matrix.vandermonde v := rfl
  rw [h]
  exact Matrix.det_vandermonde_ne_zero_iff.mpr hv

theorem odd_powers_nonsingular : OddPowersNonsingular := by
  intro n v hv0 hv2
  have h : (Matrix.of fun (i k : Fin n) => v i ^ (2 * (k : ℕ) + 1)) =
      Matrix.diagonal v * Matrix.vandermonde (fun i => v i ^ 2) := by
    ext i k
    simp only [Matrix.of_apply, Matrix.diagonal_mul, Matrix.vandermonde_apply]
    ring
  rw [h, Matrix.det_mul, Matrix.det_diagonal]
  exact mul_ne_zero (Finset.prod_ne_zero_iff.mpr fun i _ => hv0 i)
    (Matrix.det_vandermonde_ne_zero_iff.mpr hv2)

theorem pfaffian_powers_nonsingular : PfaffianPowersNonsingular := by
  intro n v hv0 hv2
  have h : Matrix.diagonal v * (Matrix.of fun (i k : Fin (n + 1)) =>
      if (k : ℕ) = 0 then (v i)⁻¹ else v i ^ (2 * (k : ℕ) - 1)) =
      Matrix.vandermonde (fun i => v i ^ 2) := by
    ext i k
    simp only [Matrix.diagonal_mul, Matrix.of_apply, Matrix.vandermonde_apply]
    split_ifs with hk
    · rw [hk, pow_zero]
      exact mul_inv_cancel₀ (hv0 i)
    · obtain ⟨m, hm⟩ := Nat.exists_eq_succ_of_ne_zero hk
      rw [hm, Nat.succ_eq_add_one, show 2 * (m + 1) - 1 = 2 * m + 1 by omega]
      ring
  have hdet := congrArg Matrix.det h
  rw [Matrix.det_mul, Matrix.det_diagonal] at hdet
  intro h0
  rw [h0, mul_zero] at hdet
  exact (Matrix.det_vandermonde_ne_zero_iff.mpr hv2) hdet.symm

theorem parity_orthogonal : ParityOrthogonal := by
  intro E _ _ h p g hp hg
  have h1 := h.inner_map_map p g
  rw [hp, hg, inner_neg_right] at h1
  linarith

end AtlasProofs
