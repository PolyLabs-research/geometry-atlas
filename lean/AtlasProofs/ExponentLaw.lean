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

end AtlasProofs
