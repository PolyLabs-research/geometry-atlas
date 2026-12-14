import AtlasProofs.KeyInequality

/-!
# Star diagrams and their snub operator (docs/symmetry/leads-predictions.md, leads-report.md)

Unit normals forming a star: a center `nc` and leaves `n : Fin k → E` (orthonormal), with `⟪nc, n l⟫ = -A l`. The snub
operator `starT` adds, at a vertex, each rotation about the center with its inverse (`s_c s_l` and `s_l s_c`) and each
half-turn between two leaves once (`s_i s_j`, `i < j`). Every irreducible rank-3 reflection group is a star with two leaves
(the middle node is the center), and D4 is a star with three.

The statements below are `Prop` definitions, registered before any proof (Michael's rule: no `sorry`, ever). Each is proved
later as `theorem name : Statement`.
-/

namespace AtlasProofs

open Finset
open scoped InnerProductSpace Matrix

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Unit normals forming a star: a unit center, orthonormal leaves, and `⟪nc, n l⟫ = -A l`. -/
def IsStar {k : ℕ} (nc : E) (n : Fin k → E) (A : Fin k → ℝ) : Prop :=
  ⟪nc, nc⟫_ℝ = 1 ∧ (∀ l, ⟪n l, n l⟫_ℝ = 1) ∧ (∀ i j, i ≠ j → ⟪n i, n j⟫_ℝ = 0) ∧ ∀ l, ⟪nc, n l⟫_ℝ = -A l

/-- The snub operator of a star: `∑_l (s_c s_l + s_l s_c) + ∑_{i<j} s_i s_j`. -/
noncomputable def starT {k : ℕ} (nc : E) (n : Fin k → E) (x : E) : E :=
  (∑ l, (refl nc (refl (n l) x) + refl (n l) (refl nc x))) +
    ∑ i, ∑ j, if i < j then refl (n i) (refl (n j) x) else 0

/-- The plane matrix `M(k, D)`, in the basis `(n_c, ω_c)` (columns are images). -/
noncomputable def starPlane (k : ℕ) (D : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![(k : ℝ) * (k - 1) / 2 - 4 * k + 6 - 4 * D, -4 * ((k : ℝ) - 1);
     2 * ((k : ℝ) - 1) * D, 2 * k + (k : ℝ) * (k - 1) / 2 - 4 * D]

/-- (i), leaves: `T n_l = λ_k n_l + 4 (k - 1) A_l n_c + 4 A_l w`, with `λ_k = (k² - k - 4)/2` and `w = ∑ A_j n_j`. -/
def StarLeaf : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (k : ℕ) (nc : E) (n : Fin k → E) (A : Fin k → ℝ),
    IsStar nc n A → ∀ l, starT nc n (n l) =
      (((k : ℝ) ^ 2 - k - 4) / 2) • n l + (4 * ((k : ℝ) - 1) * A l) • nc + (4 * A l) • ∑ j, A j • n j

/-- (i), center: `T n_c = (k(k-1)/2 + 4 S - 2k) n_c + 2 (k - 1) w`, with `S = ∑ A_l²`. -/
def StarCenter : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (k : ℕ) (nc : E) (n : Fin k → E) (A : Fin k → ℝ),
    IsStar nc n A → starT nc n nc =
      ((k : ℝ) * (k - 1) / 2 + 4 * ∑ l, A l ^ 2 - 2 * k) • nc + (2 * ((k : ℝ) - 1)) • ∑ j, A j • n j

/-- (ii): the leaf combinations `∑ x_l n_l` with `∑ x_l A_l = 0` form an eigenspace with eigenvalue `(k² - k - 4)/2`,
whatever the cosines. -/
def StarEigenspace : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (k : ℕ) (nc : E) (n : Fin k → E) (A : Fin k → ℝ),
    IsStar nc n A → ∀ x : Fin k → ℝ, ∑ l, x l * A l = 0 →
      starT nc n (∑ l, x l • n l) = (((k : ℝ) ^ 2 - k - 4) / 2) • ∑ l, x l • n l

/-- The −1 of the three-dimensional snubs (two leaves): `T (A_1 n_0 - A_0 n_1) = -(A_1 n_0 - A_0 n_1)`. -/
def StarMinusOne : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (nc : E) (n : Fin 2 → E) (A : Fin 2 → ℝ),
    IsStar nc n A → starT nc n (A 1 • n 0 - A 0 • n 1) = -(A 1 • n 0 - A 0 • n 1)

/-- (iii): with `D = 1 - ∑ A_l²` and `u = n_c + w` (which is `D ω_c`), the operator acts on the plane by `M(k, D)`:
`T n_c = M₀₀ n_c + 2 (k - 1) u` and `T u = M₀₁ D n_c + M₁₁ u`. -/
def StarPlane : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (k : ℕ) (nc : E) (n : Fin k → E) (A : Fin k → ℝ),
    IsStar nc n A →
      starT nc n nc = starPlane k (1 - ∑ l, A l ^ 2) 0 0 • nc + (2 * ((k : ℝ) - 1)) • (nc + ∑ j, A j • n j) ∧
        starT nc n (nc + ∑ j, A j • n j) =
          (starPlane k (1 - ∑ l, A l ^ 2) 0 1 * (1 - ∑ l, A l ^ 2)) • nc +
            starPlane k (1 - ∑ l, A l ^ 2) 1 1 • (nc + ∑ j, A j • n j)

/-- (iii), the shift: `M(k, D) = (k - 1) M(2, D) + (k - 2)((k - 5)/2 + 4D) I`. -/
def StarShift : Prop :=
  ∀ (k : ℕ) (D : ℝ), starPlane k D =
    ((k : ℝ) - 1) • starPlane 2 D + (((k : ℝ) - 2) * (((k : ℝ) - 5) / 2 + 4 * D)) • (1 : Matrix (Fin 2) (Fin 2) ℝ)

/-- (iv), two leaves: `θ = 2 - 4D + √(9 - 8D)` is an eigenvalue of the snub operator, with a nonzero eigenvector in the
plane (for `0 < ∑ A_l² < 1`, as for A3, B3 and H3). -/
def StarClosedForm : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (nc : E) (n : Fin 2 → E) (A : Fin 2 → ℝ),
    IsStar nc n A → 0 < A 0 ^ 2 + A 1 ^ 2 → A 0 ^ 2 + A 1 ^ 2 < 1 →
      let D := 1 - (A 0 ^ 2 + A 1 ^ 2)
      let θ := 2 - 4 * D + Real.sqrt (9 - 8 * D)
      let y := (-4 * D) • nc + (θ + 1 + 4 * D) • (nc + (A 0 • n 0 + A 1 • n 1))
      y ≠ 0 ∧ starT nc n y = θ • y

/-- (vi), the factor 2. For a two-leaf star and a three-leaf star with `∑ A_l² = 3/4` (as B3 and D4), the same plane
coefficients `(a, b)` that make an eigenvector with eigenvalue `θ` for the two-leaf star make one with `2θ` for the
three-leaf star. -/
def SnubFactorTwo : Prop :=
  ∀ (E F : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (nc : E) (n : Fin 2 → E) (A : Fin 2 → ℝ) (mc : F) (m : Fin 3 → F) (B : Fin 3 → ℝ),
    IsStar nc n A → IsStar mc m B → ∑ l, A l ^ 2 = 3 / 4 → ∑ l, B l ^ 2 = 3 / 4 →
      ∀ θ a b : ℝ, -2 * a - b = θ * a → 2 * a + 4 * b = θ * b →
        starT nc n (a • nc + b • (nc + ∑ j, A j • n j)) = θ • (a • nc + b • (nc + ∑ j, A j • n j)) ∧
          starT mc m (a • mc + b • (mc + ∑ j, B j • m j)) = (2 * θ) • (a • mc + b • (mc + ∑ j, B j • m j))

/-- (v), corrected: merging two orthogonal unit leaves with cosines `a, b` into `(n_i + n_j)/√2` gives a unit vector with
squared cosine `(a + b)²/2`, which equals `a² + b²` exactly when `a = b` (as for leaves exchanged by a diagram symmetry). -/
def FoldCosine : Prop :=
  ∀ (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (nc ni nj : E) (a b : ℝ),
    ⟪ni, ni⟫_ℝ = 1 → ⟪nj, nj⟫_ℝ = 1 → ⟪ni, nj⟫_ℝ = 0 → ⟪nc, ni⟫_ℝ = -a → ⟪nc, nj⟫_ℝ = -b →
      ⟪(Real.sqrt 2)⁻¹ • (ni + nj), (Real.sqrt 2)⁻¹ • (ni + nj)⟫_ℝ = 1 ∧
        ⟪nc, (Real.sqrt 2)⁻¹ • (ni + nj)⟫_ℝ ^ 2 = (a + b) ^ 2 / 2 ∧
        ((a + b) ^ 2 / 2 = a ^ 2 + b ^ 2 ↔ a = b)

end AtlasProofs
