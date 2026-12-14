import AtlasProofs.KeyInequality

/-!
# Star diagrams and their snub operator (docs/symmetry/leads-predictions.md, leads-report.md)

Unit normals forming a star: a center `nc` and leaves `n : Fin k → E` (orthonormal), with `⟪nc, n l⟫ = -A l`. The snub
operator `starT` adds, at a vertex, each rotation about the center with its inverse (`s_c s_l` and `s_l s_c`) and each
half-turn between two leaves once (`s_i s_j`, `i < j`). Every irreducible rank-3 reflection group is a star with two leaves
(the middle node is the center), and D4 is a star with three.

The statements below are `Prop` definitions, registered before any proof (Michael's rule: no placeholder proofs, ever). Each is proved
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

/-! ## Proofs (written after the statements above were registered, commit ec2de9a) -/

section StarProofs
theorem refl_add' (v x y : E) : refl v (x + y) = refl v x + refl v y := (reflL v).map_add x y
theorem refl_smul' (v x : E) (c : ℝ) : refl v (c • x) = c • refl v x := (reflL v).map_smul c x
theorem refl_neg' (v x : E) : refl v (-x) = -refl v x := (reflL v).map_neg x
theorem refl_sum' {ι : Type*} (s : Finset ι) (v : E) (f : ι → E) :
    refl v (∑ i ∈ s, f i) = ∑ i ∈ s, refl v (f i) := map_sum (reflL v) f s

theorem refl_unit (v : E) (hv : ⟪v, v⟫_ℝ = 1) : refl v v = -v := by
  simp only [refl, hv]
  module

theorem refl_refl (v x : E) (hv : ⟪v, v⟫_ℝ = 1) : refl v (refl v x) = x := by
  simp only [refl, inner_sub_left, real_inner_smul_left, hv]
  module

theorem refl_comm (u v x : E) (h : ⟪u, v⟫_ℝ = 0) : refl u (refl v x) = refl v (refl u x) := by
  have h' : ⟪v, u⟫_ℝ = 0 := by rw [real_inner_comm]; exact h
  simp only [refl, inner_sub_left, real_inner_smul_left, h, h']
  module

/-- The sum of the leaf reflections, as a linear map. -/
noncomputable def leafSum {k : ℕ} (n : Fin k → E) : E →ₗ[ℝ] E := ∑ l, reflL (n l)

theorem leafSum_apply {k : ℕ} (n : Fin k → E) (y : E) : leafSum n y = ∑ l, refl (n l) y := by
  simp [leafSum, reflL]

theorem pair_sum {k : ℕ} (f : Fin k → Fin k → E) (hsym : ∀ i j, f i j = f j i) :
    ∑ i, ∑ j, f i j = (2 : ℝ) • (∑ i, ∑ j, if i < j then f i j else 0) + ∑ i, f i i := by
  have hsplit : ∀ i j, f i j =
      (if i < j then f i j else 0) + (if j < i then f i j else 0) + (if i = j then f i j else 0) := by
    intro i j
    rcases lt_trichotomy i j with h | h | h
    · simp [h, not_lt.mpr h.le, h.ne]
    · simp [h]
    · simp [h, not_lt.mpr h.le, h.ne']
  have hQ : (∑ i, ∑ j, if j < i then f i j else 0) = ∑ i, ∑ j, if i < j then f i j else 0 := by
    conv_lhs => rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hsym]
  have hR : (∑ i, ∑ j, if i = j then f i j else 0) = ∑ i, f i i := by
    refine Finset.sum_congr rfl fun i _ => ?_
    simp
  calc ∑ i, ∑ j, f i j
      = ∑ i, ∑ j, ((if i < j then f i j else 0) + (if j < i then f i j else 0) +
          (if i = j then f i j else 0)) :=
        Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => hsplit i j
    _ = (∑ i, ∑ j, if i < j then f i j else 0) + (∑ i, ∑ j, if j < i then f i j else 0) +
          ∑ i, ∑ j, if i = j then f i j else 0 := by
        simp only [Finset.sum_add_distrib]
    _ = (2 : ℝ) • (∑ i, ∑ j, if i < j then f i j else 0) + ∑ i, f i i := by
        rw [hQ, hR, two_smul]

variable {k : ℕ} {nc : E} {n : Fin k → E} {A : Fin k → ℝ}

theorem starT_eq (h : IsStar nc n A) (x : E) :
    starT nc n x = refl nc (leafSum n x) + leafSum n (refl nc x) +
      ((1 : ℝ) / 2) • (leafSum n (leafSum n x) - (k : ℝ) • x) := by
  obtain ⟨hc, hl, hll, hcl⟩ := h
  have hsym : ∀ i j, refl (n i) (refl (n j) x) = refl (n j) (refl (n i) x) := by
    intro i j
    by_cases hij : i = j
    · subst hij; rfl
    · exact refl_comm _ _ _ (hll i j hij)
  have hpair := pair_sum (fun i j => refl (n i) (refl (n j) x)) hsym
  have hdiag : ∑ i, refl (n i) (refl (n i) x) = (k : ℝ) • x := by
    simp only [refl_refl _ _ (hl _), Finset.sum_const, Finset.card_univ, Fintype.card_fin]
    exact (Nat.cast_smul_eq_nsmul ℝ k x).symm
  have hXX : leafSum n (leafSum n x) = ∑ i, ∑ j, refl (n i) (refl (n j) x) := by
    simp only [leafSum_apply, refl_sum']
  unfold starT
  rw [Finset.sum_add_distrib, ← refl_sum', ← leafSum_apply, ← leafSum_apply]
  congr 1
  rw [hXX, hpair, hdiag]
  module

theorem leafSum_leaf (h : IsStar nc n A) (l : Fin k) : leafSum n (n l) = ((k : ℝ) - 2) • n l := by
  obtain ⟨hc, hl, hll, hcl⟩ := h
  rw [leafSum_apply]
  have hterm : ∀ j, refl (n j) (n l) = n l - (if j = l then (2 : ℝ) • n l else 0) := by
    intro j
    by_cases hj : j = l
    · subst hj
      simp only [refl, hl, ite_true]
      module
    · simp [refl, hll l j (Ne.symm hj), hj]
  simp only [hterm, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin]
  rw [← Nat.cast_smul_eq_nsmul ℝ]
  module

theorem leafSum_center (h : IsStar nc n A) :
    leafSum n nc = (k : ℝ) • nc + (2 : ℝ) • ∑ j, A j • n j := by
  obtain ⟨hc, hl, hll, hcl⟩ := h
  rw [leafSum_apply]
  have hterm : ∀ j, refl (n j) nc = nc + (2 : ℝ) • (A j • n j) := by
    intro j
    simp only [refl, hcl]
    module
  simp only [hterm, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, ← Finset.smul_sum]
  rw [← Nat.cast_smul_eq_nsmul ℝ]

theorem refl_center_leaf (h : IsStar nc n A) (l : Fin k) : refl nc (n l) = n l + (2 * A l) • nc := by
  obtain ⟨hc, hl, hll, hcl⟩ := h
  simp only [refl, real_inner_comm nc (n l), hcl]
  module

theorem refl_center_self (h : IsStar nc n A) : refl nc nc = -nc := refl_unit nc h.1

theorem inner_w_center (h : IsStar nc n A) : ⟪∑ j, A j • n j, nc⟫_ℝ = -∑ j, A j ^ 2 := by
  obtain ⟨hc, hl, hll, hcl⟩ := h
  rw [sum_inner, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [real_inner_smul_left, real_inner_comm, hcl]
  ring

theorem refl_center_w (h : IsStar nc n A) :
    refl nc (∑ j, A j • n j) = ∑ j, A j • n j + (2 * ∑ j, A j ^ 2) • nc := by
  simp only [refl, inner_w_center h]
  module

theorem leafSum_w (h : IsStar nc n A) : leafSum n (∑ j, A j • n j) = ((k : ℝ) - 2) • ∑ j, A j • n j := by
  rw [map_sum, Finset.smul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [map_smul, leafSum_leaf h, smul_comm]

theorem starT_leaf (h : IsStar nc n A) (l : Fin k) : starT nc n (n l) =
    (((k : ℝ) ^ 2 - k - 4) / 2) • n l + (4 * ((k : ℝ) - 1) * A l) • nc + (4 * A l) • ∑ j, A j • n j := by
  rw [starT_eq h]
  simp only [leafSum_leaf h, refl_smul', refl_center_leaf h, map_add, map_smul, leafSum_center h]
  module

theorem starT_center (h : IsStar nc n A) : starT nc n nc =
    ((k : ℝ) * (k - 1) / 2 + 4 * ∑ l, A l ^ 2 - 2 * k) • nc + (2 * ((k : ℝ) - 1)) • ∑ j, A j • n j := by
  rw [starT_eq h]
  simp only [leafSum_center h, refl_add', refl_smul', refl_center_self h, refl_center_w h, map_neg, map_add,
    map_smul, leafSum_w h]
  module

@[simp] theorem reflL_apply' (v x : E) : reflL v x = refl v x := rfl

/-- The snub operator of a star as a linear map. -/
noncomputable def starTL (nc : E) (n : Fin k → E) : E →ₗ[ℝ] E :=
  (reflL nc).comp (leafSum n) + (leafSum n).comp (reflL nc) +
    ((1 : ℝ) / 2) • ((leafSum n).comp (leafSum n) - (k : ℝ) • LinearMap.id)

theorem starT_linear (h : IsStar nc n A) (x : E) : starT nc n x = starTL nc n x := by
  rw [starT_eq h]
  simp [starTL]

theorem starT_comb (h : IsStar nc n A) (c : Fin k → ℝ) :
    starT nc n (∑ j, c j • n j) = (((k : ℝ) ^ 2 - k - 4) / 2) • ∑ j, c j • n j +
      (4 * ((k : ℝ) - 1) * ∑ j, c j * A j) • nc + (4 * ∑ j, c j * A j) • ∑ j, A j • n j := by
  rw [starT_linear h, map_sum]
  have hterm : ∀ j, starTL nc n (c j • n j) =
      (((k : ℝ) ^ 2 - k - 4) / 2) • (c j • n j) + (4 * ((k : ℝ) - 1) * (c j * A j)) • nc +
        (4 * (c j * A j)) • ∑ i, A i • n i := by
    intro j
    rw [map_smul, ← starT_linear h, starT_leaf h j]
    module
  rw [Finset.sum_congr rfl fun j _ => hterm j, Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.smul_sum,
    ← Finset.sum_smul, ← Finset.sum_smul, ← Finset.mul_sum, ← Finset.mul_sum]

theorem starT_u (h : IsStar nc n A) : starT nc n (nc + ∑ j, A j • n j) =
    ((k : ℝ) * (k - 1) / 2 + 4 * ∑ l, A l ^ 2 - 2 * k + 4 * ((k : ℝ) - 1) * ∑ l, A l ^ 2) • nc +
      (2 * ((k : ℝ) - 1) + ((k : ℝ) ^ 2 - k - 4) / 2 + 4 * ∑ l, A l ^ 2) • ∑ j, A j • n j := by
  rw [starT_linear h, map_add, ← starT_linear h, ← starT_linear h, starT_center h, starT_comb h A]
  have hsq : ∑ j, A j * A j = ∑ l, A l ^ 2 := Finset.sum_congr rfl fun j _ => (sq (A j)).symm
  rw [hsq]
  module

end StarProofs

theorem star_leaf : StarLeaf := fun _ _ _ _ _ _ _ h l => starT_leaf h l

theorem star_center : StarCenter := fun _ _ _ _ _ _ _ h => starT_center h

theorem star_eigenspace : StarEigenspace := by
  intro E _ _ k nc n A h x hx
  rw [starT_comb h x, hx]
  simp

theorem star_minus_one : StarMinusOne := by
  intro E _ _ nc n A h
  have key := star_eigenspace E 2 nc n A h ![A 1, -A 0] (by simp [Fin.sum_univ_two]; ring)
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one] at key
  have hv : A 1 • n 0 - A 0 • n 1 = A 1 • n 0 + -A 0 • n 1 := by module
  rw [hv, key]
  norm_num
  module

theorem star_plane : StarPlane := by
  intro E _ _ k nc n A h
  refine ⟨?_, ?_⟩
  · rw [starT_center h]
    simp only [starPlane, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.empty_val',
      Matrix.cons_val_fin_one]
    module
  · rw [starT_u h]
    simp only [starPlane, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.empty_val', Matrix.cons_val_fin_one]
    module

theorem star_closed_form : StarClosedForm := by
  intro E _ _ nc n A h hS0 hS1 D θ y
  have hw2 : ∑ j, A j • n j = A 0 • n 0 + A 1 • n 1 := by simp [Fin.sum_univ_two]
  have hs2 : ∑ l, A l ^ 2 = A 0 ^ 2 + A 1 ^ 2 := by simp [Fin.sum_univ_two]
  have hnc := starT_center h
  have hu := starT_u h
  rw [hw2, hs2] at hnc hu
  have hpos : (0 : ℝ) ≤ 9 - 8 * D := by simp only [D]; nlinarith
  have hs := Real.sq_sqrt hpos
  refine ⟨?_, ?_⟩
  · intro hy
    have hnw : ⟪A 0 • n 0 + A 1 • n 1, nc⟫_ℝ = -(A 0 ^ 2 + A 1 ^ 2) := by
      have := inner_w_center h
      rw [hw2, hs2] at this
      exact this
    have hww : ⟪A 0 • n 0 + A 1 • n 1, A 0 • n 0 + A 1 • n 1⟫_ℝ = A 0 ^ 2 + A 1 ^ 2 := by
      obtain ⟨-, hl, hll, -⟩ := h
      have h01 := hll 0 1 (by decide)
      have h10 := hll 1 0 (by decide)
      simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right, hl, h01, h10]
      ring
    have hnw' : ⟪nc, A 0 • n 0 + A 1 • n 1⟫_ℝ = -(A 0 ^ 2 + A 1 ^ 2) := by
      rw [real_inner_comm]; exact hnw
    have h0 := congr_arg (fun z => ⟪z, A 0 • n 0 + A 1 • n 1⟫_ℝ) hy
    simp only [y, inner_add_left, real_inner_smul_left, inner_zero_left, hww, hnw'] at h0
    have hD : 0 < D := by simp only [D]; linarith
    nlinarith [mul_pos hD hS0]
  · have hTy : starT nc n y = (-4 * D) • starT nc n nc + (θ + 1 + 4 * D) • starT nc n (nc + (A 0 • n 0 + A 1 • n 1)) := by
      simp only [y]
      rw [starT_linear h, map_add, map_smul, map_smul, ← starT_linear h, ← starT_linear h]
    rw [hTy, hnc, hu]
    simp only [y, θ, D] at hs ⊢
    linear_combination (norm := module)
      ((-1 : ℝ) * hs) • nc + ((-1 : ℝ) * hs) • (A 0 • n 0 + A 1 • n 1)

theorem snub_factor_two : SnubFactorTwo := by
  intro E F _ _ _ _ nc n A mc m B hA hB hSA hSB θ a b h1 h2
  refine ⟨?_, ?_⟩
  · have hnc := starT_center hA
    have hu := starT_u hA
    have hT : starT nc n (a • nc + b • (nc + ∑ j, A j • n j)) =
        a • starT nc n nc + b • starT nc n (nc + ∑ j, A j • n j) := by
      rw [starT_linear hA, map_add, map_smul, map_smul, ← starT_linear hA, ← starT_linear hA]
    rw [hT, hnc, hu, hSA]
    linear_combination (norm := module) (h1 + h2) • nc + h2 • (∑ j, A j • n j)
  · have hnc := starT_center hB
    have hu := starT_u hB
    have hT : starT mc m (a • mc + b • (mc + ∑ j, B j • m j)) =
        a • starT mc m mc + b • starT mc m (mc + ∑ j, B j • m j) := by
      rw [starT_linear hB, map_add, map_smul, map_smul, ← starT_linear hB, ← starT_linear hB]
    rw [hT, hnc, hu, hSB]
    linear_combination (norm := module) (2 * (h1 + h2)) • mc + (2 * h2) • (∑ j, B j • m j)

theorem fold_cosine : FoldCosine := by
  intro E _ _ nc ni nj a b hi hj hij hci hcj
  have hji : ⟪nj, ni⟫_ℝ = 0 := by rw [real_inner_comm]; exact hij
  have h2 : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = 1 / 2 := by
    rw [← mul_inv, Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2), one_div]
  refine ⟨?_, ?_, ?_⟩
  · simp only [real_inner_smul_left, real_inner_smul_right, inner_add_left, inner_add_right, hi, hj, hij, hji]
    linear_combination 2 * h2
  · simp only [real_inner_smul_right, inner_add_right, hci, hcj]
    rw [mul_pow, inv_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
    ring
  · constructor
    · intro h
      have hsq : (a - b) ^ 2 = 0 := by nlinarith
      have := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp hsq
      linarith
    · intro h
      subst h
      ring

theorem star_shift : StarShift := by
  intro k D
  ext i j
  fin_cases i <;> fin_cases j <;> simp [starPlane] <;> ring

end AtlasProofs
