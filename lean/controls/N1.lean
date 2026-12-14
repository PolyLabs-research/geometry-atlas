import AtlasProofs

/-! Control N1: a false statement (the vertex theorem without `C i j ≤ 0`, refuted by `control_sign_needed`),
"proved" with `sorry`. The pipeline must flag it. -/

open scoped Matrix

theorem N1.bad {ι : Type*} [Fintype ι] [DecidableEq ι] (C : Matrix ι ι ℝ) (a : ι → ℝ) (ha : ∀ k, 0 < a k)
    (hdiag : ∀ i, C i i = 1) {u : ι → ℝ}
    (hu : u ∈ (AtlasProofs.coneSection C a).extremePoints ℝ) :
    (AtlasProofs.supp u).card ≤ 2 := by
  sorry

#print axioms N1.bad
