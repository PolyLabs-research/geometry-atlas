import Mathlib

/-!
# The uniqueness count (note, Lemma 3.3) and the closed form (Proposition 4.1)

With the basis `e_i = π(n_i)` of `Fix(W_J)`, `p = ∑ β_j e_j`, and the identity `∑_{q ∈ N_i} φ(q) = m_i p - 2 m_i a_i e_i`
from the proof of Lemma 3.2 (not formalized here), the row of `x_0` of `c_0 I + ∑ c'_i A_i` applied to the coordinates is
`c_0 p + ∑_i c'_i (m_i p - 2 m_i a_i e_i)`.
-/

namespace AtlasProofs

open Finset
open scoped Matrix

/-- Lemma 3.3. The row vanishes exactly on the line `c'_i = κ β_i / (2 m_i a_i)`, `c_0 = κ (1 - ∑ β_l / (2 a_l))`. -/
theorem row_eq_zero_iff {V : Type*} [AddCommGroup V] [Module ℝ V] {R : Type*} [Fintype R]
    (e : R → V) (he : LinearIndependent ℝ e) (β a m : R → ℝ) (ha : ∀ i, a i ≠ 0) (hm : ∀ i, m i ≠ 0)
    (c0 : ℝ) (c' : R → ℝ) :
    c0 • (∑ j, β j • e j) + ∑ i, c' i • (m i • (∑ j, β j • e j) - (2 * m i * a i) • e i) = 0 ↔
      ∃ κ : ℝ, (∀ i, c' i = κ * β i / (2 * m i * a i)) ∧ c0 = κ * (1 - ∑ l, β l / (2 * a l)) := by
  classical
  -- the row in the basis e
  have hrow : c0 • (∑ j, β j • e j) + ∑ i, c' i • (m i • (∑ j, β j • e j) - (2 * m i * a i) • e i)
      = ∑ j, ((c0 + ∑ l, c' l * m l) * β j - 2 * c' j * m j * a j) • e j := by
    simp only [smul_sub, Finset.sum_sub_distrib, smul_smul, Finset.smul_sum, sub_smul, add_mul,
      Finset.sum_mul, add_smul, Finset.sum_add_distrib, Finset.sum_smul]
    rw [add_sub_assoc]
    congr 2
    · rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [mul_assoc]
    · refine Finset.sum_congr rfl fun i _ => ?_
      congr 1
      ring
  rw [hrow]
  constructor
  · intro h
    have hc := (Fintype.linearIndependent_iff.mp he) _ h
    set κ := c0 + ∑ l, c' l * m l with hκ
    have hci : ∀ l, c' l = κ * β l / (2 * m l * a l) := by
      intro l
      have := hc l
      field_simp [ha l, hm l]
      linarith
    refine ⟨κ, hci, ?_⟩
    have hsum : ∑ l, c' l * m l = κ * ∑ l, β l / (2 * a l) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun l _ => ?_
      rw [hci l]
      field_simp [ha l, hm l]
    have h0 : c0 = κ - ∑ l, c' l * m l := by rw [hκ]; ring
    rw [h0, hsum]
    ring
  · rintro ⟨κ, hc', hc0⟩
    have hsum : ∑ l, c' l * m l = κ * ∑ l, β l / (2 * a l) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun l _ => ?_
      rw [hc' l]
      field_simp [ha l, hm l]
    have hκ : c0 + ∑ l, c' l * m l = κ := by rw [hsum, hc0]; ring
    rw [hκ]
    refine Finset.sum_eq_zero fun j _ => ?_
    rw [hc' j]
    have : κ * β j - 2 * (κ * β j / (2 * m j * a j)) * m j * a j = 0 := by
      field_simp [ha j, hm j]
      ring
    rw [this, zero_smul]

/-- Proposition 4.1(i). With `S β = a`, `S` invertible and `a, m, β > 0`, the edge coefficients `β_i / (2 m_i a_i)` are
all equal exactly when `a` is an eigenvector of `S diag(m)`. -/
theorem equal_edge_entries_iff {R : Type*} [Fintype R] [DecidableEq R] [Nonempty R]
    (S : Matrix R R ℝ) (hS : IsUnit S.det) (a m β : R → ℝ) (ha : ∀ i, 0 < a i) (hm : ∀ i, 0 < m i)
    (hβ : ∀ i, 0 < β i) (hSβ : S *ᵥ β = a) :
    (∃ c, ∀ i, β i / (2 * m i * a i) = c) ↔ ∃ μ : ℝ, (S * Matrix.diagonal m) *ᵥ a = μ • a := by
  have hD : ∀ x : R → ℝ, (S * Matrix.diagonal m) *ᵥ x = S *ᵥ (fun i => m i * x i) := by
    intro x
    rw [← Matrix.mulVec_mulVec]
    congr 1
    funext i
    rw [Matrix.mulVec_diagonal]
  have hinj : Function.Injective S.mulVec :=
    Matrix.mulVec_injective_iff_isUnit.mpr ((Matrix.isUnit_iff_isUnit_det S).mpr hS)
  obtain ⟨i0⟩ := ‹Nonempty R›
  have hpos : ∀ i, 0 < 2 * m i * a i := fun i => by have := hm i; have := ha i; positivity
  constructor
  · rintro ⟨c, hc⟩
    have hβc : ∀ i, β i = c * (2 * m i * a i) := by
      intro i
      have := hc i
      rw [div_eq_iff (hpos i).ne'] at this
      exact this
    have hcpos : 0 < c := by
      have := hβc i0
      have h1 := hβ i0
      have h2 := hpos i0
      by_contra hc0
      push Not at hc0
      nlinarith
    refine ⟨(2 * c)⁻¹, ?_⟩
    rw [hD]
    have : β = (2 * c) • fun i => m i * a i := by
      funext i
      rw [hβc i]
      simp only [Pi.smul_apply, smul_eq_mul]
      ring
    rw [this, Matrix.mulVec_smul] at hSβ
    conv_rhs => rw [← hSβ]
    rw [smul_smul, inv_mul_cancel₀ (by positivity), one_smul]
  · rintro ⟨μ, hμ⟩
    rw [hD] at hμ
    have hμ0 : μ ≠ 0 := by
      rintro rfl
      rw [zero_smul, ← Matrix.mulVec_zero S] at hμ
      have := congr_fun (hinj hμ) i0
      have h1 := hm i0
      have h2 := ha i0
      simp only [Pi.zero_apply] at this
      nlinarith
    refine ⟨μ⁻¹ / 2, fun i => ?_⟩
    have hβeq : β = μ⁻¹ • fun i => m i * a i := by
      apply hinj
      rw [Matrix.mulVec_smul, hμ, smul_smul, inv_mul_cancel₀ hμ0, one_smul, hSβ]
    rw [hβeq]
    simp only [Pi.smul_apply, smul_eq_mul]
    have h1 := (hm i).ne'
    have h2 := (ha i).ne'
    field_simp

end AtlasProofs
