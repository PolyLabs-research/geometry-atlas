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
  sorry

/-- Proposition 4.1(i). With `S β = a`, `S` invertible and `a, m, β > 0`, the edge coefficients `β_i / (2 m_i a_i)` are
all equal exactly when `a` is an eigenvector of `S diag(m)`. -/
theorem equal_edge_entries_iff {R : Type*} [Fintype R] [DecidableEq R] [Nonempty R]
    (S : Matrix R R ℝ) (hS : IsUnit S.det) (a m β : R → ℝ) (ha : ∀ i, 0 < a i) (hm : ∀ i, 0 < m i)
    (hβ : ∀ i, 0 < β i) (hSβ : S *ᵥ β = a) :
    (∃ c, ∀ i, β i / (2 * m i * a i) = c) ↔ ∃ μ : ℝ, (S * Matrix.diagonal m) *ᵥ a = μ • a := by
  sorry

end AtlasProofs
