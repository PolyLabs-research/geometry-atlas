import Mathlib

/-!
# Shared definitions

* `refl n y = y - 2 ⟪y, n⟫ n`: the reflection in the hyperplane orthogonal to `n` (a reflection when `‖n‖ = 1`).
* `act n w y = s_{w_0} (s_{w_1} (⋯ (s_{w_{l-1}} y)))`: the image of `y` under the word `w` in the maps `s_i = refl (n i)`.
* `supp u`: the coordinates where `u` is nonzero.
-/

namespace AtlasProofs

open Finset
open scoped InnerProductSpace Matrix

section Reflections

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The reflection in the hyperplane orthogonal to `n` (for a unit vector `n`). -/
def refl (n y : E) : E := y - (2 * ⟪y, n⟫_ℝ) • n

variable {ι : Type*}

/-- The image of `y` under the word `w = s_{w_0} s_{w_1} ⋯ s_{w_{l-1}}`. -/
def act (n : ι → E) : List ι → E → E
  | [], y => y
  | i :: w, y => refl (n i) (act n w y)

end Reflections

/-- The coordinates where `u` is nonzero. -/
noncomputable def supp {ι : Type*} [Fintype ι] (u : ι → ℝ) : Finset ι := univ.filter fun k => u k ≠ 0

end AtlasProofs
