import AtlasProofs.Basic

/-!
# The tangent cone of a generic rotation orbit (note, Proposition 5.2(ii))

Setting: unit normals `n_k`, dual weights `ω_k` (`⟪n_j, ω_k⟫ = δ_jk`), distances `a_k = ⟪p, n_k⟫ > 0`, and `v` with
`⟪n_k, v⟫ = 1 / a_k`. The note's cone is `K_p = {x : ⟪x, ω_k⟫ ≤ 0, ⟪x, s_m v⟫ ≤ 0}`. In the coordinates `x = ∑ z_k n_k`,
`u = -z`, its section `∑ u_k / a_k = 2` is `P_p = {u ≥ 0 : ∑ u_k / a_k = 2, C u ≤ a}`, with `C` the Gram matrix of the
`n_k` (unit diagonal, entries `≤ 0` off it). The note's claim: every vertex of `P_p` has support `{i, j}`, with
`(C u)_i = a_i` or `(C u)_j = a_j`.
-/

namespace AtlasProofs

open Finset Filter Topology
open scoped InnerProductSpace Matrix

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The section `P_p = {u ≥ 0 : ∑ u_k / a_k = 2, C u ≤ a}` of the tangent cone. -/
def coneSection (C : Matrix ι ι ℝ) (a : ι → ℝ) : Set (ι → ℝ) :=
  {u | (∀ k, 0 ≤ u k) ∧ ∑ k, u k / a k = 2 ∧ ∀ m, (C *ᵥ u) m ≤ a m}

/-- The change of coordinates. With `x = ∑ z_j n_j` and `u = -z`, `x ∈ K_p` exactly when `u ≥ 0` and
`(C u)_m ≤ (a_m / 2) ∑ u_k / a_k` for all `m`, where `C_ij = ⟪n_i, n_j⟫`. -/
theorem cone_coordinates {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (n ω : ι → E) (a : ι → ℝ) (ha : ∀ k, 0 < a k) (v : E)
    (hv : ∀ k, ⟪n k, v⟫_ℝ = 1 / a k) (hdual : ∀ j k, ⟪n j, ω k⟫_ℝ = if j = k then 1 else 0)
    (z : ι → ℝ) :
    ((∀ k, ⟪∑ j, z j • n j, ω k⟫_ℝ ≤ 0) ∧ ∀ m, ⟪∑ j, z j • n j, refl (n m) v⟫_ℝ ≤ 0) ↔
      ((∀ k, 0 ≤ -z k) ∧
        ∀ m, (Matrix.of (fun i j => ⟪n i, n j⟫_ℝ) *ᵥ (-z)) m ≤ a m / 2 * ∑ k, -z k / a k) := by
  have hω : ∀ k, ⟪∑ j, z j • n j, ω k⟫_ℝ = z k := by
    intro k
    rw [sum_inner]
    simp only [real_inner_smul_left, hdual, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq',
      Finset.mem_univ, ite_true]
  have hs : ∀ m, ⟪∑ j, z j • n j, refl (n m) v⟫_ℝ
      = ∑ j, z j / a j - 2 / a m * ∑ j, ⟪n m, n j⟫_ℝ * z j := by
    intro m
    simp only [refl, inner_sub_right, real_inner_smul_right, sum_inner, real_inner_smul_left]
    rw [real_inner_comm (n m) v, hv m]
    simp only [hv]
    rw [Finset.mul_sum]
    congr 1
    · exact Finset.sum_congr rfl fun j _ => by ring
    · refine Finset.sum_congr rfl fun j _ => ?_
      rw [real_inner_comm (n j) (n m)]
      ring
  have hC : ∀ m, (Matrix.of (fun i j => ⟪n i, n j⟫_ℝ) *ᵥ (-z)) m = -∑ j, ⟪n m, n j⟫_ℝ * z j := by
    intro m
    simp only [Matrix.mulVec, dotProduct, Matrix.of_apply, Pi.neg_apply, mul_neg,
      Finset.sum_neg_distrib]
  have hneg : ∀ m, a m / 2 * ∑ k, -z k / a k = -(a m / 2 * ∑ k, z k / a k) := by
    intro m
    simp only [neg_div, Finset.sum_neg_distrib, mul_neg]
  have hkey : ∀ m, a m / 2 * (∑ j, z j / a j - 2 / a m * ∑ j, ⟪n m, n j⟫_ℝ * z j)
      = a m / 2 * ∑ j, z j / a j - ∑ j, ⟪n m, n j⟫_ℝ * z j := by
    intro m
    have := (ha m).ne'
    field_simp
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨fun k => ?_, fun m => ?_⟩
    · have := h1 k
      rw [hω] at this
      linarith
    · have h := h2 m
      rw [hs] at h
      rw [hC, hneg]
      have hm2 : 0 < a m / 2 := by have := ha m; positivity
      have := mul_nonpos_of_nonneg_of_nonpos hm2.le h
      rw [hkey] at this
      linarith
  · rintro ⟨h1, h2⟩
    refine ⟨fun k => ?_, fun m => ?_⟩
    · rw [hω]
      linarith [h1 k]
    · have h := h2 m
      rw [hC, hneg] at h
      rw [hs]
      have hm2 : 0 < a m / 2 := by have := ha m; positivity
      have h3 : a m / 2 * (∑ j, z j / a j - 2 / a m * ∑ j, ⟪n m, n j⟫_ℝ * z j) ≤ 0 := by
        rw [hkey]
        linarith
      exact nonpos_of_mul_nonpos_right h3 hm2

omit [DecidableEq ι] in
/-- Membership in the support. -/
theorem mem_supp {u : ι → ℝ} {k : ι} : k ∈ supp u ↔ u k ≠ 0 := by
  simp [supp]

/-- No point of the section has fewer than two nonzero coordinates. -/
theorem two_le_card_supp (C : Matrix ι ι ℝ) (a : ι → ℝ) (ha : ∀ k, 0 < a k)
    (hdiag : ∀ i, C i i = 1) {u : ι → ℝ} (hu : u ∈ coneSection C a) :
    2 ≤ (supp u).card := by
  obtain ⟨hu0, hsum, hC⟩ := hu
  by_contra hlt
  push Not at hlt
  interval_cases h : (supp u).card
  · have hz : ∀ k, u k = 0 := by
      intro k
      by_contra hk
      have : k ∈ supp u := mem_supp.mpr hk
      rw [Finset.card_eq_zero.mp h] at this
      simp at this
    simp [hz] at hsum
  · obtain ⟨i, hi⟩ := Finset.card_eq_one.mp h
    have hz : ∀ k, k ≠ i → u k = 0 := by
      intro k hk
      by_contra hk'
      have : k ∈ supp u := mem_supp.mpr hk'
      rw [hi, Finset.mem_singleton] at this
      exact hk this
    have hs : ∑ k, u k / a k = u i / a i :=
      Finset.sum_eq_single i (fun k _ hk => by rw [hz k hk, zero_div]) (by simp)
    have hCi : (C *ᵥ u) i = u i := by
      simp only [Matrix.mulVec, dotProduct]
      rw [Finset.sum_eq_single i (fun k _ hk => by rw [hz k hk, mul_zero]) (by simp), hdiag, one_mul]
    have h1 := hC i
    rw [hCi] at h1
    rw [hs] at hsum
    have hai := ha i
    have : u i = 2 * a i := by
      field_simp at hsum
      linarith
    linarith

omit [DecidableEq ι] in
/-- Moving along `δ` from `u`: if `δ ≠ 0` vanishes where `u` does, keeps `∑ δ_k / a_k = 0`, and keeps every tight row,
then `u` is not an extreme point. -/
theorem not_extreme_of_perturb (C : Matrix ι ι ℝ) (a : ι → ℝ) {u δ : ι → ℝ}
    (hu : u ∈ coneSection C a) (hδ : δ ≠ 0) (hsupp : ∀ k, u k = 0 → δ k = 0)
    (hsum : ∑ k, δ k / a k = 0) (htight : ∀ m, (C *ᵥ u) m = a m → (C *ᵥ δ) m = 0) :
    u ∉ (coneSection C a).extremePoints ℝ := by
  intro hext
  obtain ⟨hu0, husum, huC⟩ := hu
  have hev : ∀ᶠ t in 𝓝[>] (0 : ℝ),
      (∀ k, t * |δ k| ≤ u k) ∧ (∀ m, t * |(C *ᵥ δ) m| ≤ a m - (C *ᵥ u) m) := by
    refine Eventually.and (eventually_all.2 fun k => ?_) (eventually_all.2 fun m => ?_)
    · rcases (hu0 k).lt_or_eq with hk | hk
      · have hlim : Tendsto (fun t : ℝ => t * |δ k|) (𝓝[>] 0) (𝓝 0) := by
          have : Tendsto (fun t : ℝ => t * |δ k|) (𝓝 0) (𝓝 (0 * |δ k|)) :=
            (continuous_id.mul continuous_const).tendsto 0
          rw [zero_mul] at this
          exact this.mono_left nhdsWithin_le_nhds
        exact (hlim.eventually (ge_mem_nhds hk))
      · filter_upwards with t
        rw [hsupp k hk.symm, abs_zero, mul_zero, ← hk]
    · rcases (huC m).lt_or_eq with hm | hm
      · have hlim : Tendsto (fun t : ℝ => t * |(C *ᵥ δ) m|) (𝓝[>] 0) (𝓝 0) := by
          have : Tendsto (fun t : ℝ => t * |(C *ᵥ δ) m|) (𝓝 0) (𝓝 (0 * |(C *ᵥ δ) m|)) :=
            (continuous_id.mul continuous_const).tendsto 0
          rw [zero_mul] at this
          exact this.mono_left nhdsWithin_le_nhds
        exact (hlim.eventually (ge_mem_nhds (sub_pos.mpr hm)))
      · filter_upwards with t
        rw [htight m hm, abs_zero, mul_zero, hm, sub_self]
  obtain ⟨t, ⟨h1, h2⟩, ht⟩ := (hev.and self_mem_nhdsWithin).exists
  have ht0 : (0 : ℝ) < t := ht
  have hmem : ∀ s : ℝ, |s| ≤ t → u + s • δ ∈ coneSection C a := by
    intro s hs
    refine ⟨fun k => ?_, ?_, fun m => ?_⟩
    · have hb : |s * δ k| ≤ t * |δ k| := by
        rw [abs_mul]
        exact mul_le_mul_of_nonneg_right hs (abs_nonneg _)
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      linarith [neg_abs_le (s * δ k), h1 k]
    · simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, add_div, Finset.sum_add_distrib,
        mul_div_assoc, ← Finset.mul_sum, hsum, mul_zero, add_zero, husum]
    · rw [Matrix.mulVec_add, Matrix.mulVec_smul]
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      have hb : |s * (C *ᵥ δ) m| ≤ t * |(C *ᵥ δ) m| := by
        rw [abs_mul]
        exact mul_le_mul_of_nonneg_right hs (abs_nonneg _)
      linarith [le_abs_self (s * (C *ᵥ δ) m), h2 m]
  have hx1 := hmem (-t) (by rw [abs_neg, abs_of_pos ht0])
  have hx2 := hmem t (by rw [abs_of_pos ht0])
  have hseg : u ∈ openSegment ℝ (u + (-t) • δ) (u + t • δ) := by
    refine ⟨1 / 2, 1 / 2, by norm_num, by norm_num, by norm_num, ?_⟩
    funext k
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    ring
  have heq := hext.2 hx1 hx2 hseg
  have : (-t) • δ = 0 := by
    have := congr_arg (fun x => x - u) heq
    simpa using this
  rcases smul_eq_zero.mp this with h | h
  · linarith
  · exact hδ h

/-- Three coordinates leave room for a nonzero vector killed by two linear forms. -/
theorem exists_kernel3 (f g : ι → ℝ) {i j k : ι} (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k) :
    ∃ δ : ι → ℝ, δ ≠ 0 ∧ (∀ l, l ≠ i → l ≠ j → l ≠ k → δ l = 0) ∧
      ∑ l, f l * δ l = 0 ∧ ∑ l, g l * δ l = 0 := by
  let M : Matrix (Fin 3) (Fin 3) ℝ := !![f i, f j, f k; g i, g j, g k; 0, 0, 0]
  have hdet : M.det = 0 := by
    simp [M, Matrix.det_fin_three]
  obtain ⟨x, hx0, hMx⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet
  have hrow : ∀ r : Fin 3, (M *ᵥ x) r = 0 := fun r => by rw [hMx]; rfl
  have r0 := hrow 0
  have r1 := hrow 1
  simp [M, Matrix.mulVec, dotProduct, Fin.sum_univ_three] at r0 r1
  refine ⟨Pi.single i (x 0) + Pi.single j (x 1) + Pi.single k (x 2), ?_, ?_, ?_, ?_⟩
  · intro h
    apply hx0
    have h0 := congr_fun h i
    have h1 := congr_fun h j
    have h2 := congr_fun h k
    simp [hij, hik, hjk, hij.symm, hik.symm, hjk.symm] at h0 h1 h2
    funext r
    fin_cases r <;> simp [h0, h1, h2]
  · intro l hli hlj hlk
    simp [hli, hlj, hlk]
  · simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib, Pi.single_apply, mul_ite, mul_zero,
      Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    linarith
  · simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib, Pi.single_apply, mul_ite, mul_zero,
      Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    linarith

/-- The vertices. Every extreme point of the section has exactly two nonzero coordinates `i ≠ j`, and
`(C u)_i = a_i` or `(C u)_j = a_j`. -/
theorem extreme_point_support (C : Matrix ι ι ℝ) (a : ι → ℝ) (ha : ∀ k, 0 < a k)
    (hdiag : ∀ i, C i i = 1) (hoff : ∀ i j, i ≠ j → C i j ≤ 0) {u : ι → ℝ}
    (hu : u ∈ (coneSection C a).extremePoints ℝ) :
    ∃ i j, i ≠ j ∧ supp u = {i, j} ∧ ((C *ᵥ u) i = a i ∨ (C *ᵥ u) j = a j) := by
  have hmem := hu.1
  obtain ⟨hu0, husum, huC⟩ := hmem
  have pos_of_mem : ∀ k, k ∈ supp u → 0 < u k := fun k hk =>
    lt_of_le_of_ne (hu0 k) (Ne.symm (mem_supp.mp hk))
  -- a tight row `m` has `u m ≥ a m`
  have tight_ge : ∀ m, (C *ᵥ u) m = a m → a m ≤ u m := by
    intro m hm
    have hle : (C *ᵥ u) m ≤ u m := by
      simp only [Matrix.mulVec, dotProduct]
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ m), hdiag, one_mul]
      have : ∑ x ∈ univ.erase m, C m x * u x ≤ 0 :=
        Finset.sum_nonpos fun k hk =>
          mul_nonpos_of_nonpos_of_nonneg (hoff m k (Finset.ne_of_mem_erase hk).symm) (hu0 k)
      linarith
    linarith
  -- rows off the support are never tight
  have off_supp : ∀ m, m ∉ supp u → (C *ᵥ u) m < a m := by
    intro m hm
    have hum : u m = 0 := by
      by_contra h
      exact hm (mem_supp.mpr h)
    have : (C *ᵥ u) m ≤ 0 := by
      simp only [Matrix.mulVec, dotProduct]
      refine Finset.sum_nonpos fun k _ => ?_
      by_cases hkm : k = m
      · rw [hkm, hum, mul_zero]
      · exact mul_nonpos_of_nonpos_of_nonneg (hoff m k (Ne.symm hkm)) (hu0 k)
    linarith [ha m]
  -- (1) at most two nonzero coordinates
  have hle : (supp u).card ≤ 2 := by
    by_contra hgt
    push Not at hgt
    obtain ⟨i, hi, j, hj, k, hk, hij, hik, hjk⟩ := Finset.two_lt_card.mp hgt
    -- two different tight rows would push `∑ u / a` above 2
    have uniq : ∀ m m', (C *ᵥ u) m = a m → (C *ᵥ u) m' = a m' → m = m' := by
      intro m m' hm hm'
      by_contra hne
      obtain ⟨l, hl, hlm, hlm'⟩ : ∃ l ∈ supp u, l ≠ m ∧ l ≠ m' := by
        by_cases h1 : i ≠ m ∧ i ≠ m'
        · exact ⟨i, hi, h1⟩
        by_cases h2 : j ≠ m ∧ j ≠ m'
        · exact ⟨j, hj, h2⟩
        refine ⟨k, hk, ?_, ?_⟩
        · intro hkm
          apply hij
          have hi' : i = m' := by
            by_contra h
            exact h1 ⟨fun him => hik (him.trans hkm.symm), h⟩
          have hj' : j = m' := by
            by_contra h
            exact h2 ⟨fun hjm => hjk (hjm.trans hkm.symm), h⟩
          rw [hi', hj']
        · intro hkm'
          apply hij
          have hi' : i = m := by
            by_contra h
            exact h1 ⟨h, fun him' => hik (him'.trans hkm'.symm)⟩
          have hj' : j = m := by
            by_contra h
            exact h2 ⟨h, fun hjm' => hjk (hjm'.trans hkm'.symm)⟩
          rw [hi', hj']
      have hsub : ({m, m', l} : Finset ι) ⊆ univ := Finset.subset_univ _
      have hle3 := Finset.sum_le_sum_of_subset_of_nonneg hsub
        (fun x _ _ => div_nonneg (hu0 x) (ha x).le)
      rw [Finset.sum_insert (by simp [hne, hlm.symm]), Finset.sum_insert (by simp [hlm'.symm]),
        Finset.sum_singleton] at hle3
      have h1 : 1 ≤ u m / a m := (one_le_div (ha m)).2 (tight_ge m hm)
      have h2 : 1 ≤ u m' / a m' := (one_le_div (ha m')).2 (tight_ge m' hm')
      have h3 : 0 < u l / a l := div_pos (pos_of_mem l hl) (ha l)
      linarith
    -- the row to keep: the tight one if there is one
    obtain ⟨r, hr⟩ : ∃ r, ∀ m, (C *ᵥ u) m = a m → m = r := by
      by_cases h : ∃ m, (C *ᵥ u) m = a m
      · obtain ⟨m0, hm0⟩ := h
        exact ⟨m0, fun m hm => uniq m m0 hm hm0⟩
      · push Not at h
        exact ⟨i, fun m hm => absurd hm (h m)⟩
    obtain ⟨δ, hδ0, hδsupp, hδsum, hδr⟩ :=
      exists_kernel3 (fun l => 1 / a l) (fun l => C r l) hij hik hjk
    refine not_extreme_of_perturb C a hu.1 hδ0 (fun l hl => ?_) ?_ (fun m hm => ?_) hu
    · have hl' : l ∉ supp u := fun h => (mem_supp.mp h) hl
      refine hδsupp l ?_ ?_ ?_
      · rintro rfl; exact hl' hi
      · rintro rfl; exact hl' hj
      · rintro rfl; exact hl' hk
    · rw [← hδsum]
      refine Finset.sum_congr rfl fun l _ => ?_
      ring
    · rw [hr m hm]
      simpa [Matrix.mulVec, dotProduct] using hδr
  -- (2) exactly two
  have hcard : (supp u).card = 2 := le_antisymm hle (two_le_card_supp C a ha hdiag hu.1)
  obtain ⟨i, j, hij, hsij⟩ := Finset.card_eq_two.mp hcard
  refine ⟨i, j, hij, hsij, ?_⟩
  -- (3) one of the two rows is tight, otherwise move along `a_i e_i - a_j e_j`
  by_contra hnot
  push Not at hnot
  have notight : ∀ m, (C *ᵥ u) m ≠ a m := by
    intro m hm
    by_cases hms : m ∈ supp u
    · rw [hsij, Finset.mem_insert, Finset.mem_singleton] at hms
      rcases hms with rfl | rfl
      · exact hnot.1 hm
      · exact hnot.2 hm
    · exact (off_supp m hms).ne hm
  refine not_extreme_of_perturb C a hu.1 (δ := Pi.single i (a i) - Pi.single j (a j)) ?_ ?_ ?_
    (fun m hm => absurd hm (notight m)) hu
  · intro h
    have := congr_fun h i
    simp [hij] at this
    linarith [ha i]
  · intro l hl
    have hl' : l ∉ supp u := fun h => (mem_supp.mp h) hl
    rw [hsij, Finset.mem_insert, Finset.mem_singleton] at hl'
    push Not at hl'
    simp [hl'.1, hl'.2]
  · simp only [Pi.sub_apply, sub_div, Finset.sum_sub_distrib, Pi.single_apply, ite_div, zero_div,
      Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    rw [div_self (ha i).ne', div_self (ha j).ne', sub_self]

omit [DecidableEq ι] in
/-- A row tight at a point of an open segment is tight at its ends. -/
theorem tight_of_openSegment {C : Matrix ι ι ℝ} {a u x y : ι → ℝ} (hx : x ∈ coneSection C a)
    (hy : y ∈ coneSection C a) (hseg : u ∈ openSegment ℝ x y) {m : ι} (hm : (C *ᵥ u) m = a m) :
    (C *ᵥ x) m = a m := by
  obtain ⟨s, t, hs, ht, hst, rfl⟩ := hseg
  rw [Matrix.mulVec_add, Matrix.mulVec_smul, Matrix.mulVec_smul] at hm
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hm
  have hxm := hx.2.2 m
  have hym := hy.2.2 m
  by_contra hne
  have hlt : (C *ᵥ x) m < a m := lt_of_le_of_ne hxm hne
  have hsplit : s * a m + t * a m = a m := by rw [← add_mul, hst, one_mul]
  linarith [mul_lt_mul_of_pos_left hlt hs, mul_le_mul_of_nonneg_left hym ht.le]

omit [DecidableEq ι] in
/-- A coordinate that vanishes at a point of an open segment vanishes at its ends. -/
theorem zero_of_openSegment {C : Matrix ι ι ℝ} {a u x y : ι → ℝ} (hx : x ∈ coneSection C a)
    (hy : y ∈ coneSection C a) (hseg : u ∈ openSegment ℝ x y) {k : ι} (hk : u k = 0) :
    x k = 0 := by
  obtain ⟨s, t, hs, ht, hst, rfl⟩ := hseg
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hk
  have hxk := hx.1 k
  have hyk := hy.1 k
  by_contra hne
  have hpos : 0 < x k := lt_of_le_of_ne hxk (Ne.symm hne)
  nlinarith [mul_pos hs hpos, mul_nonneg ht.le hyk]

/-- Control: the sign condition `C i j ≤ 0` cannot be dropped. With every off-diagonal entry `1/4` and `a = 1`,
`u = (2/3, 2/3, 2/3)` is an extreme point of the section with three nonzero coordinates. -/
theorem control_sign_needed :
    (fun _ => (2 : ℝ) / 3) ∈
        (coneSection (fun i j : Fin 3 => if i = j then (1 : ℝ) else 1 / 4) fun _ => 1).extremePoints ℝ ∧
      (supp fun _ : Fin 3 => (2 : ℝ) / 3).card = 3 := by
  have hCx : ∀ (x : Fin 3 → ℝ) (m : Fin 3),
      ((fun i j : Fin 3 => if i = j then (1 : ℝ) else 1 / 4) *ᵥ x) m
        = x m + (x 0 + x 1 + x 2 - x m) / 4 := by
    intro x m
    fin_cases m <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_three] <;> ring
  refine ⟨⟨⟨fun k => by norm_num, ?_, fun m => ?_⟩, fun x hx y hy hseg => ?_⟩, ?_⟩
  · simp
    norm_num
  · rw [hCx]
    norm_num
  · have tight : ∀ m, ((fun i j : Fin 3 => if i = j then (1 : ℝ) else 1 / 4) *ᵥ x) m = 1 := by
      intro m
      refine tight_of_openSegment hx hy hseg ?_
      rw [hCx]
      norm_num
    have h0 := tight 0
    have h1 := tight 1
    have h2 := tight 2
    rw [hCx] at h0 h1 h2
    funext k
    fin_cases k <;> simp <;> linarith
  · simp [supp]

/-- Non-vacuity: for the Gram matrix of `A_3` and `a = (1, 1, 1)`, the point `(4/3, 2/3, 0)` is an extreme point of
the section. -/
theorem example_A3 :
    ![4 / 3, 2 / 3, 0] ∈
      (coneSection !![1, -1 / 2, 0; -1 / 2, 1, -1 / 2; 0, -1 / 2, 1] fun _ : Fin 3 => (1 : ℝ)).extremePoints ℝ := by
  refine ⟨⟨fun k => ?_, ?_, fun m => ?_⟩, fun x hx y hy hseg => ?_⟩
  · fin_cases k <;> norm_num
  · simp [Fin.sum_univ_three]
    norm_num
  · fin_cases m <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_three] <;> norm_num
  · have h0 := tight_of_openSegment hx hy hseg (m := 0) (by
      simp [Matrix.mulVec, dotProduct, Fin.sum_univ_three]
      norm_num)
    have hz := zero_of_openSegment hx hy hseg (k := 2) (by simp)
    have hs := hx.2.1
    simp [Matrix.mulVec, dotProduct, Fin.sum_univ_three] at h0 hs
    funext k
    fin_cases k <;> simp <;> linarith

end AtlasProofs
