# Type D, stage 13: the swap twist for two-row Jordan types, proved. Predictions

2026-12-15. Michael: "agree, continue" (to: prove the swap twist for two rows, now that the labels are explicit).

**Background.**
- Stage 8 computed the swap twist for every ν with n ≤ 8 (338 of 338 graded pieces): ch G_{ξ*}(q) = q^{|λ′|−|μ′|} (ε ⊗ ch G_ξ)(q).
  - ξ = (λ′; μ′), and ξ* = (μ′; λ′) is the swap.
  - G_ξ = H^ξ / Σ_{η covers ξ} H^η is the graded piece.
  - ε is trivial on permutations and −1 on each sign change, so ε ⊗ χ^{(α;β)} = χ^{(β;α)}.
- Stage 12 proved the level formula for two-row ν, and with it the whole lattice law.

Here the twist is proved for every two-row ν and every n, from stage 12's formula and stage 10's T and U.

**Timing, stated plainly.** The proof below was worked out on paper before any code for this stage was written. The only data seen
was the layout of data/symmetry/typeD10.json (its keys, and the first three labels of ν = (1, 1)), read to plan the checks. The
example ν = (1, 1) was worked by hand.

## Notation

- **The lattice.** ν = (a, b) with a ≥ b ≥ 1, n = a + b, d = a − b. Write ξ ∈ Ξ(ν) as λ′ = (x, y), so μ′ = (a − x, b − y). Then
  Ξ(ν) = {(x, y) : 0 ≤ y ≤ b, y ≤ x ≤ y + d}, ordered componentwise. The swap is the point reflection (x, y) ↦ (a − x, b − y). It
  reverses the order.
- **Labels.** A label is a triple L = (α; β; e): the irreducible χ^{(α;β)} of the bottom H^{(∅;ν)} at y-degree e, in degree
  |β| + 2e. Put t = b − e and u = e − α₂ − β₂.

## Statement

**Lemma 1 (the labels).** (α; β; e) is a label exactly when:
- α and β have at most two rows, and |α| + |β| = n;
- 0 ≤ e ≤ b;
- 0 ≤ u ≤ min(α₁ − α₂, β₁ − β₂).

Each label occurs once.

**Lemma 2 (the level in closed form).** L lies in H^{(x,y)} exactly when

x ≤ α₁ − u and y ≤ b − β₂ − u.

So the level of L is λ′ = (X, Y) = (min(α₁, a − β₂) − u, min(α₁, b − β₂) − u).

**Theorem (the swap twist, two rows).** For every two-row ν, every n and every ξ = (λ′; μ′) ∈ Ξ(ν):

ch G_{ξ*}(q) = q^{|λ′|−|μ′|} (ε ⊗ ch G_ξ)(q).

**Corollaries, for every two-row ν and every n.**
- **(a)** Every graded piece is multiplicity-free, even when degrees are ignored.
- **(b)** The top piece G_{(ν;∅)} is {χ^{((n−m−r, r); (m))} in degree m + 2r : r, m ≥ 0, r + m ≤ b}. The bottom piece G_{(∅;ν)} is its
  twist, χ^{((m); (n−m−r, r))} in degree n + m + 2r. This is stage 8's read R2 (its t is r here), now proved for every n.
- **(c)** dim G_{(ν;∅)} = dim G_{(∅;ν)} = 2^b·C(n, b) = 2^{n−ν₁} n!/Π ν_i!. This is stage 8's P3 for two rows.
- **(d)** For odd n, Σ_{ξ∈M(ν)} H^ξ has exactly half the bottom's dimension: 2^{n−1}·C(n, b) of 2^n·C(n, b).
  - M(ν) is stage 3's rule: the orbits with the largest |μ′| ≤ ⌊n/2⌋.
  - Stage 4's computed levelness says this sum is the half orbit's harmonics, so this is its dimension.
  - It proves the dimension half of levelness, not levelness itself.

## Proof

**Lemma 1.**
- **The source of the labels.** By T (stage 10, proved), the bottom's characteristic is Σ_{e=0}^{b} q^{2e} s_{(n−e,e)}[X + qY]. The
  coefficient of q^{|β|} s_α[X] s_β[Y] in s_{(n−e,e)}[X + qY] is the Littlewood–Richardson number c^{(n−e,e)}_{α,β}.
- **The filling.** In an LR filling of (n − e, e)/α with content β:
  - the first row holds only 1s;
  - the second row holds u 1s followed by β₂ 2s.
  So the filling is unique.
- **The conditions.** The filling exists exactly when:
  - u ≥ 0;
  - the second-row 1s sit under α's first row, that is α₂ + u ≤ α₁;
  - the lattice condition holds, that is β₂ ≤ (number of first-row 1s) = β₁ − u.

  These conditions also force α ⊆ (n − e, e).
- **Conclusion.** Different e give different degrees for the same (α; β). So each label occurs once.

**Lemma 2.**
- **Stage 12's conditions.** Stage 12's theorem says L ∈ H^ξ exactly when μ′₂ ≥ β₂, λ′₂ ≤ α₂ + t and μ′₁ ≥ β₁ − t.
- **Rewriting them.** With n = |α| + |β| and e = α₂ + β₂ + u:
  - α₂ + t = b − β₂ − u;
  - a − β₁ + t = α₁ − u.

  So the second condition is y ≤ b − β₂ − u, which implies the first, and the third is x ≤ α₁ − u.
- **The level.** Let A = α₁ − u ≥ α₂ ≥ 0 and B = b − β₂ − u = α₂ + t ≥ 0. Inside the strip Ξ(ν), the points with x ≤ A and y ≤ B have
  the largest element (min(A, B + d), min(A, B)).
  - It is in the strip.
  - Every such point has y ≤ min(A, B), since y ≤ x ≤ A.
  - Every such point has x ≤ min(A, B + d), since x ≤ y + d.

  Substituting A and B gives the formula. ∎

**Theorem.**
- **Step 1: the pieces are sets of labels.** By U and the lattice law (stage 12), H^ξ is the sum of the labels whose level is ≥ ξ. So
  G_ξ is the sum of the labels whose level is exactly ξ.
- **Step 2: the map.** For a label L = (α; β; e) with level λ′ = (X, Y), define L* = (β; α; e*) with e* = e + X + Y − |α|.
- **Step 3: L* is a label.** Put P = min(α₁, a − β₂) and Q = min(α₁, b − β₂), so X = P − u and Y = Q − u. Then
  u* = e* − α₂ − β₂ = P + Q − u − |α|. There are three cases:
  - if α₁ ≤ b − β₂, then u* = α₁ − α₂ − u;
  - if b − β₂ < α₁ ≤ a − β₂, then u* = t;
  - if α₁ > a − β₂, then u* = β₁ − β₂ − u.

  In each case 0 ≤ u* ≤ min(α₁ − α₂, β₁ − β₂) and e* ≤ b:
  - in the first case, α₁ + β₂ ≤ b ≤ n/2;
  - in the second, β₁ + α₂ = n − α₁ − β₂ ≥ b, and e* = b − u;
  - in the third, 2α₁ > 2a − 2β₂ ≥ n − 2β₂, and β₁ + α₂ < b.

  So by Lemma 1, L* is a label.
- **Step 4: the level of L\* is the swapped level.** By Lemma 2, with the roles of α and β exchanged, L* has level
  X* = min(β₁, a − α₂) − u* and Y* = min(β₁, b − α₂) − u*. Since β₁ + |α| = n − β₂:
  - min(β₁, a − α₂) + |α| = a + Q, so X + X* = a;
  - min(β₁, b − α₂) + |α| = b + P, so Y + Y* = b.

  So the level of L* is (a − X, b − Y), which is ξ*.
- **Step 5: the map is an involution.** e** = e* + X* + Y* − |β| = e + a + b − n = e.
- **Step 6: the degrees.** deg L* = |α| + 2e* = deg L + 2(X + Y) − n = deg L + |λ′| − |μ′|.
- **Conclusion.** L ↦ L* is a bijection from the labels of G_ξ onto those of G_{ξ*}. It sends χ^{(α;β)} in degree d to
  ε ⊗ χ^{(α;β)} = χ^{(β;α)} in degree d + |λ′| − |μ′|. ∎

**Corollaries.**
- **(a)** Within one level, (α; β) and X fix u, hence e.
- **(b)** Level (a, b) needs u = 0, β₂ = 0 and α₁ ≥ a. So β = (m), e = α₂ = r, and α = (n − m − r, r) with m + r ≤ b. The bottom piece is
  the twist of the top piece, with |λ′| − |μ′| = n.
- **(c)** Σ_{m=0}^{b} C(n, m) Σ_{r=0}^{b−m} f^{(n−m−r, r)} = Σ_m C(n, m) C(n − m, b − m) = 2^b C(n, b). The inner sum telescopes,
  because f^{(N−r, r)} = C(N, r) − C(N, r − 1).
- **(d)** For odd n, a > b. So every point of the strip other than the bottom has a lower neighbour with one more box in μ′, and |μ′|
  takes every value from 0 to n. Hence M(ν) is the set of orbits with |μ′| = ⌊n/2⌋. The orbits ≥ some ξ ∈ M(ν) are exactly those with
  |μ′| ≤ ⌊n/2⌋. So Σ_M H^ξ is the sum of the labels whose level has |μ′| ≤ ⌊n/2⌋. The twist pairs these, dimension for dimension,
  with the labels whose level has |μ′| ≥ ⌈n/2⌉, and the two sets together are all the labels. The bottom has dimension 2^n C(n, b),
  by T at q = 1 and the same telescoping. ∎

## Checks

| | Check | Prediction |
|---|---|---|
| Y1 | Lemma 2's closed form gives the computed level: every label of stage 10's 36 two-row ν (n ≤ 12) | holds for all 3,563 |
| Y2 | the twist on computed data: for every label of stage 10, L* is a computed label of the same bottom, in degree deg L + \|λ′\| − \|μ′\|, and its computed level is ξ*. This extends stage 8's P2 for two rows from n ≤ 8 to n ≤ 12 | holds for all 3,563 |
| Y3 | the combinatorics for every two-row ν with b ≥ 1 and n ≤ 40, independent of the closed forms. Labels come from Littlewood–Richardson numbers computed as products of two-variable Schur polynomials (the bialternant formula, not tableaux), and levels by search over Ξ(ν) using stage 12's three inequalities. Checked: (i) every count is 0 or 1 and is 1 exactly under Lemma 1's conditions; (ii) every label has a level and Lemma 2's closed form gives it; (iii) L* is a label with level ξ*, L** = L, and the degree shift is \|λ′\| − \|μ′\|; (iv) corollaries (a) to (c) in every ν, and (d) in every ν with odd n | holds for every label and every ν |
| Y4 | corollaries (a) to (d) on stage 10's computed levels: (a), (b), (c) in all 36 ν; (d) in the 15 ν with odd n ≤ 11 | (a)–(c) hold in all 36 ν; (d) in all 15 |
| C1 | control: the same map without the twist, (α; β) kept and the degree shifted by \|λ′\| − \|μ′\|, on stage 10's data | fails in all 36 ν |

## Amendments

Allowed only before the first full run, and recorded here with their reason.
