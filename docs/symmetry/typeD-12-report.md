# Type D, stage 12: the lattice law for two-row Jordan types, proved. Report

2026-12-15. Michael: "agree, go". Predictions: docs/symmetry/typeD-12-predictions.md (commit c2c4dfb). The proof below was worked
on paper before any code for this stage ran. The checks run its constructions.

**Records:**
- scripts/typeD_stage12.py;
- data/symmetry/typeD12.json and typeD12_run.log, 4 s.

## Result: all checks held

| | Check | Prediction | Result |
|---|---|---|---|
| Z1 | Step 2's construction, run explicitly (two-row ν, n ≤ 8, every label, every ξ allowed): F nonzero, in H^ξ, span exactly S^β ⊠ S^α | every case | **held**: 2,980 of 2,980, none infeasible |
| Z2 | the combinatorial facts used in Step 2, on all of stage 10's labels | all 3,563 | **held**: 3,563 of 3,563 |
| Z3 | Step 1's bound on the constituents of every type-product (two-row ν, n ≤ 6) | every product | **held**: 930 of 930 |

**Negative control (run after the checks, not registered).** For each label, its F lies in no H^η with η above its level: 0 of
2,339 such pairs. So the membership test discriminates.

## Theorem

**Setting.** Let ν = (a, b) with a ≥ b ≥ 1 and n = a + b, and let ξ = (λ′; μ′) ∈ Ξ(ν). Take a label χ^{(α;β)} of the bottom
H^{(∅;ν)} in degree |β| + 2e:
- α is the non-sign part and β the sign part;
- e is the label's y-degree, and t = b − e.

**Theorem.** The label lies in H^ξ if and only if

μ′₂ ≥ β₂,  λ′₂ ≤ α₂ + t,  μ′₁ ≥ β₁ − t.

**Corollary (with stage 10's T and U).** For every two-row ν and every n, Shoji's modules of Jordan type ν satisfy stage 6's whole
lattice law:
- H^η ⊆ H^ξ exactly when ξ ≤ η;
- H^ξ ∩ H^η = H^{ξ∨η};
- sums over any set obey inclusion–exclusion over joins.

The bottom is a direct sum of its labels. H^ξ is the sum of the labels whose bound c = (min(α₁, a − β₁ + t), min(α₂ + t, b − β₂))
lies above λ′(ξ). The proof uses neither Kato's theorem nor geometry.

## Proof

**Conventions.**
- Elements are written in the reduced form x^S g(y).
- A constituent at sign set S with |S| = k and y-degree e is S^β ⊠ S^α under S_k × S_{n−k}, with β on S.
- By T the bottom is graded multiplicity-free. So a label lies in H^ξ exactly when S^β ⊠ S^α is a constituent of the piece (k, e) of
  H^ξ.
- Every constituent of the bottom's piece (k, e) lies in the restriction of S^{(n−e,e)}, so it has at most two rows on each side.

**Step 0: products of column derivatives.**
- **The description.** f_ξ is a product of factors in disjoint variables: Δ_B for each column of μ′ and Δ_D for each column of λ′.
  The derivative closure of such a product is the tensor product of the factors' closures. So H^ξ is the W-span of products
  h = Π_F h_F, with h_F a derivative of F.
- **The factors.** For two-row ν every column has one or two boxes. In the reduced form:
  - **a μ′ pair x_i x_j (x_i² − x_j²)** has derivatives:
    - x_i x_j (y_i − y_j), called P2;
    - x_j (3y_i − y_j) and x_i (y_i − 3y_j), called S1 ("straddling");
    - (y_i − y_j), called P0;
    - and the y-free x_i x_j, x_i, x_j and 1 ("broken");
  - **a λ′ pair (x_i² − x_j²)** has (y_i − y_j), called P0′, and the y-free x_i, x_j and 1 ("broken");
  - **a μ′ singleton** gives x_i or 1, and **a λ′ singleton** gives 1.
- **Degrees.** The y-degree of a product is its number of unbroken pairs, so exactly t pairs are broken.

**Step 1: only if.**
- **Lemma (Pieri).** In m variables, take p disjoint differences, s distinct linear variables, and the remaining f variables free.
  Under S_m their product spans a quotient of Ind(S^{(p,p)} ⊠ 1 ⊠ 1) = S^{(p,p)}·h_s·h_f. The two-row constituents of that are
  (m − r, r) with p ≤ r ≤ p + min(s, f). A horizontal strip on (p, p) keeps row 2 at p, and the next strip raises it by at most the
  first strip's length.
- **The bound on one product.** Take a product h. Expanding each straddling factor (3y_out − y_in) writes h as a sum of products in
  which each straddling pair leaves a linear factor on one side only. So every two-row constituent (β, α) of span(h) has:
  - #P2 ≤ β₂ ≤ #P2 + #S1;
  - #P0 + #P0′ ≤ α₂ ≤ #P0 + #P0′ + #S1.
- **Counting pairs.** μ′₂ = #P2 + #S1 + #P0 + (broken μ′ pairs) and λ′₂ = #P0′ + (broken λ′ pairs). At most t pairs are broken.
  - μ′₂ ≥ #P2 + #S1 ≥ β₂.
  - λ′₂ ≤ #P0′ + t ≤ α₂ + t.
  - β₁ = k − β₂ ≤ k − #P2. Here k counts the coordinates in S: 2·#P2 + #S1 + 2·(broken μ′ pairs inside S) + (broken pairs with one
    coordinate in S) + (μ′ singletons in S). Subtracting μ′₁ = μ′₂ + (μ′ singletons) gives
    β₁ − μ′₁ ≤ (broken μ′ pairs inside S) + (broken λ′ pairs with one coordinate in S) ≤ t.
- **Conclusion.** H^ξ's piece is the sum of the spans of such products, transported to S by W. So its constituents satisfy the three
  inequalities. ∎ (only if)
- **The fourth inequality is redundant.** λ′₁ ≤ α₁ follows: α₁ = n − α₂ − β₁ − β₂ ≥ n − α₂ − β₂ − μ′₁ − t = λ′₁ + (e − α₂ − β₂) ≥
  λ′₁.

**Step 2: if.**
- **Two facts about bottom labels (Z2).**
  - **Where the label comes from.** By T a label comes from s_{(n−e,e)}[X + qY]. So β is the content of a Littlewood–Richardson
    filling of (n − e, e)/α. Let u = e − α₂ − β₂ ≥ 0 be the number of 1s in its second row.
  - **u ≤ α₁ − α₂.** Those 1s must sit under α's first row, so α₂ + u ≤ α₁.
  - **u ≤ β₁ − β₂.** Each 2 in the second row needs an earlier 1 in the first row, so β₂ ≤ n − e − α₁ = β₁ − u.
- **The product.** Given the three inequalities, choose a product h with:
  - β₂ μ′ pairs as P2;
  - D = max(0, α₂ − λ′₂) μ′ pairs giving differences outside S: x of them as P0 and x′ as S1, with x ≤ slack and
    x′ ≤ β₁ − β₂ − u, where slack = |μ′| + λ′₂ − |β| − α₂ − u;
  - α₂ − D λ′ pairs as P0′;
  - u further μ′ pairs as S1;
  - the remaining pairs broken, and the μ′ singletons placed, so that exactly β₁ − β₂ coordinates of S are free.
- **The counts are consistent.**
  - From λ′₂ ≤ α₂ + t: β₂ + u ≤ μ′₂. With α₂ + β₂ + u = e ≤ b, also β₂ + D + u ≤ μ′₂.
  - From μ′₁ ≥ β₁ − t: slack ≥ 0. And D ≤ slack + (β₁ − β₂ − u), which reduces to 2e ≤ μ′₁ + μ′₂ + 2λ′₂, true because e ≤ b and
    μ′₁ ≥ μ′₂.
  - The free coordinates outside S number α₁ − α₂ ≥ u, which also leaves partners for the x′ resolutions.
- **The polynomial.** Using only permutations inside S and inside its complement, which keep H^ξ's piece:
  - antisymmetrize each of the x′ resolved straddling factors against a free outside coordinate g, giving
    (3y_o − y_i) − (3y_g − y_i) = 3(y_o − y_g), a difference outside S;
  - symmetrize the remaining u straddling factors over the free coordinates on each side, giving
    Σ_j C(u, j) 3^j (−1)^{u−j} e_j(pool_out) e_{u−j}(pool_S) / (C(m_out, j) C(m_S, u − j)), which is nonzero.
- **Its span.** The result F = (β₂ differences in S) × (α₂ differences outside S) × (a polynomial symmetric in each pool) is nonzero
  and lies in H^ξ. Its span is a quotient of Ind(S^{(β₂,β₂)} ⊠ 1) ⊠ Ind(S^{(α₂,α₂)} ⊠ 1). The only constituent of that with at most
  two rows on each side is ((k − β₂, β₂), (n − k − α₂, α₂)) = (β, α).
- **Conclusion.** H^ξ lies in the bottom, so its constituents have at most two rows, and span(F) = S^β ⊠ S^α. The label lies in
  H^ξ. ∎ (if)

## What it means

**For two-row Jordan types, the lattice of Shoji's modules is now fully understood, for every n.**
- The bottom is a direct sum of labels.
- A label sits in exactly the H^ξ below its level.
- So the H^ξ form a distributive lattice of subspaces, with joins of orbits giving intersections and inclusion–exclusion for sums.
  This is stage 6's law, stage 11's formula, and the adapted basis stage 6 asked for: the labels.

**How it fits with the earlier proofs.**
- **Stage 9's lemma.** Its top y-degree case (t = 0) is now sharp in both directions.
- **Stage 7's identity** gives the order part of the law for every ν. Here the order part follows again, for two rows, from the
  formula.

**Still open:**
- **Beyond two rows.** The bottom is not multiplicity-free in general (stage 8), so labels cannot carry the law alone. Steps 0 and
  1 generalize: column-derivative products and Pieri bounds. Step 2 would need to separate repeated labels.
- **The swap twist (stage 8, computed)** and the half-orbit results (stages 3 to 5, computed). For two-row ν they now rest on an
  explicit structure, and could be derived from it.
