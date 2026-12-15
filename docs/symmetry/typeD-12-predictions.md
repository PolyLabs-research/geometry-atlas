# Type D, stage 12: a proof of the lattice law for two-row Jordan types. Predictions

2026-12-15. Michael: "agree, go". Stage 11 (docs/symmetry/typeD-11-report.md) found a closed formula for the level of every label
when ν = (a, b), held on 3,563 labels up to n = 12. Here it is proved for every n. With stage 10's T and U, that proves stage 6's
lattice law (K2 and K3) for every two-row ν. The proof was worked on paper before any code for this step was run. The checks run
its constructions explicitly.

## Statement

**Theorem.** Let ν = (a, b), ξ = (λ′; μ′) ∈ Ξ(ν), and let χ^{(α;β)} be a label of the bottom in degree |β| + 2e, with α the
non-sign part, β the sign part and t = b − e. The label lies in H^ξ if and only if

μ′₂ ≥ β₂,  λ′₂ ≤ α₂ + t,  μ′₁ ≥ β₁ − t.

Stage 11's fourth inequality, λ′₁ ≤ α₁, follows from the third. With T and U this gives K2 and K3, the whole lattice law, for every
two-row ν and every n, without Kato's theorem.

## The proof (outline; the report writes it out)

**Step 0: products of column derivatives.** f_ξ is a product of factors in disjoint variables, one per column. So H^ξ is the W-span
of products with one derivative per factor. In the reduced form x^S g(y):
- **a μ′ pair x_i x_j (x_i² − x_j²)** contributes one of:
  - x_i x_j (y_i − y_j): both coordinates in S, a difference ("P2");
  - x_j (3y_i − y_j): one in S, a straddling factor ("S1");
  - (y_i − y_j): both out of S ("P0");
  - or no y at all ("broken": x_i x_j, x_i, or 1);
- **a λ′ pair (x_i² − x_j²)** contributes (y_i − y_j) with both out ("P0′"), or is broken (x_i or 1);
- **singletons** contribute x_i or 1.

The y-degree e is the number of unbroken pairs, so t pairs are broken.

**Step 1: only if.**
- **The bound.** By the Pieri rule, the S_m-span of (p disjoint differences) × (s linear factors) × (free variables) has only
  two-row constituents (m − r, r) with p ≤ r ≤ p + s.
- **The expansion.** Expanding the straddling factors bounds the constituent (β on S, α on S^c) of any product: β₂ ≤ #P2 + #S1 and
  #P2 ≤ β₂ on the sign side; #P0 + #P0′ ≤ α₂ ≤ #P0 + #P0′ + #S1 on the other side.
- **Counting pairs.** Counting pairs by kind (μ′₂ = μ′ pairs, λ′₂ = λ′ pairs, at most t broken) turns these into the three
  inequalities.

**Step 2: if.**
- **Choosing the product.** Given the inequalities, choose a product with β₂ P2 pairs and α₂ differences outside S. The outside
  differences come from P0′, P0, or S1 factors antisymmetrized against a free coordinate outside S. Add u = e − α₂ − β₂ further S1
  factors, left unresolved, and fill the rest with broken pairs and singletons so that |S| = |β|.
- **Symmetrizing.** Symmetrize the unresolved factors over the free coordinates on each side. The result F is
  (Specht polynomial of shape β) × (Specht polynomial of shape α) × (a polynomial symmetric in each pool), and it is nonzero.
- **The span.** Every constituent of the bottom has at most two rows on each side. The only two-row constituent F's span can have
  is (β, α). So span(F) = S^β ⊠ S^α, and the label lies in H^ξ.
- **The counts work out.** That rests on two facts from the Littlewood–Richardson lattice condition: u ≤ β₁ − β₂ and u ≤ α₁ − α₂.

## Checks

| | Check | Prediction |
|---|---|---|
| Z1 | Step 2's construction, run explicitly: for every label of every two-row ν with n ≤ 8, and every ξ with λ′(ξ) ≤ c(label), the polynomial F is nonzero, lies in H^ξ (membership in the closures), and its S_k × S_{n−k}-span is exactly S^β ⊠ S^α | holds in every case |
| Z2 | the combinatorial facts Step 2 uses, for every label of stage 10 (n ≤ 12): α₂ + β₂ ≤ e, u ≤ β₁ − β₂, u ≤ α₁ − α₂, and λ′₁ ≤ α₁ follows from the other inequalities | hold for all 3,563 labels |
| Z3 | Step 1's bound on the constituents of type-product spans, on every type-product of every ξ for two-row ν with n ≤ 6 | holds for every product |

## Amendments

Allowed only before the first full run, and recorded here with their reason.
