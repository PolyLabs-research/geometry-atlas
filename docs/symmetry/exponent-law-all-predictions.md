# The exponent law for every Wythoffian polytope: predictions

2026-12-14. Michael chose four directions in order; this is the second, "exponent law for every shape". Written before any code
for this step was run.

## Where the proof stands

docs/symmetry/exponent-law.md proves the exponent law under two conditions:
- **(GP)**, general position of the invariant gradients at the base corner x₀;
- **at unit weights, no accidental zero in any layer** (X2 in that file).

What is already settled:
- **Types A, B and D.** (GP) is proved for every x₀, by Vandermonde lemmas in Lean.
- **Exceptional types.** (GP) is certified exactly at the catalogue's shapes.
- **X2** is certified for the 373 catalogue shapes only. The catalogue stops at 5,000 corners. So, for example, only 2 of E8's 255
  ring sets were covered, and none of H4's shapes with three or four rings.

This step removes the corner limit for the exceptional groups and pushes the classical types as far as the stored diagrams go
(rank 9). Equal ring values and unit weights throughout, as in the catalogue.

## What will be computed

**Scope.**
- **Exceptional:** every nonempty ring set of E6 (63), E7 (127), E8 (255), F4 (15), H3 (7) and H4 (15), 482 in all.
- **Classical:** every nonempty ring set of A_r and B_r for r = 3 to 9, and of D_r for r = 4 to 9, 3,020 in all.

**Method.**
- Exact arithmetic over Q, Q(√2) or Q(√5), in the coordinates ⟨x, n_i⟩, as in scripts/exponent_law_certify.py.
- No polytope is built.
- **Witnesses for (GP).** Gradients at x₀ of orbit power sums over small orbits:
  - exceptional groups: every fundamental weight whose orbit has at most 2,500 points, and the roots;
  - A_r: the orbits of ω_1 and ω_2;
  - B_r: the orbit ±e_j and the roots;
  - D_r: ±e_j and both half-spin orbits.

  Each witness is summed over the diagram symmetries H_R that keep the ring set, so it is H-even.
- **Edges.** m_i, the number of kind-i edges at x₀, is the size of the W_J-orbit of s_ix₀, as before.
- **p\*.** As before: the eigenvector of the smallest eigenvalue of S·D, restricted to the H-fixed subspace.
- **The layer test.** As before: gcd with the characteristic polynomial, or an exact Sturm count.
- **The type-A path.** For every type-A ring set, p\* is also computed a second way, from the derivation below. It is checked
  against S·D.

**The type-A reduction (derived on paper, to be checked by Z5).**
- Let the base corner have blocks of equal coordinates, sizes μ_1, …, μ_ℓ (ℓ = |R| + 1), at equally spaced values.
- The λ₂ eigenfunctions are x ↦ Σ_i y_i φ(x_i), and φ's block values solve the generalized eigenproblem of a weighted path:
  - edge weight μ_bμ_{b+1} between blocks b and b + 1;
  - mass μ_b at block b;
  - φ is the first nontrivial eigenvector.
- Then the exponent law at unit weights says that φ has a nonzero coefficient on every discrete orthogonal polynomial of an
  H-even degree up to e_{r′}. The orthogonal polynomials are taken over the block values, weighted by the block sizes.

## Predictions

**Z1 ((GP) for the exceptional groups at equal ring values).** In all 482 ring sets the witnesses reach the largest dimension the
exponents allow, min(#{H-even exponents ≤ t}, r′), at every t ≤ e_{r′}.

**Z2 (no accidental zeros, exceptional).** In all 482, every layer e_1, …, e_{r′} carries energy at unit weights. Each new
direction is tested by gcd = 1 or an exact Sturm count. With Z1 and the theorem, the exponent law then holds for every uniform
Wythoffian polytope of E6, E7, E8, F4, H3 and H4: degree exactly e_{r′}, with energy in exactly those layers.

**Z3 (control: agreement with the catalogue).** For every catalogue shape in scope, the witness dimensions may differ, since the
witness orbits differ. But the verdicts agree with data/symmetry/exponent_law_certificates.json:
- X1 holds;
- X2 holds;
- the layers tested are the same.

**Z4 (no accidental zeros, classical, rank ≤ 9).** In all 3,020 ring sets of A, B and D, every H-even layer up to e_{r′} carries
energy at unit weights. The witnesses also reach the largest dimension, as the Vandermonde lemmas require. If they did not, the
fault would lie with the witness orbits.

**Z5 (the type-A reduction).** For every type-A ring set in scope, p\* from S·D and φ from the weighted path give the same block
values, up to scale and an added constant, to 10⁻⁹ in floating point.

## Read, not predicted

- **How near each tested layer comes to an accidental zero.** The relative size of its coefficient at μ\*.
- **Type A: the signs of φ's coefficients** on the discrete orthogonal polynomials. A fixed sign pattern would suggest a proof in
  every rank.
- **Run time per group.**

## Amendments
Allowed only before the first full run, and recorded here with their reason.
