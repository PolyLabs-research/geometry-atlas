# The ladder, stage 3: the late copies and Springer theory. Predictions

2026-12-14. Michael: "Agree go", choosing option 1 of the stage-2 report. Written before any stage-3 code was run.

Stage 2 (docs/symmetry/ladder2-report.md) found two things:
- Every copy of a representation on the corners sits at one of its fake degrees, never early (2,438 of 2,438).
- The copies are not always the first fake degrees: 240 tests had late copies, 124 of them in type A.

This stage tests whether a known theory predicts the late copies exactly in type A.

## The theory

Write a type-A shape as an orbit of S_n.
- Its base corner has coordinates whose repeated values come in blocks of sizes given by a partition μ.
- Ringed nodes r₁ < … < r_k of A_{n−1} give blocks r₁, r₂ − r₁, …, n − r_k, and μ is these sizes sorted.

Garsia and Procesi (Adv. Math. 94, 1992), with Tanisaki and De Concini–Procesi:
- Grading the functions on this orbit by polynomial degree (the "orbit harmonics") gives the ring R_μ, the cohomology of a
  Springer fibre.
- Its graded character is Σ_λ K̃_{λμ}(q)·s_λ, where K̃_{λμ}(q) = q^{n(μ)} K_{λμ}(1/q) is the cocharge Kostka–Foulkes polynomial.

Here:
- K_{λμ}(q) = Σ q^{charge(T)}, the sum running over the semistandard tableaux T of shape λ and content μ (Lascoux and
  Schützenberger's charge);
- n(μ) = Σ (i − 1)·μ_i.

Our layer k is the degree-k part of the orbit harmonics. So the theory predicts: the representation λ occurs in layer k exactly
[q^k] K̃_{λμ}(q) times.
- For μ = (1ⁿ) the polynomial K̃ is the fake-degree polynomial, so stage 2's rule is the regular case.
- For other μ, K̃ need not be the first terms of the fake degrees: those are the late copies.

## What is measured

- **Shapes.** All 155 type-A shapes of the stage-1 catalogue (A3–A8, n = 4 to 9). This includes the 43 A8 shapes that stage 2
  left out: the group is S_n acting by permuting coordinates, so there is no group to enumerate.
- **Corners.** The distinct permutations of the base corner x₀ with x₀_j = #{i ∈ R : i ≥ j}.
  - They are projected to the hyperplane of coordinate sum zero and scaled to the unit sphere.
  - Layers come from scripts/ladder_data.py, with the same caps as stage 1.
- **Characters.**
  - Each layer's character is taken at one permutation of each cycle type.
  - The S_n character table comes from the Murnaghan–Nakayama rule, and the class sizes are n!/z_ν.
  - Multiplicities are class sums, which must be within 10⁻⁶ of integers.
- **Kostka–Foulkes polynomials.**
  - Tableaux are enumerated as chains of horizontal strips.
  - Charge is computed on the reading word (rows from bottom to top, each left to right) by standard-subword extraction.
  - The index rises by one when r+1 stands to the right of r.

## Predictions

**K1 (control).**
- (a) For every λ ⊢ n, n = 4 to 9, the fake degrees from Molien's formula (as in stage 2) equal the coefficients of
  K̃_{λ,(1ⁿ)}(q). This tests the charge and character code against an independent route.
- (b) In every saturated shape, the total multiplicity of every λ on the corners is the Kostka number K_{λμ}(1) (Young's rule).
- (c) The layer dimensions equal stage 1's.

Held if all three hold everywhere.

**K2 (Garsia–Procesi: where every copy sits).** In all 155 shapes, for every λ ⊢ n and every computed layer k, λ occurs in layer
k exactly [q^k] K̃_{λμ}(q) times.
- Unsaturated shapes are compared up to their top computed layer.
- In particular, every one of stage 2's 124 type-A late copies must come out of these coefficients.
- Held if every (shape, λ, k) matches.

## Read, not predicted
- For which (λ, μ) the coefficients of K̃_{λμ} differ from the first fake degrees, which is when copies come late, and whether a
  simple rule describes them.
- The 116 late copies outside type A (B, D, E6, F4, H4). Their theory is Springer theory with Green functions (Lusztig–Shoji),
  and for H4 there is none. They are left for later.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
