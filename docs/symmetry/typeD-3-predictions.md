# Type D, stage 3: a rule for the half orbits. Predictions

2026-12-14. Michael: "Continue on to a stage 3". Stage 2 (docs/symmetry/typeD-2-report.md) left the map ν ↦ ξ′ open. The rule below
was read off stage 2's data and checked by hand on most of it, including the failures. T1 and T3 check it on all of stage 2 by code;
T2, T4 and T5 test it on new shapes. Written before any code for this step was run.

## The rule

For a half orbit of type ν (all coordinates nonzero, absolute values with multiplicities ν ⊢ n), let:
- Ξ(ν) = {(λ′; μ′) : λ′_i + μ′_i = ν_i for every i}, the orbits with x of Jordan type ν;
- B(ν) = 2n(ν) + ⌊n/2⌋, the top degree of the "lower half" ⊕_{|S|<n/2} x^S R_Y;
- M(ν) the set of ξ′ ∈ Ξ(ν) with b(ξ′) ≤ B(ν) and b(ξ′) as large as possible.

**H1 (n odd).**
- H1a: the top degree of R_{X_D} is max b over M(ν), and the top-degree piece is ⊕_{ξ′∈M(ν)} χ^{ξ′}, each once.
- H1b: R_{X_D} has the character of an exotic row if and only if M(ν) has one element, and then it is that row.
- *How this explains stage 2's failures.* (4,1), (5,2), (6,1), (4,2,1), (5,1,1) all have two maximizers. For (4,1) the two are (3;11)
  and (21;2), which is the reducible top seen in stage 2.

**H2 (n even).**
- *When it matches.* R_{X_D} has the character of Ind_{W(D_n)}^{W(B_n)} of some row in M(ν), up to the swap (α; β) ↔ (β; α), if
  and only if M(ν) lies in a single swap class {ξ′, swap ξ′} with ξ′ ≠ swap ξ′.
- *Very even ν.* For a very even ν, M(ν) = {(α; α)}, a single self-swapped double partition.

**H3 (very even ν).**
- The top degree of R_{X_D} is b(α; α), and the top-degree piece has dimension ½·dim χ^{(α;α)}: one of the two W(D_n)-irreducibles
  that χ^{(α;α)} splits into.
- The character of R_{X_D} is not invariant under the odd sign change τ: it differs between some D_n-class g and τgτ⁻¹.
- For the 16-cell this was done by hand: 1 + 4q + 3q², with top x₁x₂ + κx₃x₄, x₁x₃ ± …, half of χ^{(2;2)}.

## Checks

| | Check | Prediction |
|---|---|---|
| T1 | H1a and H1b in-sample: the 27 odd ring sets of stage 2 | hold for all |
| T2 | H1a and H1b out of sample: n = 7 ring sets with 210 < \|Y\| ≤ 840, and n = 9 ring sets with \|Y\| ≤ 504 (exotic rows of B9 computed mod p for this) | hold for all |
| T3 | H2 in-sample: the 20 even ring sets of stage 2 | holds for all |
| T4 | H2 out of sample: n = 8 ring sets with \|Y\| ≤ 420 | holds for all |
| T5 | H3 for every very even ring set with \|Y\| ≤ 420 and n = 4, 6, 8 | holds for all |

**How it is computed.** As in stage 2: exact, mod a prime, through the pair decomposition. Two inputs are new: B9's full graded exotic
rows, and B8's class data from Chevie. The rule (Ξ, b, M) is computed by enumerating double partitions.

## Read, not predicted

- Why the bound is B(ν). A proof would need an analogue of the antisymmetrization lemma for half orbits, which are only
  W(D_n)-stable.
- For even n, which member of a swap class matches when the two induced rows differ (stage 2: (4,1,1) matched (111;3) only).

## Amendments
Allowed only before the first full run, and recorded here with their reason.
