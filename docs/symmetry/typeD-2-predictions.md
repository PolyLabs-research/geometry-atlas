# Type D, stage 2: the characters of the half orbits. Predictions

2026-12-14. Michael: "D stage 2". Stage 1 (docs/symmetry/typeD-report.md): a W(D_n)-orbit without a zero coordinate is half of a
W(B_n)-orbit (fixed product of signs), and its ring splits over complementary sign patterns {S, S^c}. Written before any code for
this step was run.

## What will be proved in the report

**S1 (n odd: the ring is a W(B_n)-module).**
- *The parities.* In the pair {S, S^c}, an element x^S a(y) + x^{S^c} b(y) has its two parts in degrees |S| + 2 deg a and
  n − |S| + 2 deg b, of different parity when n is odd. So every top-degree part lies in one component.
- *The two halves agree.* The other half orbit τX_D (τ an odd sign change) differs from X_D only in the sign of the constant
  c = x₁⋯x_n, which changes nothing here. So gr I(τX_D) = gr I(X_D), the ideal is W(B_n)-stable, and R_{X_D} = ⊕_S x^S Q_S with each
  Q_S a quotient of type A's ring R_Y.
- *n even.* This can fail. For the 16-cell (D4:0010) the middle pairs give tops x^S − κx^{S^c} with κ ∝ c, by hand.

**S2 (the demicubes, n odd).**
- *The ring.* R_{X_D} is spanned by the squarefree monomials x^S with |S| < n/2 (stage 1), and it equals Shoji's module
  R^{ξ′}, ξ′ = ((⌈n/2⌉); (⌊n/2⌋)).
- *Why.* V^{ξ′} is the span of the products of ⌊n/2⌋ coordinates. Its derivative closure is the span of the x^S with |S| ≤ ⌊n/2⌋,
  and gr I(X_D) contains every x_i² and every x^T with |T| > n/2.
- *Its character.* Σ_{k<n/2} q^k χ^{((n−k);(k))}, the lower half of the cube, which by Kato's theorem is the exotic row ξ′.

## Checks

| | Check | Prediction |
|---|---|---|
| E1 | the demicubes for n = 3, 5, 7: the computed graded W(B_n)-character equals Σ_{k<n/2} q^k χ^{((n−k);(k))} and equals Chevie's exotic row ((⌈n/2⌉); (⌊n/2⌋)) | holds |
| E2 | n even: for D4:0010 the pair pieces have mixed tops, so the ideal is not W(B_4)-stable | holds |

**How E2 is computed.** Mixing means the images of x^S·(degree e₁) and x^{S^c}·(degree e₂) in some graded piece intersect.

## Read, not predicted

- **R1, n odd** (every ring set with n = 3 or 5, and those with n = 7 and at most 210 squared points). The graded W(B_n)-character of
  R_{X_D}, and whether it equals an exotic row K̃_{·,ξ′} for some ξ′. If so, is there a rule for ξ′ in terms of ν, as the block
  rule is for type B?
- **R2, n even** (4 and 6, all 20 ring sets).
  - Which ring sets mix.
  - The W(D_n)-character up to the swap (α; β) ↔ (β; α), as the multiplicities of Ind from W(D_n) to W(B_n). Split characters
    are summed.
  - Whether these equal the induced exotic rows K̃_{(α;β),ξ′} + K̃_{(β;α),ξ′} for some ξ′.

**How R1 and R2 are computed.** Exactly modulo a prime on the squared points Y, through the pair decomposition.
- *Traces.* For g ∈ W(D_n) fixing a pair, the trace is taken on the pair's filtration.
- *A pair kept.* σS = S acts by ε^S·σ.
- *A middle pair swapped.* σS = S^c acts by ε^S·(y_S/c)·σ.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
