# Type D, stage 11: a formula for the level of a label (two rows). Predictions

2026-12-15. Michael: "you continue to amaze Claude, lets carry on with the push". Stage 10 (predictions e449961) reduced the lattice
law for two-row ν to: every label of the bottom has a level φ. Its run computes the levels. This stage registers a closed formula for
φ.
- The formula was worked by hand from stage 8's pieces for ν = (a, 1) (the family), (2,2) and (3,2).
- It was written while stage 10 was still running, before any of its levels had been read.

## The formula

**Notation.** ν = (a, b), a ≥ b ≥ 1, n = a + b. A label of the bottom is χ^{(α;β)} in degree d, where:
- α is the non-sign part and β the sign part;
- by stage 10's T, it comes from the term q^{2e} s_{(n−e,e)}[X + qY] with e = (d − |β|)/2, the label's y-degree.

Write two-row vectors as (row 1, row 2), with α = (α₁, α₂) and β = (β₁, β₂), and put t = b − e ≥ 0.

**H (the level).**

c(α, β, e) = min( (α₁, α₂ + t), (a − β₁ + t, b − β₂) ), part by part,

φ(χ^{(α;β)} in degree d) = the largest ξ = (λ′; μ′) ∈ Ξ(ν) with λ′ ≤ c.

Ξ(ν) is closed under joins and always contains the bottom, so this largest element exists.

**How to read it.**
- At the top y-degree (t = 0) it is stage 9's lemma L made sharp: the label lies in H^ξ exactly when β ⊆ μ′ and α ⊇ λ′.
- Each step down in y-degree lets one more box count towards row 2 of λ′, and towards row 1 of ν − β.

**What H gives.** If H holds, every membership set is {ξ : λ′(ξ) ≤ c}, a principal down-set. That is stage 10's V2, and with T and U,
the whole lattice law for two-row ν, in a form one could try to prove.

## Checks

| | Check | Prediction |
|---|---|---|
| W1 | H gives the computed level for every label of the 23 two-row ν with b ≥ 2 other than (2,2) and (3,2), n ≤ 12 (out of sample) | holds for every label |
| W2 | the same on the 13 in-sample ν: (a, 1) for 1 ≤ a ≤ 11, (2,2), (3,2) | holds for every label |

These are read from stage 10's output (data/symmetry/typeD10.json), once it is written. If a label has no level (V2 fails), it
counts as a failure of W1 or W2.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
