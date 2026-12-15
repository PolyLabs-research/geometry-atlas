# Type D, stage 11: a formula for the level of a label (two rows). Report

2026-12-15. Michael: "you continue to amaze Claude, lets carry on with the push". Predictions: docs/symmetry/typeD-11-predictions.md
(commit a74e847).

**Records:** scripts/typeD_stage11.py, data/symmetry/typeD11.json, typeD11_run.log.

**Timing, stated plainly.** The formula was worked by hand from stage 8's pieces for ν = (a, 1), (2,2) and (3,2). Its predictions
were committed seconds after stage 10's run had ended: the command that committed them saw that the output file existed. None of
stage 10's levels had been read when they were committed.

## Result: the formula held on every label

| | Check | Prediction | Result |
|---|---|---|---|
| W1 | the formula gives the computed level, out of sample (23 ν with b ≥ 2, n ≤ 12) | every label | **held**: 3,227 of 3,227 |
| W2 | the same, in sample ((a, 1) for a ≤ 11, (2,2), (3,2)) | every label | **held**: 336 of 336 |

## The formula

**Notation.** For ν = (a, b), take a label χ^{(α;β)} of the bottom in degree d.
- α is the non-sign part and β the sign part.
- e = (d − |β|)/2 is its y-degree, and t = b − e.

**The level.** Put

c = ( min(α₁, a − β₁ + t), min(α₂ + t, b − β₂) ).

Then the label lies in H^ξ exactly when λ′(ξ) ≤ c, part by part. So its level is the largest such ξ.

**How to read it.**
- At the top y-degree (t = 0) the condition is λ′ ⊆ α and μ′ ⊇ β. That is stage 9's lemma L, and it is sharp.
- Each step down in y-degree, which breaks one two-box column of the root product, relaxes the bound by one box: in row 2 of λ′, and
  in row 1 of ν − β.

## What it means

**For two-row ν the lattice has an explicit adapted structure, for n ≤ 12.**
- The bottom splits into its labels, each one irreducible copy.
- Each H^ξ is the sum of the labels whose bound c(label) lies above λ′(ξ).

So the open part of the lattice law for two rows has become one concrete statement to prove for all n: label ∈ H^ξ if and only if
λ′(ξ) ≤ c(label).

**Two directions, two routes.**
- **"Only if"** should follow from a refined lemma L that tracks rows. At y-degree e the root product has lost t of its b two-box
  columns. Each lost column moves one coordinate into the sign set.
- **"If"** needs each label to be exhibited in the module of its level. Explicit elements could do it, or Kato's theorem with a
  formula for the exotic rows of two-row Jordan type.

**Beyond two rows** the bottom is not multiplicity-free in general (stage 8), so labels alone cannot carry the law. An adapted basis
would have to split repeated labels.

## Update (stage 12, 2026-12-15)

The formula is proved for every n (typeD-12-report.md). Its fourth inequality, λ′₁ ≤ α₁, is implied by the other three. With stage
10's reduction, this proves the whole lattice law for two-row Jordan types.
