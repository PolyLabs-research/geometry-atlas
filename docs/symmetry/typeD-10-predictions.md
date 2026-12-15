# Type D, stage 10: two-row lattices, multiplicity-free bottoms and the level of each label. Predictions

2026-12-15. Michael: "you continue to amaze Claude, lets carry on with the push". Stages 7 and 9 proved the order part of the lattice
law (K1) for every n. What remains is K2 (intersections are no bigger than the join's) and K3 (inclusion–exclusion). This stage
reduces both to one property of labels when ν has two rows, tests it beyond stage 6's range, and records the labels' levels. Written
before any code for this step was run.

## What is proved here (on paper, before the run)

**T (two-row bottoms are multiplicity-free).** Let ν = (a, b) with n = a + b.
- The bottom H^{(∅;ν)} has Frobenius characteristic H̃_ν[X + qY; q²] (type-B theorem, z = 0).
- For two-row μ = (a, b) and λ = (n − k, k) with k ≤ b, the Kostka number is 1. The unique tableau has charge b − k, so
  K_{λμ}(q) = q^{b−k} and K̃_{λμ}(q) = q^{n(μ)} K_{λμ}(1/q) = q^k.
- Only these λ occur, so

  Frob H^{(∅;ν)} = Σ_{k=0}^{b} q^{2k} s_{(n−k,k)}[X + qY] = Σ_k Σ_{α,β} c^{(n−k,k)}_{αβ} q^{2k+|β|} s_α(X) s_β(Y).

- For a two-row λ, every Littlewood–Richardson coefficient c^λ_{αβ} is 0 or 1. In λ/α the first row can hold only 1s, so the
  filling is fixed by β.
- A label χ^{(α;β)} in degree d comes from k = (d − |β|)/2 alone. So every label occurs at most once: the bottom is graded
  multiplicity-free.

**U (the reduction).** In a graded multiplicity-free W-module, every graded W-stable subspace is the sum of the labels
(irreducible, degree) it contains. So sums and intersections of the H^ξ are unions and intersections of label sets. Hence:
- K3 holds automatically;
- K2 holds exactly when each label's membership set M(label) = {ξ : the label lies in H^ξ} is closed under ∨;
- by K1, M(label) is closed downwards, so K2 says it is principal: M(label) = {ξ : ξ ≤ φ(label)} for one level φ(label) ∈ Ξ(ν).

So for two-row ν, **the whole lattice law is equivalent to: every label has a level.**

## Checks

| | Check | Prediction |
|---|---|---|
| V1 | the bottom is graded multiplicity-free (from the closures' characters), every two-row ν with n ≤ 12 | holds for all 36 ν |
| V2 | every label of the bottom has a level: M(label) is exactly the down-set of one orbit, every two-row ν with n ≤ 12 | holds for every label of all 36 ν |

**Domain.** ν = (a, b) with a ≥ b ≥ 1 and 2 ≤ a + b ≤ 12: 36 ν.
- n = 12 is beyond stage 6's range (n ≤ 11, |Y| ≤ 840). So is (6,6), with |Y| = 924.
- Characters are computed by traces on the closures, as in stage 8, at one prime (2^26 − 5).

**Note on V1.** It checks T and the code together. If it fails, T's argument has a gap, and that would be reported as such.

## Read, not predicted

- **R1: the level function φ.** For each label (α; β) in degree d, which orbit ξ = (λ′; μ′) is its level. It comes with
  k = (d − |β|)/2 from T. A rule for φ in terms of (α, β, k, ν) is the goal. Known from stage 8: for ν = (a, 1), a one-row label
  goes one level up or down according to k.
- **R2: the count of labels at each level,** which must equal stage 8's graded pieces, as a consistency read.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
