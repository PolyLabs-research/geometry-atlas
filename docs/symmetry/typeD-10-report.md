# Type D, stage 10: two-row lattices. Report

2026-12-15. Michael: "you continue to amaze Claude, lets carry on with the push". Predictions: docs/symmetry/typeD-10-predictions.md
(commit e449961).

**Records:**
- scripts/typeD_stage10.py: characters by traces, vectorized, with label keys as partition tuples so that parts ≥ 10 are not
  ambiguous;
- data/symmetry/typeD10.json: per ν, every label of the bottom with its y-degree, membership count, maximal orbits and level;
- data/symmetry/typeD10_run.log.
- **Cost:** 648 s on one core. (6,6) took 190 s and (7,5) 300 s.

## Result: both held

| | Check | Prediction | Result |
|---|---|---|---|
| V1 | the bottom is graded multiplicity-free, two-row ν with n ≤ 12 | holds for all 36 ν | **held**: 36 of 36 |
| V2 | every label of the bottom has a level | holds for every label | **held**: all 3,563 labels |
| R2 | (read) labels per level, against stage 8's graded pieces | (read) | agree in all 16 ν with n ≤ 8 |

## What is proved, and what follows

**T (proved).** For two-row ν = (a, b), the bottom's Frobenius characteristic is
Σ_{e=0}^{b} q^{2e} s_{(n−e,e)}[X + qY], because K̃_{(n−e,e),(a,b)}(q) = q^e. For a two-row λ, every Littlewood–Richardson
coefficient is 0 or 1. So each label χ^{(α;β)} in degree d occurs at most once, coming from e = (d − |β|)/2: the bottom is graded
multiplicity-free. V1 confirms it on all 36 ν.

**U (proved).** In a graded multiplicity-free module, every graded W-stable subspace is the sum of the labels it contains. So:
- sums and intersections of the H^ξ are unions and intersections of label sets, and K3 holds automatically;
- K2 holds exactly when every label's membership set is closed under joins, that is (with K1) when it is {ξ : ξ ≤ φ(label)}.

**Consequence.** V2 plus T and U give stage 6's whole lattice law for every two-row ν with n ≤ 12. That extends stage 6 to n = 12,
including (6,6) with |Y| = 924.
- The closures are computed without Kato's theorem.
- The reduction is a short proof.

**R1.** The levels are recorded label by label. Stage 11 tests a closed formula for them.
