# Type D, stage 16: the route rule for ν = (a, 1, 1), proved, and the lattice law for this family. Report

2026-12-15. Michael: "wow, amazing work, continue". Predictions, which contain the whole proof: docs/symmetry/typeD-16-predictions.md
(commit 021cc64). The proof was worked out on paper before any code for this stage. The checks run its model and its tables.

**Records:** scripts/typeD_stage16.py, data/symmetry/typeD16.json and typeD16_run.log (31 s on one core).

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| Z1 | the fixed-degree model equals the closures, a = 2 to 10, every orbit, k and e | every case | **held**: 4,368 of 4,368 |
| Z2 | the route rule in the model, by characters, a = 2 to 14 (n ≤ 16) | every case | **held**: 31,460 of 31,460 |
| Z3 | the proof's degree-2 tables for the repeated labels, 3 ≤ k, l ≤ 6 | every entry | **held**: 384 of 384 |
| Z4 | every label's copy levels are closed under joins, a = 2 to 14 | every label | **held**: 1,625 of 1,625 |

## Theorem

For ν = (a, 1, 1), every a, every label χ of the bottom and every orbit (t, s):

[H^{(t,s)} : χ] = min(m, R(χ; t, s)),

with R the number of routes of stage 15.

**Corollary: the lattice law for every (a, 1, 1).**
- H^η ⊆ H^ξ exactly when ξ ≤ η.
- H^ξ ∩ H^η = H^{ξ∨η}.
- Sums obey inclusion–exclusion over joins.

This is the first family beyond two rows for which the law is proved. The bottom repeats labels here, so the two-row argument could not
apply. Kato's theorem is not used.

## The proof in brief

**A model in each degree.**
- Within one y-degree, removing a sign coordinate acts as an invertible operator 1 + 2y_i ∂/∂y_i.
- So every module's piece is that operator applied to a subspace M of ordinary polynomials of degree e ≤ 3.
- M is spanned by one small polynomial per allowed triple of coordinates:
  - 1 in degree 0;
  - y_p − y_q in degree 1;
  - w_p = (y_q − y_r)(10y_p − 3y_q − 3y_r) in degree 2;
  - the Vandermonde in degree 3.
- For a D-type triple, only part of each is kept.

**The upper bound.** By Pieri's rule, each allowed triple pattern holds a label at most once, along each fitting type: one copy per
route.

**The lower bound.** For each of the bottom's fifteen label shapes, explicit highest-weight vectors show a copy along every route.
- At most m copies, and at least min(m, R).
- For the three repeated shapes (all at degree 2), two vectors are independent wherever two routes exist. For example, for
  χ = ((l);(k−1,1)) they are (−3, 10, 0) and (−3, 0, 10), in coordinates natural to the shape.

**The corollary.** The levels where a label's copy count reaches 1 and 2 are principal down-sets. This rests on one fact from the
tables: a D-route's sign coordinates are never more than one short of the best B-route's.

## What it means

- **The lattice law now holds in two infinite families:** two-row ν (stage 12) and ν = (a, 1, 1).
- **The method generalises.** The two-row proof followed labels one by one. This one follows routes, and it handles repeated labels
  through the explicit model.
- **What it needs for other shapes.** Each column of ν contributes its own harmonics, so a longer column brings bigger local
  polynomials. Several nontrivial columns mean the local pieces multiply, so the route count needs Littlewood–Richardson rather than
  Pieri.
- **The open question** is whether "min(m, R)" survives that. ν = (2,2,1) and (3,2,1) are the next data.
