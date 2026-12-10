# Stop 2 report: Lie groups, entered through root systems

2026-12-10. Predictions: docs/stop-02-predictions.md (commit b6319e8, before any code).
Verdicts: data/lie/judge.json, from `uv run python -m atlas.stop02.judge`.

## Result

17 of 17 predictions held. As in stop 1, this is known mathematics rebuilt from a search and
then checked; the new content is the tables and the joins back to stop 1.

| | Prediction | Result |
|---|---|---|
| C1 | Finite types per rank 1 to 9: 1, 3, 3, 5, 4, 5, 5, 5, 4 | held |
| C2 | Affine types per number of nodes 2 to 9: 2, 6, 6, 9, 7, 8, 8, 8, each rebuilt from a root system | held (54 of 54) |
| C3 | Every matrix maps onto a stop-1 group, and every stop-1 group with labels 3, 4, 6 is reached | held (87 matrices, 58 groups) |
| R1 | Root counts; roots = 2 x stop-1 reflections | held (31 types, 1,862 roots) |
| R2 | Dimensions (78, 133, 248, 52, 14 and the families) | held |
| R3 | Coxeter and dual Coxeter numbers | held |
| R4 | Exponents from root heights = stop-1 exponents | held |
| R5 | Stop-1 group order = rank! x product of marks x determinant | held |
| R6 | Centres | held |
| F1 | 161 fundamental representation dimensions; adjoint by Weyl's formula | held |
| F2 | Dimension = stop-1 vertex count in exactly the 67 expected cases, larger otherwise | held |
| K1 | 72 compact connected groups | held |
| S1 | The table of twisted diagrams passes two consistency tests | held (23 diagrams; see note 1) |
| S2 | 132 real forms, with the expected count per type | held |
| S3 | The 12 exceptional symmetric spaces | held |
| S4 | Spheres and hyperbolic spaces once each in dimensions 2 and 4 to 16 | held |
| S5 | Smallest fixed subalgebra = number of positive roots, attained once per type | held |

## What was built (data/lie/)

- cartan: 89 rows. 35 finite types (rank 1 to 9) and 54 affine types (2 to 9 nodes).
- algebras: the 31 simple Lie algebras of rank 1 to 8, with their joins to stop 1.
- roots: all 1,862 roots, as whole-number vectors.
- fundamental_reps: 161 dimensions, each beside the vertex count of the matching stop-1 polytope.
- compact_groups: 72 groups.
- real_forms: 132 rows. Each is one non-compact real form, and so one pair of symmetric spaces
  (a curved one and its compact twin). 44 are Hermitian; 14 are the sphere / hyperbolic space pairs.

## The search

242,077,064 generalised Cartan matrices were considered (every way of adding one node to a finite
type, with every pair of entries whose 2x2 minor is not negative). 232,007,706 were rejected at once
because a pair of entries gave a zero 2x2 minor. The other 10,069,358 were tested by one determinant.
184 passed, and all 184 then passed the exact test on every principal minor: 95 finite, 89 affine,
which fall into 35 and 54 classes. Unlike stop 1, this search has no cap on the labels.

Not predicted: the single determinant decided every case. The exact minor test never rejected anything.

## How each number is known

Computed here, exactly (whole numbers and fractions only):
- The search survivors' minors; all roots; highest roots, marks, comarks; Weyl's formula;
  the centre as an explicit group, its subgroups and the diagram symmetries; the affine matrices.

Joined from stop 1 (a different code path):
- Reflection counts, exponents, group orders, polytope vertex counts, Coxeter diagrams.

Borrowed from the literature (from memory), tested only through the numbers above:
- A Cartan matrix of finite type gives a simple Lie algebra, and conversely (Serre).
- Weyl's dimension formula. Centre = weights modulo roots.
- Compact groups of a type = subgroups of the centre up to automorphism.
- Kac's rule for automorphisms of order 2, and Cartan's link from those to real forms.
- Cohomology of a compact group is generated in degrees 2d - 1 (Hopf). Only the sum is tested.
- Group and diagram names are labels.

Checked against sources on 2026-12-10: see docs/sources.md (rows 28 to 45). The real-forms table now
matches Wikipedia's classification table row by row, which answers limit 2 below.

## Limits

1. Note on S1. The first judge run reported 17 of 17, but S1 had run on 0 rows: the columns for the
   twisted diagrams had been dropped when the table was written (the writer took its columns from
   the first row). I rebuilt the table with a fixed schema and made the judge fail an empty check.
   S1 then held on 23 of 23 diagrams.
2. The real-forms table rests on two borrowed theorems, and the expected counts are also from memory.
   Their agreement is weaker evidence than a second computation would be. S4 and S5 are the only
   tests of that table that do not come from the same memory.
3. Not in this slice: the real rank and restricted roots of each real form; names of the classical
   real forms; the complex groups seen as real ones; groups that are not simple (products, tori);
   non-compact groups' centres and fundamental groups; representations beyond the fundamental ones;
   Cartan matrices of indefinite type; ranks above 8 (the families go on).
4. MSC area 22 is "Topological groups, Lie groups". This covers the simple Lie part only. Locally
   compact groups, p-adic groups and the rest are not touched.

## Reproduce

    uv run python -m atlas.stop02.build   # about 2 s, needs data/coxeter from stop 1
    uv run python -m atlas.stop02.judge
