# Stop 3 report: harmonic analysis on groups

2026-12-10. Predictions: docs/stop-03-predictions.md (commit 84aa7c3, before any code).
Verdicts: data/harmonic/judge.json, from `uv run python -m atlas.stop03.judge`.
Sources: docs/sources.md, rows 46 to 69.

## Result

15 of 15 predictions held. One of them (H4) held in substance but carried a miscount of mine:
I wrote "19 groups" where there are 20. Nothing here is new mathematics.

| | Prediction | Result |
|---|---|---|
| H1 | Number of conjugacy classes in each of 29 groups | held |
| H2 | Characters = classes; squared degrees sum to the order; every class is its own inverse | held |
| H3 | Degrees: four lists from memory, 25 groups by combinatorial rules | held |
| H4 | All characters real; whole-number tables for the crystallographic groups; a + b*phi for H3, H4, I2(5), I2(10) | held (my count of the first set was 19, it is 20) |
| H5 | Solomon's formula, with stop 1's exponents | held |
| H6 | Reflection count; Coxeter element of order h with |W|/h conjugates | held |
| H7 | Exterior powers of the reflection representation are rank + 1 different characters | held |
| L1 | 2,338 representations; Casimir of the adjoint = twice stop 2's dual Coxeter number | held |
| L2 | The strange formula | held |
| L3 | Freudenthal's weights add up to Weyl's dimension | held (921 representations, 4,622 weight rows) |
| L4 | Which representations live on which of the 72 groups | held |
| L5 | All self-dual exactly when stop 1 says -1 is in the Weyl group | held |
| P1 | Harmonic polynomials on spheres: rank count = formula = Weyl dimension | held (14 spheres, 82 rows) |
| P2 | Casimir ratio k(k + n - 1)/n | held |
| P3 | The Laplacian is onto | held |

## What was built (data/harmonic/)

Finite side, 29 groups (every finite reflection group of stop 1 with at most 400,000 elements):
- finite_groups: one row per group, with the certificates and the joins to stop 1.
- finite_classes: 500 conjugacy classes (size, element order, fixed-space dimension, a shortest word).
- finite_irreps: 500 irreducible characters (degree, indicator, which are exterior powers).
- finite_characters: 15,612 character values.

Continuous side, 31 Lie algebras:
- lie_irreps: 2,338 representations (highest weight of level up to 3): dimension, Casimir value, dual,
  class modulo roots, and the groups each lives on.
- lie_weights: 4,622 rows of weights with multiplicities, for the 921 representations of dimension up to 20,000.
- lie_summary: one row per algebra with the identities tested.

Spheres:
- sphere_harmonics: 82 rows, spheres of dimension 2 and 4 to 16, degrees 0 to 6 (0 to 4 above dimension 8).

## How each number is known

Computed here, exactly:
- Every group element as a permutation of the roots; the classes; the class-multiplication counts.
- The certificate for 24 of the 29 character tables: each row satisfies the class-algebra equations
  and has norm 1, in whole numbers or in numbers a + b*phi. This proves the rows are the irreducible characters.
- Weyl dimensions, Casimir values, Freudenthal multiplicities, the centre pairing: fractions only.

Computed here, in floating point:
- The first pass of each character table (eigenvectors), before the exact certificate.
- The 5 polygon groups with p = 7, 8, 9, 11, 12: checked to an error of 4e-14, not exactly.
- Class invariants read from matrices (fixed-space dimension, exterior-power characters).
- The rank of the Laplacian on polynomials.

Joined from stops 1 and 2: group orders, exponents, reflection counts, Coxeter numbers, the "-1" column,
dual Coxeter numbers, dimensions, the 72 group labels, the 14 sphere rows.

Borrowed theorems: see docs/sources.md rows 56 to 69.

## Limits

1. Missing groups on the finite side: B7, B8, D8, E7, E8 (too many elements for this method).
2. Five polygon tables are float-checked only (see above).
3. No source was found for H4's 34 classes, for the degree lists of E6, F4, H4, or for the degree rules
   of types B and D. They rest on the exact certificate and on two computations agreeing.
4. Continuous side: level 3 at most; weights only for dimensions up to 20,000.
5. "Lives on SO(8)" or "on SemiSpin" means: on at least one of the equivalent quotient groups.
6. Spheres only. Harmonic analysis on the other 118 symmetric spaces needs restricted roots, which stop 2 did not build.
7. Area 43 is much wider than this: non-compact groups, abelian groups and their duality, and
   homogeneous spaces in general are not touched.

## Reproduce

    uv run python -m atlas.stop03.build   # about 10 s, needs data/coxeter and data/lie
    uv run python -m atlas.stop03.judge
