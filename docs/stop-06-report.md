# Stop 6 report: special functions

2026-12-10. Predictions: docs/stop-06-predictions.md (commit d69770c, before any code).
Verdicts: data/special/judge.json. Sources: docs/sources.md rows 97 to 107.

Kept small on purpose: the link from combinatorics is thin.

## Result

11 of 11 predictions held.

| | Prediction | Result |
|---|---|---|
| Q1 | Subspaces counted by brute force = Gaussian binomial at q; stop 5's point and line counts agree | held (56 counts, 16 geometries) |
| Q2 | Coefficients = partitions in a box; symmetric and unimodal | held (91 polynomials, n up to 12) |
| Q3 | q-factorial = stop 5's permutations by length | held (n = 2 to 9) |
| Q4 | q-binomial theorem and q-Vandermonde identity | held (353 identities) |
| Q5 | Cyclic sieving | held (299 cases) |
| Q6 | Matrix group sizes from the q-factorial; stop 5's 16 symmetry sizes follow | held (16 sizes also counted directly) |
| P1 | Stop 4's polynomials = a terminating hypergeometric series | held exactly (78 polynomials) |
| P2 | They satisfy the differential equation with stop 3's eigenvalue | held exactly |
| P3 | Orthogonal; the square integrates to 1 / (number of harmonics) | held exactly |
| P4 | Chebyshev on the circle, Legendre on the 2-sphere, SU(2) characters on the 3-sphere | held |
| C1 | Sphere areas; ball volume peaks in dimension 5, sphere area in 7-dimensional space | held |

## What was built (data/special/)

- gaussian_binomials (91), subspace_counts (56), q_identities (353), cyclic_sieving (299), matrix_groups (28),
  q_factorials, geometry_join.
- gegenbauer: the 78 polynomials used in stop 4, as exact fractions, with the checks.
- sphere_constants: area of the unit n-sphere and volume of the unit ball, n = 0 to 20.

## Joins to earlier stops

- Stop 5: its fields do the brute-force counting; its point, line and symmetry counts come out of the
  q-polynomials; its count of permutations by length is the q-factorial.
- Stops 3 and 4: the number of harmonics of each degree is the reciprocal of the polynomial's squared
  norm; the eigenvalue k(k+n-1) is the constant in its differential equation; the measure constant of
  stop 4 is the ratio of successive sphere areas.

## Limits

1. A narrow slice of the field: one family of orthogonal polynomials and the q-binomials. No Bessel,
   elliptic or zeta functions, and no general hypergeometric identities.
2. Brute-force subspace counts only for small cases (up to 5 dimensions over 2 elements, 3 over 7).
3. Cyclic sieving is evaluated in floating point and compared after rounding.
4. Row 105 of docs/sources.md (the norm formula) has no source; it is exact in the computation.

## Reproduce

    uv run python -m atlas.stop06.build   # under a minute; needs data/combinatorics, data/harmonic, data/summability
    uv run python -m atlas.stop06.judge
