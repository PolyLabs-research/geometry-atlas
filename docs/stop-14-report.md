# Stop 14 report: commutative algebra

2026-12-10. Predictions: docs/stop-14-predictions.md (commit 61b3502, before any code).
Verdicts: data/rings/judge.json. Sources: docs/sources.md rows 231 to 243.

## Result

5 of 5 predictions held.

| | Prediction | Result |
|---|---|---|
| R1 | Invariant rings of the 12 groups: generators in the predicted degrees; one relation, in degree a + b + c - 2; all other relations its multiples | held (two prime fields, to degree 80 for the largest group) |
| R2 | Face rings: the quotient by the coordinate functions has dimensions h_j; the Lefschetz maps have full rank | held (24 shapes; Lefschetz on 23) |
| R3 | Functions on an orbit of a Weyl group grow by stop 5's counts by length | held (11 groups, up to 1,152 points) |
| R4 | Groebner bases: leading terms x1, x2^2, ..., xn^n; point counts of stop 13; X^n - YZ by elimination | held (4, 30 and 5 cases) |
| R5 | Betti numbers of face rings: simplex 1, 1; orthoplex binomial; n-gon by formula; icosahedron symmetric of length 10 starting 1, 36 | held (19 complexes) |

All five were open in the sense that each needed a new computation to come out right; R2's and R3's
outcomes are fixed by theorems, so they mainly test the rings built here against stop 5's numbers.
Most of the numbers were seen in a self-test of the tools after the predictions were committed.

## What was built (data/rings/)

- invariant_rings (12) and invariants_by_degree (372 rows): for each group and degree, the number of
  invariants, of products of generators, their rank, new generators, relations.
- face_rings (24): for each shape the h-vector, the quotient's dimensions, the Lefschetz ranks.
- orbit_functions (11): independent functions of degree at most n on an orbit.
- groebner_symmetric (4), groebner_points (30), groebner_elimination (5).
- betti_numbers (19): the full table of Betti numbers by degree for each complex.

## The pieces, in plain terms

Invariant rings. A polynomial in two variables is invariant if the group's substitutions leave it
unchanged. Going up degree by degree, each invariant is either a combination of products of earlier
ones or a new generator. For every one of the 12 groups this stops at three generators (two for the
trivial group), and the products of the three satisfy exactly one relation: the equation of the surface
singularity of stop 13.

| group order | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 20 | 24 | 120 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| generator degrees | 2, 2, 2 | 2, 3, 3 | 2, 4, 4 | 2, 5, 5 | 2, 6, 6 | 4, 4, 6 | 2, 10, 10 | 4, 6, 8 | 4, 10, 12 | 6, 8, 12 | 12, 20, 30 |
| degree of the relation | 4 | 6 | 8 | 10 | 12 | 12 | 20 | 16 | 24 | 24 | 60 |

Face rings. One variable per vertex; a product is zero unless its vertices share a face. Dividing by the
d coordinate functions leaves a finite-dimensional ring whose size in each degree is the h-vector, the
same numbers stop 5 got by counting faces. Multiplying by the sum of all variables maps degree j onto
degree d - j without loss: the algebraic reason the h-vector is symmetric and rises to the middle.

Orbits. On the 1,152 points of an orbit of the group F4 there is 1 constant function, 4 more of degree 1,
9 more of degree 2, and so on up to degree 24: the same list as the number of group elements of each
length (stop 5) and as the Betti numbers of the flag manifold (stop 10).

Groebner bases. Buchberger's algorithm turns a set of polynomial equations into a standard form from
which the solutions can be counted without finding them. Applied to stop 13's curves with the field
equations added, it returns stop 13's point counts.

Free resolutions. The Betti numbers say how many relations, relations among relations, and so on a ring
has. For face rings they come from the homology of sub-complexes (Hochster), computed with stop 10's
tools. For the icosahedron: 1, 36, 160, 327, 412, 412, 327, 160, 36, 1.

## Joins to earlier stops

- Stop 13: Molien's counts (all 12 groups), the invariant degrees, 30 point counts.
- Stop 5: h-vectors of 24 shapes; counts by length for 11 groups and for A1 to A4. Stop 10: flag manifold Betti numbers; faces from vertices; ranks mod 2.
- Stop 1: vertex coordinates of the shapes. Stop 2: Cartan matrices (the orbits). Stop 7: prime tests.

## Not predicted, read from the data

- The 600-cell's face ring, divided by its 4 coordinate functions, has dimensions 1, 116, 366, 116 in
  degrees 0 to 3 (degree 4 was not computed; the h-vector is 1, 116, 366, 116, 1).
- The reduced Groebner basis for n variables has n elements, the largest with 2, 3, 6, 10 terms for n = 2 to 5.
- The 12-gon's face ring has Betti numbers 1, 54, 320, 945, 1728, 2100, 1728, 945, 320, 54, 1.

## Limits

1. The invariants are computed over two fields with about 10^8 elements, not over the complex numbers, and
   the invariant polynomials themselves are not stored. The counts per degree carry over; that the
   generators and the relation do is expected for such primes but is not proved here.
2. Ranks for the face rings are floating point. The gap is wide: the smallest singular value kept is 5e-4
   of the largest, the largest one dropped 5e-16.
3. Orbit functions are counted modulo two primes near 10^6. Such a count can only fall short of the true
   one, and it reaches the predicted value in every degree.
4. Buchberger's algorithm is the plain one; only small ideals. Betti numbers are over the field with 2 elements.
5. Nothing here on primary decomposition, localisation, completion, integral closure or dimension theory.

## Reproduce

    uv run python -m atlas.stop14.build   # under a minute; needs data/algebraic, data/coxeter, data/topology, data/combinatorics, data/lie
    uv run python -m atlas.stop14.judge
