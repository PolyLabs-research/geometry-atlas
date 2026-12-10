# Stop 15 report: associative rings and algebras

2026-12-10. Predictions: docs/stop-15-predictions.md (commit df5f342, before any code).
Verdicts: data/noncommutative/judge.json. Sources: docs/sources.md rows 244 to 259.

## Result

5 of 5 predictions held, one of them only after a correction to the build that is described below.

| | Prediction | Result |
|---|---|---|
| N1 | Group algebras of the 12 groups: orthogonal idempotents, blocks of dimension d^2, the counts of real / complex / quaternionic representations | held |
| N2 | Icosians: rank 8, closed, 120 of norm 1, trace form 625, the lattice E8; Hurwitz: rank 4, 24 of norm 1, trace form -4, the lattice D4 | held (see the correction) |
| N3 | Clifford algebras, 0 to 10 generators, both signs: dimension of the commuting algebra and of the span | held (22 algebras) |
| N4 | Hecke relations at q = 2, 3, 5, 7; Kazhdan-Lusztig polynomials: 1 for dihedral groups, 6 pairs with 1 + q in S4, 6 / 22 / 88 elements = pattern avoiders | held |
| N5 | Quaternion algebras over Q: an even number of bad places; a rational point on the conic exactly when there is none | held (153 pairs) |

The correction. The first build returned -64 for the determinant of the trace form of Hurwitz's
quaternions, against a predicted -4. The build had used the icosians' form (reduced trace followed by
the trace of Q(sqrt 5)) for a ring whose coordinates are rational; on rational numbers that second trace
is doubling, and 2^4 x (-4) = -64. The form was changed to the reduced trace alone, which is the trace
form of a ring over the whole numbers, and gives -4. The prediction was not touched. This is a
change made after seeing a result, so it is recorded here and in docs/sources.md (imprecision 8).

A second correction came before any code: my proposal for this stop said the invertible icosians are
exactly the 120 vertices. They are the elements of norm 1; the golden ratio is in the ring and invertible.

## What was built (data/noncommutative/)

- group_algebras (12) and group_algebra_blocks (66 rows); reflection_group_algebras (29).
- quaternion_orders (2) with bases and Gram matrices; e8_from_icosians (240 rows).
- clifford_algebras (22). hecke_algebras (10). kazhdan_lusztig (8) and kazhdan_lusztig_s4 (6 rows).
- quaternion_algebras (153 rows: the bad places and a solution of the conic where there is one).

## The pieces, in plain terms

Group algebras. Formal sums of group elements can be added and multiplied. The algebra falls apart into
blocks, one per representation, each a full matrix algebra. Over the real numbers the blocks are matrices
over R, C or the quaternions H, and a single number per representation says which. For the 600-cell's group:

    R + M3(R) + M3(R) + M4(R) + M5(R) + H + H + M2(H) + M3(H)     (dimensions 1 + 9 + 9 + 16 + 25 + 4 + 4 + 16 + 36 = 120)

Rings of quaternions. The whole-number combinations of the 120 vertices form a ring of rank 8. Measured
in the usual way its elements of length 1 are the 120. Measured by counting a + b sqrt 5 as a + b, it
is the E8 lattice: 240 shortest vectors (the 120 and their multiples by (1 - sqrt 5)/2), then 2,160, with
stop 2's Cartan matrix on a set of simple roots. The 24 vertices with rational coordinates give
Hurwitz's quaternions and the lattice D4.

Clifford algebras. Stop 9's matrices for n anticommuting square roots of -1 (or +1) span a matrix
algebra over R, C or H, in a pattern that repeats with period 8:

| n | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| squares -1 | R | C | H | H twice | M2(H) | M4(C) | M8(R) | M8(R) twice | M16(R) | M16(C) | M16(H) |
| squares +1 | R | R twice | M2(R) | M2(C) | M2(H) | M2(H) twice | M4(H) | M8(C) | M16(R) | M16(R) twice | M32(R) |

Hecke algebras deform the group algebra of a reflection group by a number q. The Kazhdan-Lusztig
polynomials come out of a change of basis in them. For the symmetric group on 4 letters they are 1 except
for 6 pairs, all under the permutations 3412 and 4231; these are the two permutations whose Schubert
varieties (stop 10's flag manifold cells, closed up) have singular points.

Quaternion algebras over the rationals. For numbers a, b the algebra with i^2 = a, j^2 = b, ij = -ji is
either 2 by 2 matrices or a division ring; which, is decided prime by prime, and the number of bad places
is always even.

## Joins to earlier stops

- Stop 13: the character-table routine; stop 10: the 12 subgroups. Stop 3: degrees and indicators of 29 reflection groups.
- Stop 2: Cartan matrices of E8 and D4, root counts 240 and 24. Stop 7: the short-vector routine and the shells 240, 2,160 of E8 and 24 of D4.
- Stop 9: the Clifford modules for both signs (stop 8's sizes). Stop 14: rank and nullspace modulo a prime.
- Stop 1: the Coxeter matrices of 9 groups; stop 5: the counts by length (the Hecke table stores them again).

## Not predicted, read from the data

- Kazhdan-Lusztig polynomials other than 1: 394 of 3,781 pairs in S5 (largest value at q = 1: 4), 106 of 847 in B3
  (3), 2,038 of 5,491 in H3 (7).
- 34 of the 153 quaternion algebras split.
- The six pairs in S4 are (1234, 3412), (1324, 3412), (1234, 4231), (2134, 4231), (1243, 4231), (2143, 4231).

## Limits

1. Characters, idempotents and block ranks are floating point (errors below 1e-9); the names of the real
   blocks follow from the indicator by a borrowed theorem, checked by hand only for the group of order 8.
2. Only semisimple algebras. No radicals, no group algebras in characteristic dividing the order, no path
   algebras of quivers, no Morita theory or Brauer groups beyond the list of bad places.
3. Hecke algebras only in the regular representation at four values of q; Kazhdan-Lusztig polynomials
   only for groups of at most 120 elements.
4. Quaternion algebras only for a, b up to 13 in size; the conic search goes up to 60.

## Reproduce

    uv run python -m atlas.stop15.build   # a few seconds; needs data/coxeter, data/lie, data/harmonic, data/numbers
    uv run python -m atlas.stop15.judge
