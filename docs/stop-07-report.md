# Stop 7 report: number theory

2026-12-10. Predictions: docs/stop-07-predictions.md (commit 12f92ee, before any code).
Verdicts: data/numbers/judge.json. Sources: docs/sources.md rows 108 to 126.

## Result

15 of 16 predictions held. L4 failed in one of its 17 cases, through an error of mine.

| | Prediction | Result |
|---|---|---|
| L1 | Shortest vectors of each root lattice = stop 2's (short) roots | held (31 lattices) |
| L2 | Densest in dimensions 1 to 8: A1, A2, A3, D4, D5, E6, E7, E8, with the predicted densities | held (among 62 lattices) |
| L3 | Points by distance: E8, D4, hexagonal, and sums of 2, 4, 8 squares | held |
| L4 | Shortest vectors of the dual lattices | FAILED for the dual of A1: 2 vectors, I predicted 4. The other 16 cases held |
| L5 | Class number 1 for exactly nine discriminants; five other class numbers | held (305 discriminants) |
| F1 | Generators of each field number phi(q - 1) | held (53 fields) |
| F2 | Irreducible polynomials counted = necklace formula | held (34 counts) |
| F3 | Quadratic reciprocity and supplements | held (990 pairs, 45 primes) |
| F4 | Squares mod p as a difference set, p = 3 mod 4 | held (24 primes) |
| F5 | Singer difference sets rebuild stop 5's seven planes | held |
| P1 | p(100), p(200), p(1000); joins to stops 3 and 6 | held |
| P2 | Ramanujan's congruences up to n = 1000 | held (376 values) |
| P3 | Euler and Rogers-Ramanujan identities up to n = 100 | held |
| P4 | Hardy-Ramanujan ratio | held (0.9563 at 100, 0.9860 at 1000) |
| N1 | Six quadratic forms on every prime below one million | held (78,498 primes, no disagreement) |
| N2 | The race between residue classes up to 10^10 | held |

The failure: I wrote "the dual of A_n has 2(n+1) shortest vectors". They are the weights of the
(n+1)-dimensional representation and of its dual. For n = 1 those two are the same, so there are 2.

## What was built (data/numbers/)

- lattices, lattice_shells: for stop 2's 31 root systems, the root lattice and its dual: determinant,
  shortest length, kissing number, density, and the number of points at each distance.
- class_numbers: the 305 negative fundamental discriminants up to 1000 with their reduced forms.
- field_generators, irreducible_polynomials, reciprocity, paley_difference_sets, singer_difference_sets.
- partitions (p(n) to n = 1000), partition_identities, partition_joins.
- prime_forms, prime_races: from Michael's table of the 455,052,511 primes below 10^10.

## Joins to earlier stops and to the primes table

- Stop 2: the roots are the shortest lattice vectors; the 27s of E6 and the 56 of E7 are the shortest
  vectors of the dual lattices.
- Stop 6: ball volumes give the densities; a Gaussian binomial coefficient gives p(n).
- Stop 5: Singer's difference sets, built from cubic field extensions, give planes with the same
  symmetry counts as stop 5's (168 up to 84,913,920).
- Stop 3: p(n) is the number of classes of the symmetric group.
- The primes table supplied every prime used; its total, 455,052,511, was re-counted in passing.

## Not predicted, read from the data

- At 10^10 the class 3 mod 4 leads 1 mod 4 by 5,960 primes, and 2 mod 3 leads 1 mod 3 by 6,264, out of
  about 227.5 million in each class.

## Limits

1. Only root lattices and their duals, up to dimension 8. No Leech lattice, no other lattices; "densest"
   means densest among these 62, and that these are the best possible is a label from the literature.
2. Class numbers only for negative fundamental discriminants up to 1000 in size.
3. The forms are tested on primes below one million, not on the whole table.
4. Three items have no source yet (docs/sources.md rows 109, 113, 114).
5. Large parts of the field are not touched: zeta and L-functions, number fields beyond these forms,
   Diophantine equations, and elliptic curves (which belong to a later stop).

## Reproduce

    uv run python -m atlas.stop07.build   # about 5 s; needs earlier stops' data and the primes table
    uv run python -m atlas.stop07.judge
