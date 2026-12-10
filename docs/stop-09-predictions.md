# Stop 9: K-theory. Predictions

Written 2026-12-10 before any stop-9 code existed. Expected numbers: data/expected/stop-09.json. From memory.

K-theory attaches groups to an object by collecting its modules (or bundles, or forms) and allowing
formal differences. It is entered from number theory through quadratic forms. Five such groups are
computed here, each on objects from earlier stops.

## What will be built

1. Witt groups of quadratic forms over the fields with 3, 5, 7, 9, 11, 13 elements (stop 5's field
   construction), by brute force: which forms have a zero, which are equivalent, and how classes add.
2. K1 and K2 of finite fields: the units (stop 7), and Steinberg symbols.
3. Representation rings of stop 3's groups with exact character tables: how irreducible characters
   multiply, and the Adams operation "evaluate at the square".
4. Bott periodicity from stop 8's Clifford algebras: the smallest modules built as explicit matrices,
   the restriction maps between consecutive algebras, and their cokernels.
5. Class groups of stop 7's 305 discriminants: the composition law on the reduced forms and the
   structure of each group.

## Predictions

- W1. Over each of the six fields: every form in 3 variables has a non-trivial zero; all binary forms with
  no zero are equivalent; the Witt group has 4 elements, cyclic for q = 3, 7, 11 and Z2 x Z2 for q = 5, 9, 13.
- W2. K1 of each of stop 7's 53 finite fields is cyclic of order q - 1 (its units). K2 is trivial: the
  products i*j over all pairs with g^i + g^j = 1 have no common factor with q - 1.
- R1. In each of the 24 representation rings the products of irreducible characters are whole-number,
  non-negative combinations of irreducible characters; the product is commutative and associative with
  the trivial character as unit.
- R2. For every irreducible character chi, the function g -> chi(g^2) is a whole-number combination of
  irreducible characters. For the reflection representation V it equals V x V - 2 (second exterior power of V),
  with the exterior power from stop 3.
- B1. The explicit real modules satisfy the Clifford relations for n = 0 to 10, and the cokernels of
  restriction from n = k to n = k - 1 are Z2, Z2, 0, Z, 0, 0, 0, Z, Z2, Z2 for k = 1 to 10.
- B2. For the complex Clifford algebras the cokernels are 0 for odd k and Z for even k, k = 1 to 10.
- C1. Composition makes the reduced forms of each discriminant an abelian group (closed, associative,
  identity, inverses), for all 305. Its 2-rank is the number of primes dividing the discriminant, minus 1.
- C2. The class groups of -23, -47, -71 are cyclic of order 3, 5, 7; of -84, -120, -195 are Z2 x Z2; of -420
  is Z2 x Z2 x Z2; and 84 is the smallest case that is not cyclic.

## Borrowed theorems

Witt's theory of quadratic forms; Matsumoto's presentation of K2 and Steinberg's theorem; the
representation ring and Adams operations; Atiyah, Bott and Shapiro (Clifford modules give the K-theory of
a point, so the cokernels above are the groups of Bott periodicity); Gauss on composition and genera;
K0 of a ring of integers = Z plus its class group. The last two identifications are labels: this stop
computes the algebra, not the topology.

## What would count as a failure

Any entry of the JSON not reproduced, or any axiom failing. A check on no rows fails.
