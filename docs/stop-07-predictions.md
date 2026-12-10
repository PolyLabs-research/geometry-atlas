# Stop 7: number theory. Predictions

Written 2026-12-10 before any stop-7 code existed. Expected numbers: data/expected/stop-07.json. From memory.

Number theory is entered from combinatorics through packings, finite fields, partitions and difference
sets. The geometric way in is the lattice: a regular grid of points, here the grids spanned by stop 2's roots.

## What will be built

1. Lattices. For each of stop 2's 31 root systems: the lattice its roots span and that lattice's dual;
   determinant, shortest vectors, packing density (with stop 6's ball volumes), and the number of
   lattice points at each distance up to squared length 12. Also the classes of two-dimensional
   lattices with whole-number coordinates (binary quadratic forms) and their class numbers.
2. Finite fields. Generators, counts of irreducible polynomials, quadratic reciprocity, and two kinds
   of difference set, one of which rebuilds stop 5's projective planes from arithmetic.
3. Partitions. p(n) up to n = 1000, with the classical identities and congruences.
4. Primes. Michael's table of all primes below 10^10 is the source of primes: which primes each quadratic
   form represents (below one million), and the race between residue classes up to 10^10.

## Predictions

Lattices
- L1. In every root lattice the shortest vectors are exactly the short roots (all roots when there is one
  length), so the kissing number is stop 2's root count.
- L2. Among the root lattices and their duals, the densest in dimensions 1 to 8 are A1, A2, A3, D4, D5,
  E6, E7, E8, with the densities in the JSON (to 6 decimals) and kissing numbers 2, 6, 12, 24, 40, 72, 126, 240.
- L3. Points by distance: the counts in the JSON for E8 (240 times the sum of cubes of divisors), D4, A2,
  and for the square, 4-cube and 8-cube grids (the classical sums-of-squares formulas), up to squared length 12.
- L4. Dual lattices: E8 is its own dual. The shortest vectors of the duals of E6 and E7 number 54 and 56
  (stop 2's two 27s and the 56), of the dual of A_n 2(n+1), of the dual of D_n 2n (24 for D4).
- L5. Class numbers of negative fundamental discriminants up to 1000 in size: class number 1 exactly for
  3, 4, 7, 8, 11, 19, 43, 67, 163; and 2, 2, 3, 5, 7 for 15, 20, 23, 47, 71.

Finite fields
- F1. The non-zero elements of each field (stop 5's seven, and the primes below 200) form a cyclic
  group, with Euler-phi(q - 1) generators.
- F2. The number of irreducible polynomials of each degree, counted by sieving, equals the necklace formula.
- F3. Quadratic reciprocity and its two supplements hold for all odd primes below 200.
- F4. For each prime p = 3 mod 4 below 200, the non-zero squares form a difference set: every non-zero
  residue is a difference of two squares in exactly (p - 3)/4 ways.
- F5. For q = 2, 3, 4, 5, 7, 8, 9: the cubic extension field gives q + 1 residues mod q^2 + q + 1 whose
  differences cover every non-zero residue exactly once; their shifts form a projective plane with the
  same number of symmetries as stop 5's plane of that order.

Partitions
- P1. p(100), p(200), p(1000) as in the JSON; p(n) for n = 2 to 9 equals stop 3's number of classes of
  the symmetric groups; p(m) for m up to 6 is a coefficient of stop 6's Gaussian binomials.
- P2. Ramanujan's congruences: p(5k+4), p(7k+5), p(11k+6) are divisible by 5, 7, 11, for all n up to 1000.
- P3. Euler's identity (odd parts = distinct parts) and both Rogers-Ramanujan identities, up to n = 100.
- P4. Hardy-Ramanujan: p(n) over its asymptotic formula is between 0.95 and 1 at n = 100 and between 0.98 and 1 at n = 1000.

Primes
- N1. For every prime below one million (from the table), each of six quadratic forms represents it
  exactly under the congruence condition in the JSON.
- N2. Up to 10^10, the classes 3 mod 4 and 2 mod 3 are ahead of 1 mod 4 and 1 mod 3 at every power of
  ten, and the two classes differ by less than 0.01% of their size at 10^10.

## Borrowed theorems

Optimal lattice packings in dimensions up to 8 and Viazovska's theorem (labels only: this stop compares
root lattices with each other, nothing more); Jacobi's sums-of-squares formulas; the theta series of E8;
class number one (Baker, Heegner, Stark); Gauss on generators and reciprocity; Paley; Singer;
Euler, Ramanujan, Rogers-Ramanujan, Hardy-Ramanujan; Fermat and Lagrange on forms; Chebyshev's bias.

## What would count as a failure

Any number in the JSON not reproduced or any identity failing. A check on no rows fails.
