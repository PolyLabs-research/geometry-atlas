# Stop 3: harmonic analysis on groups. Predictions

Written 2026-12-10 before any stop-3 code existed. Expected numbers: data/expected/stop-03.json.
Everything here is from memory. After the build, each item gets a row in docs/sources.md.

Harmonic analysis on a group means splitting functions on it into irreducible pieces, the way
Fourier series split a function on the circle into pure tones. The data is the list of pieces.

## What will be built

1. Finite side. For each finite reflection group of stop 1 with at most 400,000 elements (29 groups):
   every element as a permutation of the roots, the conjugacy classes, and the full character table.
   Characters come from the class algebra (eigenvectors of the class-multiplication matrices) and are
   then certified exactly: each row must satisfy the class-algebra equations and have norm 1.
2. Continuous side. For each of stop 2's 31 Lie algebras: every irreducible representation with
   highest weight of level at most 3 (sum of coordinates), its dimension, its Casimir value (the
   Laplacian's eigenvalue on the group), its class modulo roots, and which of stop 2's 72 compact
   groups it is a representation of. For those of dimension up to 20,000: all weights with
   multiplicities, by Freudenthal's recursion.
3. Spheres. For the 14 sphere rows of stop 2: harmonic polynomials of each degree, counted as the
   kernel of the Laplacian on polynomials, against the matching representation of the rotation group.

## Predictions

Finite groups
- H1. Number of conjugacy classes per group as in the JSON.
- H2. In every group: number of irreducible characters = number of classes; sum of squared degrees = group order;
  every class is its own inverse class.
- H3. Degrees: E6, F4, H3, H4 as in the JSON; A_n, B_n, D_n and the polygon groups by the rules in the JSON.
- H4. Every character is real with Frobenius-Schur indicator +1. Values are whole numbers for the 19 groups
  with labels in {3, 4, 6}, and of the form a + b*phi (golden ratio) for H3, H4, I2(5), I2(10).
- H5. Solomon's formula: the number of elements whose fixed space has dimension k is the coefficient of t^k in
  the product of (t + m) over stop 1's exponents m.
- H6. Reflections: their classes have total size = stop 1's reflection count. Coxeter element: its order is
  stop 1's Coxeter number h and its class has |W| / h elements.
- H7. The exterior powers of the reflection representation (computed from characteristic polynomials)
  are rank + 1 different rows of the character table; the first is the trivial character, the last the sign.

Lie groups
- L1. 2,338 representations in all. The Casimir value of the adjoint representation is twice stop 2's dual
  Coxeter number (long roots of squared length 2).
- L2. The squared length of rho (half the sum of the positive roots) = dual Coxeter number x dimension / 12.
- L3. For every representation with weights computed: sum of (multiplicity x orbit size) = Weyl's dimension.
- L4. A representation lives on a quotient group exactly when the subgroup acts trivially. So: the classes
  allowed on a group number |centre of the simply connected group| / |fundamental group|; the adjoint
  representation lives on all 72 groups; and the named cases in the JSON hold (spin does not live on SO,
  the defining representation does not live on PSU, the 27 not on E6/Z3, the 56 not on E7/Z2).
- L5. Every representation is its own dual exactly for the types whose Weyl group contains -1
  (stop 1's column). The types with some representation not self-dual: A_n for n >= 2, D5, D7, E6.

Spheres
- P1. On the n-sphere the harmonic polynomials of degree k have dimension C(n+k, n) - C(n+k-2, n), by the
  rank of the Laplacian, and this equals Weyl's dimension of k times the vector weight, for all 14 spheres.
- P2. The Casimir value of that representation, divided by its value at k = 1, is k(k + n - 1) / n.
- P3. The Laplacian from degree k to degree k - 2 is onto.

## Borrowed theorems

Characters as eigenvectors of the class algebra; Peter-Weyl; Freudenthal's formula; Solomon's formula;
Steinberg's theorem on exterior powers; Springer on the centraliser of a Coxeter element; the eigenvalues
of the Laplacian on a sphere.

## What would count as a failure

Any number in the JSON not reproduced, or any certificate failing. The JSON is not edited after this commit.
A check that runs on no rows counts as failed.
