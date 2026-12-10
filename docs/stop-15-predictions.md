# Stop 15: associative rings and algebras. Predictions

Written 2026-12-10 before any stop-15 code existed. Expected numbers: data/expected/stop-15.json. From memory
and hand reasoning.

In these rings ab and ba may differ. The basic theorem (Wedderburn) says the well-behaved ones are built
from matrices over division rings, of which there are three over the real numbers: the reals, the complex
numbers and the quaternions.

A correction first. When proposing this stop I wrote that the icosians are a ring "whose invertible
elements are exactly the 600-cell's 120 vertices". That is wrong: the golden ratio is in the ring and so
is its inverse. The 120 vertices are the elements of norm 1; the invertible elements are those times
powers of the golden ratio. Prediction N2 is written accordingly.

## What will be built

1. Group algebras of the 12 kinds of subgroup of the 600-cell's group: the central idempotents that cut
   the algebra into blocks, the size of each block, and for each representation whether it is real,
   complex or quaternionic (its Frobenius-Schur indicator), which decides the block over the real numbers.
   The same list for stop 3's 29 reflection groups, from stop 3's degrees.
2. Two rings of quaternions as lattices: the whole-number combinations of the 120 vertices (the icosians)
   and of the 24 among them with rational coordinates (Hurwitz's quaternions).
3. Clifford algebras for 0 to 10 generators and both signs, from stop 9's matrices: the dimension of the
   algebra the matrices span and of the algebra commuting with them.
4. Hecke algebras of 10 reflection groups in their regular representation at q = 2, 3, 5, 7, and the
   Kazhdan-Lusztig polynomials of 8 groups.
5. Quaternion algebras over the rational numbers: for small a, b, the places where (a, b) does not split.

## Predictions

- N1. For each of the 12 groups the idempotents are orthogonal, add up to 1, and the block of a character
  of degree d has dimension d^2. Numbers of real / complex / quaternionic representations: order 1: 1/0/0;
  2: 2/0/0; 3: 1/2/0; 4: 2/2/0; 5: 1/4/0; 6: 2/4/0; 10: 2/8/0; 8: 4/0/1; 12: 3/2/1; 20: 4/2/2; 24: 2/4/1;
  120: 5/0/4 (the quaternionic ones of degrees 2, 2, 4, 6). The indicators times the degrees add up to
  the number of elements with square 1. For the group of order 8 the quaternionic block is spanned by
  e, ei, ej, ek multiplying exactly like the quaternions. All of stop 3's 29 groups have only real blocks.
- N2. The icosians: the whole-number span of the 120 has rank 8 and is closed under multiplication; exactly
  120 of its elements have norm 1; the golden ratio and its inverse lie in it. Its trace form has
  determinant 625. With the "twisted" length (a + b sqrt 5 counted as a + b), doubled, it is an even
  lattice of determinant 1 with 240 shortest vectors (the 120 and their multiples by (1 - sqrt 5)/2) and
  2,160 next ones: the E8 lattice, with stop 2's Cartan matrix on a set of simple roots and stop 7's
  shell counts. Hurwitz's quaternions: rank 4, closed, exactly 24 elements of norm 1, trace form of
  determinant -4, and as a lattice D4 (stop 2's Cartan matrix; determinant 4).
- N3. Clifford algebras. Dimension of the commuting algebra of the smallest module, n = 0 to 10: for
  generators squaring to -1: 1, 2, 4, 4, 4, 2, 1, 1, 1, 2, 4; squaring to +1: 1, 1, 1, 2, 4, 4, 4, 2, 1, 1, 1.
  The matrices span an algebra of dimension (module size)^2 / (that number), which is 2^n except that it is
  2^(n-1) when n = 3 mod 4 (squares -1) or n = 1 mod 4 (squares +1).
- N4. Hecke algebras: (T - q)(T + 1) = 0 and the braid relations hold in the regular representation of all
  10 groups at q = 2, 3, 5, 7, and at q = 1 the matrices are the group's permutation matrices.
  Kazhdan-Lusztig polynomials: all equal to 1 for the dihedral groups; for the symmetric group on 4 letters
  exactly 6 pairs have a polynomial other than 1, each equal to 1 + q; in the symmetric groups on 3, 4, 5
  letters the elements w with P(e, w) = 1 number 6, 22, 88 and are exactly the permutations avoiding the
  patterns 3412 and 4231. Every coefficient of every polynomial computed is non-negative.
- N5. For all square-free a, b between -13 and 13 (not 0, not 1): the number of places (primes and infinity)
  where (a, b) does not split is even; it is {2, infinity} for (-1, -1) and {3, infinity} for (-1, -3);
  and a x^2 + b y^2 = z^2 has a whole-number solution other than 0 exactly when that set is empty.

## Borrowed theorems

Wedderburn; Frobenius and Schur (indicators); the description of E8 by icosians (Conway and Sloane);
the table of Clifford algebras; Kazhdan and Lusztig, and Lakshmibai and Sandhya (pattern avoidance);
Hilbert's reciprocity and the theorem of Hasse and Minkowski. Names of algebras are labels.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails.
