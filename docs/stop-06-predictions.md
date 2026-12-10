# Stop 6: special functions. Predictions

Written 2026-12-10 before any stop-6 code existed. Expected numbers: data/expected/stop-06.json. From memory.
Kept small: the link from combinatorics is thin (5 cross-references: binomial coefficients, generating
functions, q-series).

## What will be built

1. q-counts. The Gaussian binomial coefficients as polynomials in q, up to n = 12, and four ways they
   appear: counting subspaces over a finite field (by brute force, with stop 5's fields), counting
   partitions inside a box, the lengths of permutations (stop 5), and the sizes of matrix groups.
2. The polynomials of stop 4. The scaled Gegenbauer polynomials used there for spheres 1 to 6, in exact
   fractions up to degree 12, against their hypergeometric formula, their differential equation, and
   their orthogonality.
3. Sphere constants (the Gamma function): the area of the unit n-sphere and the volume of the unit ball.

## Predictions

q-counts
- Q1. The number of k-dimensional subspaces of an n-dimensional space over the field with q elements,
  counted by brute force, is the Gaussian binomial coefficient at q. The point and line counts of
  stop 5's projective geometries are the cases k = 1 and k = 2.
- Q2. The coefficient of q^m in the Gaussian binomial (n, k) is the number of partitions of m into at most k
  parts, each at most n - k. The coefficients are symmetric and unimodal.
- Q3. The q-factorial of n has the coefficients of stop 5's count of permutations by length (type A_(n-1)).
- Q4. The q-binomial theorem and the q-Vandermonde identity hold as identities between polynomials.
- Q5. Cyclic sieving: the Gaussian binomial (n, k) at a d-th root of unity e^(2 pi i / d), d dividing n, is the
  number of k-element subsets of the n-cycle fixed by rotation through n/d steps.
- Q6. The group of invertible n-by-n matrices over q elements has q^(n(n-1)/2) (q-1)^n times the q-factorial
  of n elements; divided by q - 1 and multiplied by the field's number of automorphisms it gives stop 5's
  symmetry sizes for the planes and 3-spaces.

The polynomials of stop 4
- P1. They equal the terminating hypergeometric series 2F1(-k, k+n-1; n/2; (1-x)/2), exactly.
- P2. They satisfy (1-x^2) y'' - n x y' + k(k+n-1) y = 0, where k(k+n-1) is stop 3's eigenvalue, exactly.
- P3. Under the sphere's measure they are orthogonal, and the square of the degree-k one integrates to
  1 / (number of harmonics of degree k), with that number from stops 3 and 4. Exactly.
- P4. On the circle they are the Chebyshev polynomials; on the 2-sphere they satisfy Rodrigues' formula
  (Legendre); on the 3-sphere they are U_k / (k+1), the characters of SU(2) over their dimension.

Sphere constants
- C1. Areas 2 pi, 4 pi, 2 pi^2 for the 1-, 2-, 3-sphere and 16 pi^3 / 15 for the 6-sphere; the ratio of
  successive areas is the constant stop 4 used for its measure. The unit ball's volume is largest in
  dimension 5, and the unit sphere's area is largest for the sphere in 7-dimensional space.

## Borrowed theorems

Counting subspaces; the box-partition reading (and Sylvester's unimodality); cyclic sieving
(Reiner, Stanton, White); the hypergeometric form of Gegenbauer polynomials; Rodrigues' formula.

## What would count as a failure

Any identity failing on any row, or any number in the JSON not reproduced. A check on no rows fails.
