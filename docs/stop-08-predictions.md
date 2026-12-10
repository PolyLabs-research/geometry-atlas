# Stop 8: linear algebra. Predictions

Written 2026-12-10 before any stop-8 code existed. Expected numbers: data/expected/stop-08.json. From memory.
Kept small: the link from number theory is thin (5 cross-references: quadratic forms, matrices of whole numbers,
Clifford algebras). Everything is computed on matrices the earlier stops already produced.

## What will be built

1. Whole-number matrices. The Smith normal form of every Cartan matrix (stop 2) and every root-lattice Gram
   matrix (stop 7); for the incidence matrices of stop 5's seven projective planes, the rank, a determinant, and
   the rank modulo p; for stop 3's whole-number character tables, the determinant.
2. Spectra. Eigenvalues of the Cartan matrices; the signature of every Gram matrix of stop 1's 125 diagrams.
3. Clifford algebras. For the quadratic forms of n squares, all negative or all positive, n up to 10: the size
   of the smallest real module, found as a Witt index over the field of 2 elements; and what follows for
   vector fields on spheres.

## Predictions

- M1. The Smith normal form of each Cartan matrix has the invariant factors of stop 2's centre (JSON).
- M2. The same for each root lattice's Gram matrix, with the factors in the JSON; their product is the determinant.
- M3. For each plane: the incidence matrix N has full rank over the rationals; det(N N^T) = (q+1)^2 q^(v-1);
  its rank modulo p is 4, 7, 10, 16, 29, 28, 37 for q = 2, 3, 4, 5, 7, 8, 9.
- M4. For each whole-number character table X of stop 3: det(X)^2 = the product of the centraliser orders.
- S1. The eigenvalues of each Cartan matrix are 2 - 2 cos(pi m / h), m running over stop 1's exponents and h the Coxeter number.
- S2. Signatures of stop 1's Gram matrices: all positive for the finite diagrams, one zero for the flat ones,
  one negative for the hyperbolic ones. Where all labels are 3, the largest eigenvalue of the diagram's adjacency
  matrix is below 2, equal to 2, above 2 respectively.
- K1. Smallest real module of the Clifford algebra on n squares, n = 0..10: negative squares 1, 2, 4, 4, 8, 8, 8, 8,
  16, 32, 64; positive squares 1, 1, 2, 4, 8, 8, 16, 16, 16, 16, 32. Adding 8 squares multiplies by 16.
  Every maximal family of commuting sign-changes has the same size (so a greedy search finds it).
- K2. The complex spinor dimension 2^floor(n/2) equals stop 2's spin representation dimensions for the
  rotation algebras so(n), n = 5 to 17.
- K3. Vector fields on spheres: the largest k for which the smallest module of k negative squares divides N
  is the Radon-Hurwitz number minus 1, for N = 1 to 32 (0 for odd N; 1, 3, 7, 8, 9 for N = 2, 4, 8, 16, 32).

## Borrowed theorems

Smith normal form; Sylvester's law of inertia; the rank of a plane's incidence matrix modulo p (Hamada;
Graham and MacWilliams); the classification of Clifford algebras and its period 8; Radon-Hurwitz (and Adams,
that no more vector fields exist: a label, not tested).

## What would count as a failure

Any number in the JSON not reproduced. A check on no rows fails.
