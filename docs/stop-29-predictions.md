# Stop 29: functional analysis. Predictions

Written 2026-12-11 before any stop-29 code existed. Expected numbers: data/expected/stop-29.json. From memory
and hand reasoning. While planning I read, in full, stop 22's designs (7 rows), the f-vectors and Schlafli
symbols of stop 1's 23 regular polytopes, stop 6's ball volumes, and the first rows of stop 24's
green_eigenvalues and volterra_singular_values, and evaluated the closed formulas below to fill the
JSON. Nothing else of stop 29 had been computed.

Normed spaces seen as shapes: unit balls that are the atlas's polytopes and their duals, the cube's
slices, best constants in inequalities between norms, frames and distances in Hilbert space, and what
unbounded families of operators do.

## What will be built

1. The 23 regular polytopes as unit balls: polar bodies, volume products, the ratio of circumscribed to
   inscribed ball, the number of supporting facets at a corner.
2. Khinchin's inequality by exact enumeration; central slices of the unit cube.
3. Best constants on [0, 1]: between a function and its derivative, and for the largest value.
4. Hilbert space: the polytopes' corners as tight frames, equiangular lines, Gram determinants and
   distances between powers of x.
5. Lebesgue constants of Fourier sums and of polynomial interpolation.

## Predictions

- F1. Each of stop 1's 23 regular polytopes, centred, as the unit ball of a norm. (a) The polar of the
  polar is the polytope again (to 1e-9); the polar has as many corners as stop 1's f-vector has
  facets; stop 1's f-vectors of the dual pairs (cube and cross-polytope in dimensions 3 to 8,
  dodecahedron and icosahedron, 120-cell and 600-cell) are each other reversed, and those of the
  simplices and the 24-cell read the same both ways. (b) Volume of the body times volume of its polar:
  4^d/d! for the cube and cross-polytope (10.666667, 10.666667, 8.533333, 5.688889, 3.250794, 1.625397
  for d = 3 to 8); (d+1)^(d+1)/(d!)^2 for the simplex (7.111111, 5.425347, 3.24, 1.588625, 0.660479,
  0.238310); for the icosahedron, dodecahedron, 24-cell, 600-cell and 120-cell a value between 4^d/d!
  and the square of stop 6's volume of the unit ball (17.546 in three dimensions, 24.352 in four)
  (to 1e-6 relative). (c) Circumradius over inradius: d for the simplex, sqrt d for the cube and the
  cross-polytope (John's two bounds), and equal within each dual pair (to 1e-9). (d) Facets through
  one corner: d for the simplex and the cube, 2^(d-1) for the cross-polytope, 5, 3, 6, 20, 4 for the
  icosahedron, dodecahedron, 24-cell, 600-cell, 120-cell.
- F2. (a) Khinchin: for 100,000 random unit vectors a in 8 dimensions the mean of |sum of +-a_i| over all
  256 sign choices, exactly enumerated, is at least 1/sqrt 2, and it is 1/sqrt 2 for a = (1, 1, 0, ...)/sqrt 2
  (to 1e-12). For a = (1, ..., 1)/sqrt n it is 0.785522 at n = 16 (to 1e-6) and within 1e-3 of
  sqrt(2/pi) = 0.797885 at n = 400. (b) Central slices of the unit cube by the hyperplane
  perpendicular to a: volume 1 for a = (1, 0, ...), sqrt 2 for (1, 1, 0, ...), 3 sqrt 3/4 = 1.299038 for
  (1, 1, 1, 0, ...) in dimensions 3 and 4; perpendicular to the main diagonal 4/3 in dimension 4,
  sqrt 5 (115/192) = 1.339292 in 5, sqrt 6 (11/20) = 1.347219 in 6 (to 1e-9). (c) For 1,000 random
  directions in each dimension 3 to 6 the slice's volume lies between 1 and sqrt 2 (Vaaler, Ball).
- F3. Functions on [0, 1] with square-integrable derivative. (a) The largest ratio of the norm of u to
  the norm of u': 1/pi when u vanishes at both ends (the square root of stop 24's first eigenvalue),
  2/pi when it vanishes at one end (stop 24's first singular value), 1/pi when its mean is zero
  (to 1e-9). (b) The largest value of |u| is at most 1/2 the norm of u' when u vanishes at both ends,
  with equality for the tent function; the best constant at the point x is sqrt(x(1 - x)), the diagonal
  of stop 24's kernel (to 1e-9); 10,000 random sine series stay below 1/2. (c) With the norm
  sqrt(integral of u^2 + u'^2) and no end conditions the best constant for the largest value is
  sqrt(coth 1) = 1.1458776, reached at the ends; at the middle point the squared constant is
  cosh^2(1/2)/sinh 1 = 1.0819767 (to 1e-8).
- F4. (a) The corners of each of the 23 polytopes form a tight frame: the sum of v v^T is (N R^2/d) times
  the identity, and the sum of all squared inner products is N^2 R^4/d (to 1e-9 relative). Stop 22's
  seven sets of states have first frame potential 1/dimension, the same condition (to 1e-9).
  (b) Lines through opposite corners: the icosahedron's 6 meet at one angle, |cos| = 1/sqrt 5; the
  cube's 4 in three dimensions at |cos| = 1/3; the d + 1 corners of the simplex at |cos| = 1/d (d = 3 to
  8); each equals Welch's bound sqrt((N - d)/(d (N - 1))). The dodecahedron's 10 lines have two angles,
  |cos| = 1/3 and sqrt 5/3, above Welch's 0.509175 (to 1e-9). (c) The determinants of Hilbert's matrix
  1/(i + j - 1) of size 1 to 5 are 1, 1/12, 1/2160, 1/6048000, 1/266716800000 (exactly). The squared
  distance in L^2(0, 1) from x^m to the span of x^(l_1), ..., x^(l_k) is
  (1/(2m + 1)) times the product of ((m - l_j)/(m + l_j + 1))^2, exactly, for m = 5 against {0, 1, 2, 3},
  m = 1 against {0, 4, 16, 64, 256} (distance 0.113487) and m = 1 against {0, 2, 3, ..., 12}.
- F5. (a) The Lebesgue constant of the n-th Fourier sum, (1/(2 pi)) times the integral of |Dirichlet's
  kernel|: 1/3 + 2 sqrt 3/pi = 1.4359911 for n = 1 (to 1e-8); minus (4/pi^2) log(2n + 1) it tends to
  0.98943: within 1e-3 at n = 100. Fejer's kernel has the constant 1 for n = 1, 10, 100 (to 1e-8).
  (b) Polynomial interpolation on [-1, 1] with 21 points: Lebesgue constant 10986.53 for equally
  spaced points (to 0.5; recalled) and 2.901 for the zeros of Chebyshev's polynomial (to 0.01).
  (c) Interpolating 1/(1 + 25 x^2) at those points: largest error between 58 and 62 for equally spaced
  points, below 0.05 for Chebyshev's.

## Borrowed theorems

Polar duality and the bipolar theorem; Mahler's conjecture (proved in three dimensions) and the
Blaschke-Santalo inequality; John's theorem; Khinchin's inequality with Szarek's constant; Vaaler's and
Ball's theorems on slices of the cube; Poincare's, Wirtinger's and Sobolev's inequalities; reproducing
kernels; tight frames and Welch's bound; Cauchy's determinant and Muntz's theorem; Lebesgue constants,
the uniform boundedness principle and Runge's example.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.

## Amendment 1 (2026-12-11, before any stop-29 code)

Three decimals in the committed text were mis-typed or mis-multiplied by hand; the formulas beside them are
right and are what is predicted. Found by evaluating the same closed formulas again, before any code.

- F2 (b): sqrt 5 (115/192) is 1.339312, not 1.339292.
- F4 (c): the distance from x to the span of 1, x^4, x^16, x^64, x^256 is 0.113479, not 0.113487. (This
  decimal was also in the JSON; it is corrected there.)
- F3 (c): sqrt(coth 1) is 1.1458775 to seven places, not 1.1458776.

Recorded as an imprecision of mine.
