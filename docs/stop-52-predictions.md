# Stop 52: numerical analysis. Predictions

Written 2026-12-12 before any stop-52 code existed. Expected numbers: data/expected/stop-52.json. From memory and hand
reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in full and
used: stop 43's design strengths of 23 polytopes (tetrahedron 2, octahedron 3, cube 3, icosahedron 5, dodecahedron 5, 5-cell 2, 16-cell 3, tesseract 3, 24-cell 5, 600-cell 11, 120-cell 11, 5-simplex 2, 5-orthoplex 3, 5-cube 3, 6-simplex 2, 6-orthoplex 3, 6-cube 3, 7-simplex 2, 7-orthoplex 3, 7-cube 3, 8-simplex 2, 8-orthoplex 3, 8-cube 3), stop 41's
distinct eigenvalue counts of the 23 regular graphs (tetrahedron 2, octahedron 3, cube 4, icosahedron 4, dodecahedron 6, 5-cell 2, 16-cell 3, tesseract 5, 24-cell 5, 600-cell 9, 120-cell 27, 5-simplex 2, 5-orthoplex 3, 5-cube 6, 6-simplex 2, 6-orthoplex 3, 6-cube 7, 7-simplex 2, 7-orthoplex 3, 7-cube 8, 8-simplex 2, 8-orthoplex 3, 8-cube 9), stop 28's
Kepler orbits (eccentricities 0, 0.3, 0.6, 0.9; semi-axis 1).

## What will be built

1. Quadrature: Gauss-Legendre rules; stop 43's polytopes as equal-weight rules on the sphere.
2. Conjugate gradients on the graph Laplacians of stop 1's regular polytopes.
3. Convergence orders of Newton's and the secant method in 600-digit arithmetic; Newton's basins for z^3 = 1.
4. Interpolation of Runge's function at Chebyshev points; Lebesgue constants.
5. Runge-Kutta 4 and the leapfrog on a Kepler orbit of eccentricity 0.6 (stop 28).
6. Condition numbers of Hilbert matrices in exact arithmetic.

## Predictions

- N1. (a) The n-point Gauss-Legendre rule, n = 1 to 12, integrates x^k over [-1, 1] to 1e-13 (relative to 1) for k <= 2n - 1
  and misses x^(2n) by more than 1e-10 (at n = 12 the miss is about 1.8e-7, from the remainder
  2^(2n+1) (n!)^4 / ((2n+1) ((2n)!)^2)). (b) Each of stop 43's 23 polytopes, corners centred and put on the unit sphere with
  equal weights, averages every monomial of degree <= its strength t to within 1e-12 of the sphere's average, and misses
  some monomial of degree t + 1 by more than 1e-10 (a second route to stop 43's strengths, by monomials instead of
  Gegenbauer sums).
- N2. Conjugate gradients on (L + 0.01 I) x = b, L the Laplacian of each of the 23 regular graphs (stop 1's corners), b
  random: the relative residual is below 1e-9 after m steps and above 1e-4 after m - 1, where m is stop 41's number of
  distinct eigenvalues (a Krylov space has as many dimensions as the distinct eigenvalues b meets). The shift 0.01 makes
  the system ill enough (condition up to 1,601) that convergence cannot come early by speed alone.
- N3. f(x) = x^3 - 2x - 5 (Newton's example), 600 digits. The order estimate ln|e(k+1)/e(k)| / ln|e(k)/e(k-1)|, at the last
  step whose error is above 1e-500, is within 0.01 of 2 for Newton (from 2) and within 0.02 of the golden ratio
  1.618034 for the secant method (from 2 and 3). Newton on z^3 = 1 from the points of an 801 x 801 grid on [-2, 2]^2
  that lie in the disk |z| <= 2 (not the origin): each root draws within 0.005 of a third, and fewer than 0.1% fail to
  converge in 100 steps.
- N4. (a) Interpolating 1/(1 + 25 x^2) at n + 1 Chebyshev points, the largest error on a 20,001-point grid falls like rho^(-n),
  rho = 1/5 + sqrt(1 + 1/25) = 1.219804 (the Bernstein ellipse through the poles +-i/5): the slope of ln error against n over
  even n = 20 to 100 is -ln rho = -0.198690 to 3%; at equally spaced points the error grows with n = 10, 20, 30, 40.
  (b) The Lebesgue constant of n + 1 Chebyshev points (first kind), taken at x = 1 and checked against a 10,001-point grid,
  lies between (2/pi) ln(n+1) + 0.962523 ((2/pi)(gamma + ln(8/pi))) and (2/pi) ln(n+1) + 1, n = 1 to 200.
- N5. The Kepler orbit of eccentricity 0.6 (stop 28), started at perihelion, one period T = 2 pi: (a) Runge-Kutta 4 with
  N = 200, 400, 800, 1600 steps: the error in position after one period drops by 16 per halving (the last two ratios within
  10%); (b) the leapfrog (kick-drift-kick) by 4 (within 10%); (c) over 1,000 periods with 200 steps each, the leapfrog's
  largest energy error in the last 100 periods is at most twice that in the first 100, while Runge-Kutta 4's energy error
  at period 1,000 is at least 5 times that at period 100 (drift).
- N6. Hilbert matrices H_n = 1/(i + j - 1) in exact fractions: the 1-norm condition number of H_3 is 748, and the ratio
  kappa(H_61)/kappa(H_60) is within 5% of (1 + sqrt 2)^4 = 33.9706.

## Borrowed theorems

Gauss quadrature, spherical designs (stop 43); Krylov spaces and conjugate gradients (Hestenes and Stiefel); Newton,
the secant method's golden order; Bernstein ellipses, Lebesgue constants (Rivlin); Runge-Kutta, symplectic integrators
(Stormer-Verlet); the Hilbert matrix's inverse and condition (Todd).

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
