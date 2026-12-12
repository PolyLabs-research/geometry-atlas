# Stop 41: systems theory and control. Predictions

Written 2026-12-12 before any stop-41 code existed. Expected numbers: data/expected/stop-41.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it, and I read the
script's output before committing. Nothing of stop 41 had been computed. Tables read in full and used
here: stop 20's graph_spectra (all 23 polytopes); stop 1's coordinates (for the graphs, by stop 33's tool).

Systems on the atlas's graphs (agreement, steering from a few corners), tests of stability, a pendulum
held upright, a feedback loop, and an estimator whose numbers are Fibonacci's.

## What will be built

1. Consensus x' = -L x on the graphs of stop 20's 23 polytopes, and its steps.
2. Steering a network from a few of its corners (Kalman's rank).
3. Stability of polynomials: Routh and Hurwitz, Kharitonov, the share of stable coefficients.
4. The inverted pendulum held up by the quadratic regulator.
5. A loop K/(s + 1)^3: Nyquist, gain and phase margins.
6. Kalman's filter for a random walk.

## Predictions

- S1. On each graph (L = degree minus adjacency, built from stop 1's corners), from a random start:
  (a) the spread about the mean of x' = -L x (computed by the matrix exponential, not by eigenvalues)
  falls between t = 10/lambda_2 and 20/lambda_2 at the rate lambda_2 of stop 20 (to 1e-3 relative), for all 23:
  4.0000, 4.0000, 2.0000, 2.7639, 0.7639, 5.0000, 6.0000, 2.0000, 4.0000, 2.2918, 0.1459, 6.0000, 8.0000, 2.0000, 7.0000, 10.0000, 2.0000, 8.0000, 12.0000, 2.0000, 9.0000, 14.0000, 2.0000.
  (b) The steps x <- (I - e L) x contract the spread per step by at best (lambda_max - lambda_2)/(lambda_max + lambda_2),
  at e = 2/(lambda_2 + lambda_max): measured as the ratio of successive spreads at the first step where the
  spread is below 1e-6 of its start, to 1e-3 relative, for the 17 graphs with lambda_2 < lambda_max; for the six
  simplices (tetrahedron, 5-cell, 5- to 8-simplex; lambda_2 = lambda_max) one step at e = 1/lambda_2 leaves a spread below 1e-12 of the start. With e
  1% above 2/lambda_max the spread grows, for all 23.
- S2. Input at corners (x' = -L x + B u). (a) From one corner, the rank of [b, Lb, L^2 b, ...] (exact, in
  whole numbers) equals the number of distinct eigenvalues in stop 20's table for all 23 (each graph
  looks the same from every corner): 2, 3, 4, 4, 6, 2, 3, 5, 5, 9, 27, 2, 3, 6, 2, 3, 7, 2, 3, 8, 2, 3, 9. (b) For the five
  solids the fewest corners from which the whole network can be steered is the largest multiplicity:
  3 (tetrahedron), 3 (octahedron), 3 (cube), 5 (icosahedron), 5 (dodecahedron) (searching all sets of corners; none smaller works).
- S3. (a) For 10,000 random polynomials of degrees 2 to 8 with coefficients in [-1, 3] and leading 1, Routh's
  table (first column positive) agrees with the roots (all real parts negative) whenever the largest real part
  is more than 1e-6 from 0. (b) Kharitonov: for 200 random families of degree 4 to 6 whose coefficients lie in
  intervals, if the four Kharitonov polynomials are stable then all of 1,000 random members are. (c) Of monic
  polynomials with coefficients uniform in [0, 1]: all of degree 2 are stable, a quarter of degree 3
  (a_1 a_2 > a_3), and 1/48 = 0.020833 of degree 4 (integrating Hurwitz's condition a_3(a_1 a_2 - a_3) > a_1^2 a_4 by hand),
  within 4 standard errors of a million samples.
- S4. The pendulum theta'' = sin theta + u held upright: linearised (theta'' = theta + u) with cost theta^2 + theta'^2
  + u^2, the Riccati equation gives K = (1 + sqrt 2, 1 + sqrt 2) = 2.414214, P = [[2 + sqrt 2, 1 + sqrt 2],
  [1 + sqrt 2, 1 + sqrt 2]], closed-loop roots -1 and -sqrt 2 (to 1e-12). With u = -K (theta, theta') the
  nonlinear pendulum, released at rest from 0.5, 1, 2, 3 radians, is within 1e-6 of upright by t = 20.
- S5. The loop L(s) = K/(s + 1)^3 under unit feedback: the closed loop is stable exactly for 0 < K < 8 (bisection
  on the roots, to 1e-9); L(i w) crosses the negative real axis at w = sqrt 3 = 1.732051, at -K/8; the
  Nyquist curve winds round -1 zero times for K = 4 and twice for K = 12 (counted numerically), matching 0 and 2
  roots in the right half-plane. At K = 4: gain margin 2, gain crossover w = sqrt(4^(2/3) - 1) = 1.232819, phase
  margin 27.1416 degrees (to 1e-6).
- S6. x_(k+1) = x_k + w_k, y_k = x_k + v_k, with w, v independent, variance 1. Kalman's filter from prior
  variance 1: the k-th prior variance is F(2k+2)/F(2k+1), exactly as fractions for k = 0 to 20 (Fibonacci's
  numbers): 1/1, 3/2, 8/5, 21/13, 55/34, ...; they tend to the golden ratio 1.618033989, the gain to 1/phi = 0.618033989. Over
  100,000 simulated steps the squared error after each update averages 1/phi (within 2%).

## Borrowed theorems

Consensus and algebraic connectivity (Fiedler); Kalman's rank and the eigenvector test (Popov, Belevitch,
Hautus); Routh, Hurwitz, Kharitonov; the linear-quadratic regulator; Nyquist; Kalman's filter.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
