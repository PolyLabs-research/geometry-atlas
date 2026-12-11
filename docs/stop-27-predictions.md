# Stop 27: dynamical systems and ergodic theory. Predictions

Written 2026-12-11 before any stop-27 code existed. Expected numbers: data/expected/stop-27.json. From memory
and hand reasoning. While planning I read, in full, the tables I join to (stop 24's gauss_map, stop 6's
polynomials for the circle, stop 1's list of regular polygons, stop 25's segment_capacity and
polygon_capacity) and the code of stop 24's gauss_taylor, and evaluated the closed formulas below to
fill the JSON. Nothing else of stop 27 had been computed.

What happens when a rule is applied again and again: rotations of a circle and continued fractions, the
logistic map, shifts and the cat map, billiards in the atlas's polygons, the Lorenz equations.

## What will be built

1. Rotations: gaps and return times; continued fractions of a long random fraction; the rate at which
   the Gauss map forgets its start (with stop 24's matrix).
2. The logistic map: the period-doubling cascade, the map at r = 4 and its link to stop 6's Chebyshev
   polynomials, the window of period 3.
3. Symbolic dynamics and the cat map: counts of words and periodic points, periods on finite grids,
   mixing against a translation.
4. Billiards: in stop 1's regular polygons, in an ellipse, in a circle and a stadium.
5. The Lorenz equations: rest points, the Hopf point, Lyapunov exponents.

## Predictions

- Y1. (a) Three gaps. For the rotation by a = (sqrt 5 - 1)/2, sqrt 2 - 1, pi - 3 and e - 2 the points
  k a mod 1, k = 0 to N - 1, cut the circle into arcs of at most three different lengths, for every N
  from 2 to 2,000; when there are three, the largest is the sum of the other two (to 1e-9).
  (b) Under the rotation by (sqrt 5 - 1)/2 the times between returns to the arc [0, 0.1) take exactly
  three values, they are Fibonacci numbers, the largest is the sum of the other two, and their mean over
  100,000 returns is 10 (to 0.01) (Kac).
  (c) The continued fraction of a random fraction with 20,000-digit numerator and denominator: the
  digits 1, 2, 3 occur with frequencies 0.4150375, 0.1699250, 0.0931094 (each to 0.01); the geometric
  mean of all digits is Khinchin's constant 2.685452 (to 0.07); the number of digits times
  pi^2/(12 log 2) divided by the logarithm of the denominator is 1 (to 2%).
  (d) Starting from the uniform density and applying stop 24's matrix of the Gauss map again and again,
  the distance of the density's value at x = 1 from its limit 1/(2 log 2) shrinks at each step by the
  factor -0.3036630, stop 24's second eigenvalue: at the 12th step to 1e-4.
- Y2. The logistic map f(x) = r x (1 - x).
  (a) Let R_n be the r at which x = 1/2 lies on a cycle of period 2^n (R_0 = 2, R_1 = 1 + sqrt 5, to
  1e-12). The ratios (R_n - R_(n-1))/(R_(n+1) - R_n) tend to Feigenbaum's 4.669201609: within 1e-3 at
  n = 6 and 1e-4 at n = 8. The distances d_n from 1/2 to the nearest other point of the cycle have
  ratios d_n/d_(n+1) tending to -2.502907875: within 1e-3 at n = 8.
  (b) At r = 4: f^n(x) = x has exactly 2^n solutions in [0, 1], n = 1 to 10. Along an orbit of a million
  steps the mean of log|f'| is log 2 = 0.693147 (to 0.01); the points follow the arcsine law
  (2/pi) arcsin sqrt x (largest difference of distribution functions below 0.005); the mean time between
  visits to [0.2, 0.3] is 13.5423, the reciprocal of that interval's arcsine measure (to 3%); and the
  density near x = 1/2, divided by 4, is stop 25's equilibrium density at the middle of a segment of
  length 4, 0.15916 (to 3%).
  (c) 1 - 2 f(x) = T_2(1 - 2x) at r = 4, with T_2 stop 6's polynomial for the circle; and stop 6's
  polynomials satisfy T_m(T_n) = T_(mn) exactly, for all m, n >= 2 with m n <= 12 (12 ordered pairs).
  (d) The window of period 3 opens at r = 1 + sqrt 8: f^3(x) = x has 2 solutions at r = 3.8274 and 8 at
  r = 3.8294. At r = 3.83 the orbit of 1/2 settles on a cycle of period 3 and the mean of log|f'| is
  negative; yet cycles of every period from 1 to 8 exist (Sharkovskii).
- Y3. (a) Words of length n in 0 and 1 without two neighbouring 1s: Fibonacci numbers 2, 3, 5, 8, ...
  (F_(n+2)), n = 1 to 20; the same words closed into a ring: Lucas numbers 1, 3, 4, 7, 11, 18, 29, 47,
  n = 1 to 8, the traces of the powers of the matrix (1 1; 1 0). The count grows by the factor
  (1 + sqrt 5)/2 per letter (ratio at n = 20 to 1e-6).
  (b) The cat map (x, y) -> (2x + y, x + y) mod 1 has 1, 5, 16, 45, 121, 320 points of period dividing
  n = 1 to 6, counted directly: the Lucas numbers L_(2n) minus 2.
  (c) On the grid of N x N points the cat map returns every point after 3, 4, 3, 10, 12, 8, 6, 12, 30,
  5, 12, 14 steps for N = 2 to 13, after 150 steps for N = 100 and 25 for N = 101.
  (d) 100,000 points spread over the square [0, 0.01]^2: counted in a 10 x 10 grid of boxes,
  chi-squared per degree of freedom is above 100 for the first 3 steps of the cat map and below 1.5 at
  step 12; under the translation by (sqrt 2 - 1, sqrt 3 - 1) it is still above 100 at step 12.
- Y4. Billiards. (a) In the regular n-gon with circumradius 1 (stop 1), n = 3 to 12, the path from the
  midpoint of one side to the midpoint of the next closes after n bounces, and its length is
  n sin(2 pi/n), twice the area of the polygon (to 1e-10). (b) A path with a generic start takes exactly
  2n directions when n is odd and n when n is even (2,000 bounces, n = 3 to 12). (c) In the ellipse with
  half-axes 2 and 1 the quantity x v_x/4 + y v_y stays the same at every bounce (1,000 bounces, to
  1e-10); a path through a focus passes through the foci in turn, and the cotangent of half its angle
  with the line to the other focus shrinks by the factor (2 - sqrt 3)/(2 + sqrt 3) = 0.0717968 at each
  bounce (first 4 bounces, to 1e-8). (d) Two paths starting 1e-9 apart in direction: after 60 bounces
  they are less than 1e-6 apart in a circle and more than 1e-4 apart in a stadium (two half circles of
  radius 1 joined by straight sides of length 2).
- Y5. The Lorenz equations with s = 10, r = 28, b = 8/3. (a) Rest points (+-sqrt 72, +-sqrt 72, 27).
  The linearisation there has eigenvalues -13.8546 and 0.0940 +- 10.1945 i; at the origin 11.8277,
  -22.8277 and -2.6667 (to 1e-3). (b) The pair's real part vanishes at r = 470/19 = 24.7368421, where
  its imaginary part is sqrt(b (s + r)) = 9.62453 (to 1e-6). (c) Lyapunov exponents, averaged over 200
  orbits of length 20: 0.906 (to 0.02), 0 (to 0.01), -14.572 (to 0.03); their sum is -(s + 1 + b) =
  -13.666667 (to 1e-3); the Kaplan-Yorke dimension 2 + first/|third| is 2.062 (to 0.003).

## Borrowed theorems

The three-distance theorem (Steinhaus, Sos) and Slater's return times; Kac's lemma; Gauss, Kuzmin, Levy,
Khinchin and Wirsing on continued fractions; Feigenbaum's universality; Sharkovskii's theorem; the
conjugacy of the logistic map at 4 with Chebyshev's polynomial; Perron and Frobenius for counts of
words; periodic points of toral automorphisms; mixing of the cat map; Joachimsthal's integral and
Poncelet's theorem for the ellipse; Bunimovich on the stadium; Oseledets on Lyapunov exponents; Kaplan
and Yorke.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
