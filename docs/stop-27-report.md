# Stop 27 report: dynamical systems and ergodic theory

2026-12-11. Predictions: docs/stop-27-predictions.md (commit 53e2e66, before any code). No amendment.
Verdicts: data/dynamics/judge.json. Sources: docs/sources.md rows 541 to 568.

## Result

5 of 5 held. No prediction was changed. One check of mine was faulty and was replaced before the judge
was run.

| | Prediction | Result |
|---|---|---|
| Y1 | Rotations: three gaps, return times, continued fractions of a long fraction, the Gauss map's rate of forgetting | held (24 rows) |
| Y2 | The logistic map: Feigenbaum's constants, the map at r = 4 and Chebyshev's polynomials, the window of period 3 | held (49) |
| Y3 | Words without neighbouring 1s; the cat map's periodic points, grid periods and mixing | held (66) |
| Y4 | Billiards in the regular polygons, an ellipse, a circle and a stadium | held (32) |
| Y5 | The Lorenz equations: rest points, the Hopf point, Lyapunov exponents | held (15) |

The faulty check (imprecision 20). To count the solutions of f^n(x) = x for the logistic map at r = 4
I looked for sign changes on a grid with 64 points per expected solution. Near x = 0 the solutions come
in pairs closer together than that spacing, so the first build found 254, 506 and 1010 for n = 8, 9, 10
instead of 256, 512, 1024. I saw this in the build's output before running the judge, refined the grid
(8 x 4^n points), and kept both counts in the table. The prediction was not touched. The first build ran
without a crash; this was its only fault.

What each check is worth. Recalled digits met by computation: Feigenbaum's two constants, Khinchin's
constant, the eigenvalues at the Lorenz rest points, the three Lyapunov exponents. Counted directly and
equal to recalled lists: the cat map's 1, 5, 16, 45, 121, 320 periodic points, its 14 grid periods, the
Fibonacci and Lucas counts of words. Worked out by hand before the build: the midpoint path's length
(twice the polygon's area), the number of directions (2n or n), the focal factor (a - c)/(a + c), the
Hopf frequency, R_1 = 1 + sqrt 5. Statistical: the continued-fraction frequencies (39,030 digits), the
logistic orbit's averages (a million steps), the Lorenz exponents (200 orbits). Y1 (d) tests stop 24's
matrix in a new way: by applying it 12 times instead of taking its eigenvalues.

No self-test was run before the build.

## What was built (data/dynamics/)

- three_gaps (4), return_times (3), continued_fraction (1), gauss_map_forgetting (16).
- feigenbaum (12), logistic_periodic_points (10), logistic_statistics (5), chebyshev_compositions (12),
  period_three_window (2), sharkovskii (8).
- golden_mean_words (20), cat_periodic_points (6), cat_grid_periods (14), mixing (26).
- polygon_billiards (10), ellipse_billiard (8), billiard_sensitivity (14).
- lorenz_rest_points (12), lorenz_lyapunov (3).

## The pieces, in plain terms

Rotations. Turn a circle by a fixed irrational angle again and again and mark where a point lands.
However many marks there are, the arcs between them have at most three lengths, and when there are
three the largest is the sum of the other two: checked for four angles and every count up to 2,000.
Returns to a fixed arc of length 1/10 under the golden rotation come after 5, 8 or 13 steps, never
anything else, and on average after 10: the reciprocal of the arc's length (Kac).

Continued fractions. The continued fraction of a random fraction with 20,000-digit terms has 39,030
digits. The digit 1 occurs 41.4% of the time, 2 17.1%, 3 9.4% (Gauss's law gives 41.5, 17.0, 9.3); the
geometric mean of all digits is 2.668 (Khinchin's constant is 2.685). Stop 24's operator says how fast
any starting density forgets itself under the Gauss map: the remaining difference shrinks by -0.30366316
at the twelfth step, stop 24's second eigenvalue to seven digits.

The logistic map. As r grows the map's cycle doubles its period again and again, at parameter values
that crowd together. The spacing shrinks each time by a factor tending to 4.669201609, and the cycle's
width by 2.502907875; at the tenth doubling the computed factors are 4.669202 and -2.502908. At r = 4
the map is fully chaotic: f^n(x) = x has exactly 2^n solutions, nearby points separate at the rate log 2
per step (0.693146 measured), and a long orbit fills the interval with the arcsine density, the same
law as the charge on a conducting segment in stop 25 and the weight of stop 6's polynomials for the
circle. The reason is exact: in other coordinates the map is Chebyshev's polynomial T_2, and those
polynomials nest, T_m(T_n) = T_mn. At r = 3.83 the orbit settles on a cycle of period 3, yet unstable
cycles of every period from 1 to 8 are there as well, as Sharkovskii's theorem demands.

Words and the cat map. Sequences of 0 and 1 without two neighbouring 1s number 2, 3, 5, 8, 13, ...: the
count grows by the golden ratio per letter, and its logarithm is the entropy. The cat map stretches the
torus by the square of the golden ratio in one direction and squeezes it in another. It has 1, 5, 16,
45, 121, 320 points of period dividing n; on a grid of N x N points it is a permutation that returns
everything after 150 steps for N = 100 and 25 for N = 101. A cloud of 100,000 points in a square of
side 0.01 is spread evenly over the torus after 9 steps; under a translation it stays a small square
for ever.

Billiards. In a regular n-gon the path joining the midpoints of neighbouring sides is a billiard path;
its length is exactly twice the polygon's area (circumradius 1), for n = 3 to 12. A generic path uses
only 2n directions when n is odd and n when n is even: 6, 4, 10, 6, 14, 8, ... In an ellipse a quantity
x v_x/a^2 + y v_y/b^2 is the same at every bounce, which keeps each path tangent to one confocal conic;
a path through one focus passes through the other after every bounce and closes in on the long axis, by
the factor 0.0718 per bounce. In a circle two paths starting a billionth of a radian apart are 3e-8
apart after 60 bounces; in a stadium they are as far apart as the table allows after 30.

Lorenz. Three equations for a convecting fluid. The two rest points at (+-8.485, +-8.485, 27) are
unstable through a slowly growing oscillation (eigenvalues 0.0940 +- 10.1945 i); they became so at
r = 470/19 = 24.74. On the attractor nearby orbits separate at the rate 0.911 +- 0.006 per unit time,
volumes shrink at the exact rate 13.6667, and the Kaplan-Yorke dimension is 2.0625.

## Joins to earlier stops

- Stop 1: the regular polygons and their areas.
- Stop 6: Chebyshev's polynomials (the circle's Gegenbauer polynomials), T_2 and the nesting rule.
- Stop 24: the Gauss map's matrix and its second eigenvalue.
- Stop 25: the equilibrium density at the middle of a segment (0.15916), met by the logistic orbit's
  density at 1/2 divided by 4 (0.15819, 0.6% low, inside the statistical error).

## Not predicted, read from the data

- Three lengths are the rule, two the exception: among N = 2 to 2,000 there are two lengths in only
  15, 16, 38 and 19 cases for the four angles, and never one.
- The return times are 5 (9,829 times), 8 (44,272) and 13 (45,899).
- The largest continued-fraction digit among the 39,030 is 153,103.
- The Gauss map's factor alternates round its limit: -0.274, -0.313, -0.300, -0.305, -0.3033, -0.3038,
  ... reaching -0.3036630 at step 14.
- The superstable parameters: 2, 3.2360679775, 3.4985616993, 3.5546408628, 3.5666673799, 3.5692435316,
  3.5697952937, 3.5699134654, 3.5699387742, 3.5699441946, 3.5699453555, 3.5699456041.
- At r = 3.83 there are 1, 1, 2, 1, 2, 2, 4, 5 cycles of periods 1 to 8.
- The cat map's cloud: chi-squared per degree of freedom 39,973, 16,640, 6,076, 1,731, 171, 3.4, 1.18
  at steps 3 to 9; all 100 boxes are occupied from step 7.
- The stadium's separation grows from 1e-9 to 3e-5 in 10 bounces and to 0.09 in 20: a factor of 2.8 per
  bounce over the first ten, 2.2 over the next ten. The circle's grows linearly, 5e-10 per bounce.
- The focal factor is right to 5e-16, 1e-13, 2e-11, 4e-9 at bounces 1 to 4 and wrong in the fifth
  digit at bounce 5: the path is then within 3e-6 radians of the axis and rounding takes over.
- The Lorenz exponents: 0.9113, -0.0017, -14.5762, with standard errors 0.0057, 0.0028, 0.0041; their
  sum -13.666660.

## Limits

1. Maps and flows in one, two and three dimensions. No KAM theory or standard map, no homoclinic
   tangles, no strange attractors' fractal dimensions by box counting, no ergodic theory beyond
   averages along orbits, no entropy of a measure.
2. The statistical checks have the tolerances of their sample sizes: 0.01 on digit frequencies, 3% on
   a return time, 0.02 on the first Lorenz exponent (which came out 0.005 above the recalled 0.906,
   one standard error).
3. The Lorenz exponents are averages over 200 orbits of length 20 with a fixed step 0.005; no longer
   run was made. Not found in a source (row 567).
4. Periodic points of the logistic map are found by sign changes on a grid; the first grid missed
   some (see above), and the count of cycles at r = 3.83 is of those found, not a proof of all.
5. Billiards: ten regular polygons, one ellipse, one stadium, one pair of paths for the sensitivity.
   The midpoint path's length, the focal factor and the Hopf frequency rest on my derivations and the
   computation (rows 560, 562, 566); 1 + sqrt 8 for the window of period 3 was not found in a source
   (row 553).
6. "Mixing" is shown as one cloud becoming even on a 10 x 10 grid, not as decay of correlations.

## Reproduce

    uv run python -m atlas.stop27.build   # about 2 seconds; needs the data of stops 1, 6, 24, 25
    uv run python -m atlas.stop27.judge
