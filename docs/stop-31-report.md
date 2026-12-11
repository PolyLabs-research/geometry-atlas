# Stop 31 report: real functions

2026-12-11. Predictions: docs/stop-31-predictions.md (commit 5807b7f, before any code; every decimal in it
machine-evaluated from its formula but one recalled constant). No amendment. Verdicts:
data/realfun/judge.json. Sources: docs/sources.md rows 637 to 673.

## Result

4 of 6 held. Two failed, each on one clause, and are kept as failed. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| R1 | Takagi's function: values, slopes, no derivative; the roughness of Weierstrass's and Takagi's graphs | held (8 rows) |
| R2 | Variation of x sin(1/x) and x^2 sin(1/x); the staircase; Minkowski's question-mark function | held (30) |
| R3 | Young's pairs; the convex envelope; support function = gauge of the polar; Legendre pairs on polygons | held (46) |
| R4 | Means, Holder, rearrangement; isoperimetric quotients; Minkowski sums and mixed volumes of the solids | held (36) |
| R5 | The arithmetic-geometric mean against stop 25's capacity of the square and its time of descent | FAILED (6) |
| R6 | Thomae's function: upper sums that fall like 1/sqrt N | FAILED (3) |

The two failures.

- R5, clause (c). I wrote that the half-gaps c_n = (a_n - b_n)/2 of the arithmetic-geometric mean obey
  c_(n+1) = c_n^2/(4 a_(n+1)) exactly, to 1e-12. They do not: the relation is off by 7e-5 at the first
  step and 2e-10 at the second. The classical relation has that form for a different quantity, the one
  with c_n^2 = a_n^2 - b_n^2; I mixed the two by hand. For the half-gaps the exact relation, found
  after the failure, is c_(n+1) = c_n^2/(2 (a_(n+1) + b_(n+1))) (met to 7e-17). The other clauses of
  R5 held: agm(1, sqrt 2) = 1.198140234736, Gauss's constant against stop 25's capacity of the square
  (relative difference 1.4e-10), K = 1.8540746773 and stop 25's time of descent 3.7081493546.
- R6. The upper sums times sqrt N are 1.3081, 1.1816, 1.1081 for N = 100, 1,000, 10,000: inside the
  window 0.7 to 2.5, but they differ by 18.1%, and I had said within 15%. The 1/sqrt N law is roughly
  right; the scaled values are still drifting down at N = 10,000.

Two faulty checks of mine, on the record (imprecision 24, with the wrong identity above). Neither
touched a prediction; both were seen in the first build's output, before the judge was run.

a. The staircase's total rise. I first summed the rises with stop 30's floating-point tool, which gave
   0.99999997 at step 10 and 0.999973 at step 20 against a tolerance of 1e-9. The staircase is exact in
   whole numbers at those points; the check now uses them and gives 1 exactly. The first values are
   kept in the table.
b. The Legendre pair on polygons. My check squared the inner product without cutting it off at zero,
   which is right only for polygons that are their own mirror image through the centre: it was off by
   1.8 for the triangle, 0.32 for the pentagon, 0.23 for the heptagon, and 0 for the even ones.
   Corrected; the first values are kept in the table.

What each check is worth. Worked out by hand before the build and met by computation: Takagi's slopes
as sums of signs and their variance m, T(2^-m) = m 2^-m, the growth (2/pi) log 10 of the variation of
x sin(1/x), the lengths 1 + (2/3)^n, the four values of the question-mark function, the convex
envelope of the double well, the Legendre pair on polygons, and Gauss's constant as the capacity of the
square, which stop 25 had computed by a quite different route (an integral equation on the boundary).
Recalled values met: the second moment 0.290926, K, the mean of 1 and sqrt 2. Loose checks: the two
slopes for Weierstrass's function were given 0.02 and 0.03 and came within 0.0065 and 0.0115; the
window 1 to 1.15 for Takagi's graph is wide. The inequalities of R4 (a, b) are theorems: finding no
exception among 100,000 random cases tests my code, not the mathematics.

No self-test was run before the build.

## What was built (data/realfun/)

- takagi_slopes (4), roughness (4).
- variation (8), staircase_variation (3), question_mark (5), question_mark_moments (2),
  question_mark_slopes (12).
- young (12), convex_envelope (5), support_and_gauge (23), legendre_polygons (6).
- inequalities (6), isoperimetric (15), minkowski_sums (15).
- agm (6), thomae (3).

## The pieces, in plain terms

Continuous, with no slope. Takagi's function is a sum of ever finer sawteeth. Over an interval of
length 2^-m its average slope is a sum of m signs, +1 or -1, read off the binary digits of where the
interval sits. Over all such intervals the slopes average 0 and have variance exactly m (4, 8, 12, 16
at m = 4, 8, 12, 16; the largest slope is m): they never settle, so there is no derivative at any
point. Its integral is 1/2 and its value at 1/3 is 2/3. Weierstrass's function (sum of 2^-n
cos(3^n pi x)) is rougher: its change over a step h goes like h to the power 0.6245 (theory
log 2/log 3 = 0.6309), and the number of boxes its graph needs grows with exponent 1.3576 (theory
1.3691, which is 2 minus the dimension of Cantor's set from stop 30). Takagi's graph, measured the same
way, gives 1.0503: rough, but still a curve of dimension 1.

Variation. The total up-and-down travel of x sin(1/x) on [e, 1] is 3.03, 4.50, 5.97, 7.43 for
e = 0.01, 0.001, 0.0001, 0.00001: it gains 1.4657 and 1.4659 per tenfold step (hand value 1.46587)
and so has no bound. For x^2 sin(1/x) it is 1.0352, 1.0409, 1.0415, 1.0415: bounded. Stop 30's
staircase does all of its rising, exactly 1, on the 2^n intervals of step n, whose total length (2/3)^n
is 0.13, 0.017, 0.0003 at n = 5, 10, 20: bounded variation, yet the rise cannot be recovered from the
slope, which is 0 almost everywhere. Adding x to it stretches those intervals to total length
1 + (2/3)^n: Cantor's set, of length 0, is carried to a set of length 1.

The question-mark function. Minkowski's function reads the continued fraction of x and writes binary
digits. It sends (sqrt 5 - 1)/2 to 2/3, sqrt 2 - 1 to 2/5, 1/3 to 1/4. It rises from 0 to 1 with slope
0 almost everywhere; the second moment of the measure it defines is 0.2909265 (between 0.29092637 and
0.29092660). Its slope over ever smaller intervals round (sqrt 5 - 1)/2 is 12.5, 185, 40,346 and
1.9e9 at depths 10, 20, 40, 80; round the number whose partial quotients are all 5 it is
0.2, 0.036, 0.0012, 0.0000012 at depths 50, 100, 200, 400.

Convex duality. The Legendre transform of x^p/p is y^q/q with 1/p + 1/q = 1 (p = 1.5, 2, 3, 4, to
4e-16). Transforming the double well (x^2 - 1)^2 twice fills in the dip: 0 at x = 0 and +-0.5, where
the function is 1 and 0.5625, and the function itself at 1.5. On the atlas's shapes: for each of the
23 regular polytopes (dimensions 3 to 8), the support function (how far the body reaches in a
direction) equals the gauge of the polar body from stop 29, to 7e-15; and for the regular polygons
half the squared gauge and half the squared support function are Legendre transforms of each other.

Inequalities and roundness. Harmonic, geometric and arithmetic means, the power means, Cartwright and
Field's bounds on the gap between arithmetic and geometric mean, the logarithmic mean, Holder (the
closest random case reached 0.990 of the bound; equality at y = x^(p-1) to 4e-16) and the
rearrangement inequality over all 5,040 orderings: no exception. The isoperimetric quotient, 1 for a
circle or ball: 0.6046, 0.7854, 0.8648, 0.9069 for the triangle, square, pentagon, hexagon, up to
0.9770 for the 12-gon; 0.3023, 0.5236, 0.6046, 0.7547, 0.8288 for the tetrahedron, cube, octahedron,
dodecahedron, icosahedron.

Adding bodies. For each pair of the five solids (edge 1, as stop 1 places them) the volume of A + tB
is a cubic in t (fitted at four values of t, right at a fifth to 1e-15), whose middle coefficients are
the mixed volumes. Brunn and Minkowski's inequality holds with gaps between 0.119 (cube and octahedron)
and 0.219 (tetrahedron and cube), and with equality when B = A; Minkowski's and Alexandrov and
Fenchel's inequalities hold for all pairs.

Gauss's mean. Averaging 1 and sqrt 2 arithmetically and geometrically, over and over, gives
1.198140234736 after three steps (the half-gaps are 0.0090, 0.000017, then below 1e-10). Its reciprocal,
0.8346268417, is the logarithmic capacity of the square of circumradius 1, which stop 25 found by
solving an integral equation on the square's boundary: 0.8346268416. The same mean gives the time of
descent on the circle from stop 25, 3.7081493546.

Thomae's function is 1/q at a fraction p/q and 0 elsewhere. Every cell holds irrationals, so the lower
sums are 0; the upper sums are 0.1308, 0.0374, 0.0111 for 100, 1,000, 10,000 cells. They tend to 0,
so the function has a Riemann integral, 0, although it jumps at every fraction.

## Joins to earlier stops

- Stop 1: the corners of the regular polygons, the five solids and the 23 regular polytopes (the list
  used since stop 20).
- Stop 25: the capacity of the square, the time of descent on the circle, and its tool for areas and
  volumes of solids.
- Stop 29: the polar body and its facets.
- Stop 30: Cantor's set, its dimension and the staircase.

## Not predicted, read from the data

- An equality case. For the tetrahedron and the octahedron, V(A, A, B) = 0.235702 = 2 V(A) and
  V(A, B, B) = 0.471405 = V(B) = 4 V(A), so that V(A, A, B)^2 = V(A) V(A, B, B) to 5e-15: Alexandrov
  and Fenchel's inequality is an equality although the two bodies are not similar. In stop 1's
  position the tetrahedron's four faces are parallel to four of the octahedron's eight. The pair's
  other ratio, V(A, B, B)^2/(V(B) V(A, A, B)), is 2. For the nine other pairs both ratios lie between
  1.13 and 2.01.
- Dodecahedron and icosahedron: V(A, A, B) = 6.545085 and V(A, B, B) = 4.045085, which are
  5 phi^2/2 and 5 phi/2 to 2e-14 (phi the golden ratio); the two ratios are 1.381966 and 1.145898.
- The exact rule for the mean's half-gaps, c_(n+1) = c_n^2/(2 (a_(n+1) + b_(n+1))).
- Thomae's scaled upper sums drift down: 1.308, 1.182, 1.108. Whether they settle is not shown. In
  every case the cell that is worst served holds no fraction with denominator below N/2, and 44 to 48
  cells hold one with denominator at most 10.
- The question-mark slope multiplies, per partial quotient a, by lambda^2/2^a with
  lambda = (a + sqrt(a^2 + 4))/2: 1.3090 for a = 1, 1.4571 for a = 2 (so the slope is infinite at
  sqrt 2 - 1 as well: 6.8, 44, 1,918, 3.6 million), 0.8426 for a = 5. The formula gives 1.36 and 1.12
  for a = 3 and 4, which I did not run: the turn from infinite to zero would lie between 4 and 5.
- The question-mark function sends the number with all quotients 5 to 0.060606 = 2/33.
- Takagi's mean change over a step has exponent 0.900, not 1: the function is not quite Lipschitz.
  Its largest value on the grid of step 2^-16 is 0.666656, just under 2/3 (1/3 is not on the grid).
- Both estimates for Weierstrass's function are low, by 0.0065 and 0.0115.
- The octahedron and the triangle have the same isoperimetric quotient, 0.604600.
- Cartwright and Field: the gap between the means reached at most 0.657 of its upper bound.
- Summing a million floating-point rises of the staircase loses 2.7e-5.

## Limits

1. One Weierstrass function (a = 1/2, b = 3). "No derivative anywhere" is shown by slopes that grow
   over dyadic intervals, not proved; the two roughness figures are single fits, 1 to 2% low.
2. Variation is followed down to e = 0.00001.
3. The question-mark function: moments from lower and upper sums on one grid (to 1.2e-7); slopes at
   three numbers.
4. Support functions and gauges at 20 random directions per polytope; Legendre transforms on a grid.
5. Mixed volumes depend on how the two bodies are turned against each other. These are for stop 1's
   positions only, the five solids only, and the equality case was not looked up.
6. Thomae's sums stop at N = 10,000.
7. Not found in a source (rows 640, 644, 646, 648, 654, 655, 656, 668, 673): Takagi's slopes, the
   dimension of his graph, the growth of the variation, the image of Cantor's set, the envelope, the
   two duality statements for gauges, Gauss's constant as the capacity of the square, the rate of
   Thomae's sums. Cartwright and Field's bounds are from restatements, not the paper.

## Reproduce

    uv run python -m atlas.stop31.build   # about 3 seconds; needs the data of stops 1, 20, 25 and the tools of stops 25, 29, 30
    uv run python -m atlas.stop31.judge
