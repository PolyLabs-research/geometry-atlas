# Stop 31: real functions. Predictions

Written 2026-12-11 before any stop-31 code existed. Expected numbers: data/expected/stop-31.json. From memory
and hand reasoning. Every decimal below was produced by a script from the closed formula beside it, except
one recalled constant (marked). Nothing of stop 31 had been computed. The tables I join to (stop 25's
polygon_capacity and descent_times, stop 1's shapes) were read in full for earlier stops; I also use the
tools of stops 25, 29 and 30.

Functions of a real variable at their most awkward and their most useful: continuous functions with no
derivative, functions whose variation is or is not bounded, convex functions and their duals on the
atlas's polytopes, the classical inequalities with their cases of equality, and the means.

## What will be built

1. Takagi's and Weierstrass's functions: values, slopes over shrinking intervals, the roughness of their graphs.
2. Variation: x sin(1/x) and x^2 sin(1/x); stop 30's staircase; Minkowski's question-mark function.
3. Convex duality: Young's pairs, the convex envelope, support functions and gauges of the 23 polytopes.
4. Inequalities: means, Holder, rearrangement; isoperimetric quotients of stop 1's polygons and solids;
   Minkowski sums and mixed volumes of the five solids.
5. Gauss's arithmetic-geometric mean, against stop 25's capacity of the square and its pendulum.
6. Thomae's function and Riemann's upper sums.

## Predictions

- R1. (a) Takagi's function T(x) = sum of 2^-n dist(2^n x, whole numbers) has integral 1/2, T(1/3) = 2/3
  and T(2^-m) = m 2^-m (to 1e-12). Over the dyadic interval [k/2^m, (k+1)/2^m] its slope is exactly the
  sum of the first m signs +-1 read from the binary digits of k/2^m (checked with fractions, m = 4, 8, 12,
  16, all intervals); so over all 2^m intervals the slopes have mean 0 and variance exactly m: they grow
  without limit and there is no derivative anywhere.
  (b) Weierstrass's function sum of 2^-n cos(3^n pi x): the mean size of its change over a step h goes
  like h to the power log 2/log 3 = 0.6309298 (slope fitted over h = 3^-2 to 3^-8, within 0.02), and its
  graph has box dimension 2 - log 2/log 3 = 1.3690702 (within 0.03): 2 minus the dimension of stop
  30's Cantor set. (c) Takagi's graph, measured the same way over 2^-6 to 2^-12, gives a slope between
  1 and 1.15: rough, but of dimension 1.
- R2. (a) The variation of x sin(1/x) over [e, 1] grows by (2/pi) log 10 = 1.4658712 for each
  tenfold decrease of e (from 1e-3 to 1e-4 and from 1e-4 to 1e-5, to 0.005): it is unbounded. That of
  x^2 sin(1/x) grows by (2/pi)(1e-3 - 1e-4) = 0.00057296 between e = 1e-3 and 1e-4 (to 5e-5): it is
  bounded. (b) Stop 30's staircase rises by 1 in all across the 2^n intervals of step n, whose total
  length is (2/3)^n (n = 5, 10, 20; to 1e-9): it is of bounded variation but not absolutely continuous;
  and x + staircase carries those intervals to intervals of total length 1 + (2/3)^n, so it sends
  Cantor's set, of length 0, to a set of length 1. (c) Minkowski's question-mark function: ?((sqrt 5 - 1)/2)
  = 2/3, ?(sqrt 2 - 1) = 2/5, ?(1/3) = 1/4, ?(1/2) = 1/2 (to 1e-9). The second moment of the measure
  it defines is 0.290926 (to 1e-6; recalled digits). Its slope over the Stern-Brocot interval of depth
  n round the point: above 1,000 at depth 40 for (sqrt 5 - 1)/2; below 0.01 at depth 200 for the number
  with all partial quotients 5, (sqrt 29 - 5)/2: the derivative is infinite at one, zero at the other.
- R3. (a) Young: the Legendre transform of x^p/p (x > 0) is y^q/q with 1/p + 1/q = 1: for p = 1.5, 2, 3,
  4 at y = 0.5, 1, 2 (to 1e-9). (b) Transforming (x^2 - 1)^2 twice gives its convex envelope: 0 at x = 0
  and at +-0.5 (the function is 1 and 0.5625 there), and the function itself at x = 1.5 (to 1e-4).
  (c) For each of stop 1's 23 regular polytopes the support function (the largest inner product with a
  corner) equals the gauge of the polar body from stop 29, at 20 random directions (to 1e-9).
  (d) For the regular n-gon, n = 3 to 8, half the squared gauge and half the squared support function
  are Legendre transforms of each other (at 20 random points, to 1e-5).
- R4. (a) For 100,000 random positive vectors of 2 to 10 entries: harmonic <= geometric <= arithmetic
  mean; the power means with exponents -2, -1, 0, 1, 2, 4 increase; and the gap between arithmetic and
  geometric mean lies between variance/(2 largest entry) and variance/(2 smallest entry) (Cartwright
  and Field). No exception. The logarithmic mean of two numbers lies between their geometric and
  arithmetic means (100,000 pairs). (b) Holder: sum of |x_i y_i| <= |x|_p |y|_q for p = 1.5, 2, 3 (100,000
  pairs in 10 dimensions, no exception), with equality for y = |x|^(p-1) (to 1e-12). Rearrangement: for
  100 pairs of vectors of 7 entries, of all 5,040 orderings the sum of products is largest when both are
  sorted the same way and smallest when sorted oppositely. (c) Isoperimetric quotients. Regular n-gon,
  4 pi area/perimeter^2 = (pi/n)/tan(pi/n): 0.604600, 0.785398, 0.864806, 0.906900, 0.931941, 0.948059, 0.959051, 0.966883, 0.972662, 0.977049 for
  n = 3 to 12. Solids, 36 pi volume^2/area^3: 0.302300 (tetrahedron), 0.523599 (cube),
  0.604600 (octahedron), 0.754697 (dodecahedron), 0.828798 (icosahedron), in that
  increasing order (from stop 1's coordinates, to 1e-9). (d) For each of the 10 pairs A, B of the five
  solids (edge 1): the volume of A + tB is a cubic polynomial in t (fitted at t = 0, 1/2, 1, 2; right
  at t = 3 to 1e-9 relative); the cube root of the volume of A + B exceeds the sum of the cube roots of
  the volumes (Brunn and Minkowski), with equality for B = A; and the mixed volumes V1 = V(A, A, B),
  V2 = V(A, B, B) satisfy V1^3 >= V(A)^2 V(B) and V1^2 >= V(A) V2 (Minkowski; Alexandrov and Fenchel).
- R5. The arithmetic-geometric mean of 1 and sqrt 2 is 1.1981402347; its reciprocal, Gauss's
  constant 0.8346268417, is the logarithmic capacity of the square of circumradius 1 found in stop 25 (to
  1e-9 relative). K(1/2) = pi/(2 agm(1, sqrt(1/2))) = 1.8540746773 (to 1e-12), so that stop 25's time
  of descent on the circle from 90 degrees is pi/agm(1, sqrt(1/2)) = 3.7081493546 (to 1e-9). The
  gaps c_n = (a_n - b_n)/2 obey c_(n+1) = c_n^2/(4 a_(n+1)) exactly (to 1e-12): the number of right
  digits doubles at each step.
- R6. Thomae's function (1/q at p/q in lowest terms, 0 at irrationals) has lower sums 0, and upper sums
  over N equal cells that fall like 1/sqrt N: the upper sum times sqrt N lies between 0.7 and 2.5 for
  N = 100, 1,000, 10,000, and the three values agree within 15%. It is Riemann integrable with integral 0.

## Borrowed theorems

Takagi; Weierstrass and Hardy; Jordan on bounded variation; Lebesgue's decomposition; Minkowski, Denjoy
and Salem on the question-mark function; Fenchel and Moreau on conjugates; the duality of gauge and
support function; the inequalities of the means, of Cartwright and Field, of Holder; the rearrangement
inequality; the isoperimetric inequality; Brunn and Minkowski; Minkowski's theorem on mixed volumes and
the Alexandrov-Fenchel inequality; Gauss and Legendre on the arithmetic-geometric mean; Riemann's
criterion.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
