# Stop 19: functions of a complex variable. Predictions

Written 2026-12-10 before any stop-19 code existed. Expected numbers: data/expected/stop-19.json. From memory
and hand reasoning.

One complex variable: conformal maps, zeros of polynomials and of entire functions, analytic
continuation, and Riemann surfaces.

## What will be built

1. Conformal maps of the disc onto stop 1's regular polygons (Schwarz and Christoffel), by numerical
   integration: the image of the circle, the corners, the size.
2. Zeros of polynomials: for stop 17's 19 polynomials, the number of zeros inside the unit circle by the
   winding of the image curve; the critical points against the hull of the zeros; the Mahler measure
   (the product of the absolute values of the zeros outside the unit circle), with Lehmer's polynomial.
3. The Riemann zeta function, computed in the whole plane by Euler and Maclaurin's summation: special
   values, the functional equation, the zeros on the critical line up to height 1,000, and the count of
   all zeros in the critical strip up to that height by the argument principle.
4. Zeros against primes: the explicit formula for the integrated Chebyshev function, with the zeros just
   found, against the same function computed from Michael's table of primes (as in stop 7, read-only).
5. Riemann surfaces of algebraic functions: for 14 equations F(x, y) = 0, the permutations of the roots y
   when x goes round each branch point (found by following the roots numerically), the genus from them,
   and the group they generate.

## Predictions

- W1. For n = 3 to 12 the map f(z) = integral from 0 to z of (1 - w^n)^(-2/n) dw sends each arc of the unit
  circle between consecutive n-th roots of unity into a straight segment (deviation below 1e-6 of the
  size), the n-th roots of unity to the corners of a regular n-gon at distance
  R = Gamma(1/n) Gamma(1 - 2/n) / (n Gamma(1 - 1/n)) from the centre; R is 1.76664 for n = 3 and
  1.3110287771 for n = 4 (half the lemniscate constant), and decreases towards 1. The side of the image
  times stop 1's circumradius of the polygon with unit side equals R.
- W2. (a) For each of the 19 polynomials the winding number of the image of the unit circle equals the
  number of zeros inside it. (b) Every critical point lies in the convex hull of the zeros (Gauss and
  Lucas). (c) The Mahler measure is 1 for the three cyclotomic polynomials among them and above
  1.17628 for the other 16; for Lehmer's polynomial x^10 + x^9 - x^7 - x^6 - x^5 - x^4 - x^3 + x + 1 it is
  1.1762808183.
- W3. (a) zeta(2), zeta(4), zeta(6) equal pi^2/6, pi^4/90, pi^6/945; zeta(0) = -1/2; zeta(-1) = -1/12;
  the functional equation holds at 20 random complex points to 1e-9. (b) The first ten zeros on the
  critical line are at heights 14.134725, 21.022040, 25.010858, 30.424876, 32.935062, 37.586178, 40.918719,
  43.327073, 48.005151, 49.773832 (to 1e-5). (c) There are 29 sign changes of the real function Z(t) up to
  height 100 and 649 up to 1,000. (d) The argument principle gives exactly 29 and 649 zeros in the critical
  strip up to those heights: every zero up to height 1,000 is on the critical line and simple.
- W4. The integral of the Chebyshev function up to x, from the table of primes, equals
  x^2/2 - (sum over the 649 pairs of zeros of x^(rho+1) / (rho (rho+1))) - x log(2 pi) + (zeta'/zeta)(-1)
  - (the terms of the trivial zeros) to a relative error below 1e-3 at x = 100, 1,000, 10,000, 100,000, and
  leaving out the zeros makes the error at least 10 times larger at each of the four.
- W5. Genus from the branch permutations: y^2 = x^3 - x: 1; y^2 = x^5 - x: 2; y^2 = x^6 - 1: 2; y^2 = x^7 - 1: 3;
  y^3 = x^4 - 1: 3; Klein's quartic x^3 y + y^3 + x = 0: 3 (stop 12); x^3 + y^3 = 1: 1; x^4 + y^4 = 1: 3;
  x^5 + y^5 = 1: 6 (stop 18's genus formula); y^5 - y = x, T5(y) = x, T7(y) = x, y^6 = x, y^3 - 3y = x: 0.
  Orders of the groups generated: 2 for the four with y^2; 3 for y^3 = x^4 - 1; 3, 4, 5 for the three
  Fermat curves; 120 for y^5 - y = x (the symmetric group, as for stop 17's x^5 - x - 1); 10 and 14 for
  the Chebyshev polynomials (dihedral); 6 for y^6 = x and for y^3 - 3y = x.

## Borrowed theorems

Schwarz and Christoffel; the argument principle; Gauss and Lucas; Riemann's functional equation and
von Mangoldt's explicit formula; Riemann and Hurwitz's formula for the genus; the monodromy theorem.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. All checks here are numerical in double
precision; each carries the tolerance stated above, and no check evaluates a polynomial of degree above 10
in floating point.

## Amendment 1 (2026-12-10, before any stop-19 code existed)

W2 (a) is ill-posed for three of the 19 polynomials: the cyclotomic ones have all their zeros on the unit
circle, so the image of the circle passes through 0 and has no winding number. I noticed this while
planning the code; nothing had been computed. W2 (a) stays as written and will count as failed for
those three.

- W2b. For the other 16 polynomials the winding number along the unit circle equals the number of zeros
  inside it. For the three cyclotomic ones the winding number is 0 along the circle of radius 0.99 and
  equals the degree along the circle of radius 1.01.
