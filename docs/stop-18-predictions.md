# Stop 18: several complex variables and analytic spaces. Predictions

Written 2026-12-10 before any stop-18 code existed. Expected numbers: data/expected/stop-18.json. From memory
and hand reasoning.

This area studies functions of several complex numbers and the spaces they live on: singular points of
hypersurfaces, domains in complex n-space (which, unlike discs in the plane, come in many inequivalent
kinds), automorphic functions, and compact complex manifolds.

## What will be built

1. Singular points. For the surface singularities of types A1 to A8, D4 to D8, E6, E7, E8 (the equations of
   stops 13 and 14) and a few others: the Milnor number (dimension of polynomials modulo the partial
   derivatives) and the Tjurina number (modulo the function as well), by stop 14's Groebner bases, and the
   weighted degrees of a basis.
2. Bergman kernels of three domains in complex 2-space: the ball, the bidisc and the "egg"
   |z|^2 + |w|^4 < 1, summed from orthonormal monomials, and the invariant J = det(metric) / kernel.
3. Automorphic functions: theta series of stop 7's lattices E8 and D4 against Eisenstein-type divisor
   sums; the j-function at the points given by stop 7's quadratic forms, in high-precision arithmetic.
4. Compact complex manifolds: Hodge numbers of smooth curves in the plane and smooth surfaces in 3-space
   from the dimensions of graded pieces of the Jacobian ring (Griffiths).
5. Domains of convergence of power series in two variables, from the growth of coefficients.

## Predictions

- Z1. For each of the 16 simple singularities the Milnor and Tjurina numbers both equal the number of nodes
  of its diagram. With the variables weighted so that the equation has degree 1, the weighted degrees of a
  monomial basis of the Milnor algebra, times the Coxeter number h, are stop 1's exponents minus 1.
  x^3 + y^3 + z^3 has Milnor number 8 and x^4 + y^4 + z^2 has 9 (Tjurina the same). At the origin,
  x^4 + y^5 + x^2 y^3 has Milnor number 12 and Tjurina number 11; x^5 + y^5 + x^2 y^2 has 11 and 10.
- Z2. The summed kernels on the diagonal equal 2 / (pi^2 (1 - |z|^2 - |w|^2)^3) for the ball and
  1 / (pi^2 (1 - |z|^2)^2 (1 - |w|^2)^2) for the bidisc. J is constant on each: 9 pi^2 / 2 on the ball,
  4 pi^2 on the bidisc; different numbers, so no holomorphic change of coordinates carries one to the
  other (Poincare). On the egg J is not constant (it differs by more than 1% between the origin and
  the points (0.5, 0) and (0, 0.5)).
- Z3. (a) The number of vectors of norm 2n in stop 7's E8 lattice is 240 times the sum of the cubes of the
  divisors of n; in D4 it is 24 times the sum of the odd divisors of n; for every shell in stop 7's table.
  (b) Stop 7's table has exactly 9 fundamental discriminants of class number 1: -3, -4, -7, -8, -11, -19,
  -43, -67, -163; at the corresponding points j is a whole number: 0, 1728, -3375, 8000, -32768, -884736,
  -884736000, -147197952000, -262537412640768000. (c) For every fundamental discriminant down to -200 the
  polynomial whose roots are the values of j at stop 7's reduced forms has whole-number coefficients.
  (d) e^(pi sqrt 163) differs from the whole number 262537412640768744 by less than 10^-12.
- Z4. Curves of degree d in the plane (d = 1 to 8) have genus (d - 1)(d - 2)/2, the dimension of the piece
  of degree d - 3 of the Jacobian ring; for d = 4 this is stop 12's genus 3. Surfaces of degree d = 1 to 6
  in 3-space have (h20, h11) = (0, 1), (0, 2), (0, 7), (1, 20), (4, 45), (10, 86), Euler characteristic
  3, 4, 9, 24, 55, 108; 7 is the rank of stop 13's lattice for the plane blown up at 6 points. The
  dimensions are the same for the Fermat equation and for a second smooth equation of degrees 3 and 4,
  and for Klein's quartic curve.
- Z5. For 1/(1 - z - w), 1/((1 - z)(1 - w)), 1/(1 - zw) and 1/((1 - w)(1 - zw)) the boundary of the domain
  of convergence estimated from the coefficients of total degree 400 lies within 0.01 of the exact one
  (|z| + |w| = 1; |z| = 1 or |w| = 1; |zw| = 1; |w| = 1 or |zw| = 1) at radii |z| = 0.1 to 0.9.

## Borrowed theorems

Milnor, Tjurina, Saito, and Arnold's list with its link to Coxeter exponents (Z1); Bergman, and the
invariance of J (Z2); Jacobi, Hecke and the theory of complex multiplication (Z3); Griffiths's residues
(Z4); the Cauchy-Hadamard formula in several variables (Z5).

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Following stop 17's lesson, pass or fail
never rests on a floating-point evaluation of a high-degree polynomial; Z2 and Z5 are numerical by nature
and carry stated tolerances (relative 1e-8 for the kernels, 1e-6 for J, 0.01 for the boundaries).

## Amendment 1 (2026-12-10, before the build; after a self-test of the tools)

State of knowledge when this was written. The self-test of atlas/analytic.py had shown: the Milnor and
Tjurina numbers of five of the simple singularities and of the two non-homogeneous curves (as predicted);
the kernels and J of the ball and the bidisc (as predicted); j at five points; two Hilbert functions; and,
on the egg, J = 43.8649 at the origin, 43.8649 at (0.5, 0) and 44.1675 at (0, 0.5).

So the last clause of Z2 will fail as written, and it stays failed: J is the same at (0.5, 0) as at the
origin, and at (0, 0.5) it differs by 0.7%, not by more than 1%. I had not thought about the egg's own
symmetries: it can be moved onto itself so that the origin goes to any point of the disc w = 0.

New prediction, made knowing the three numbers above:

- Z2b. On the egg, J at (r, 0) equals J at the origin for r = 0.3, 0.5, 0.8 (relative difference below
  1e-6). Along (0, s) it increases strictly over s = 0, 0.25, 0.5, 0.7, 0.85, 0.95 and at s = 0.95 is
  within 0.3% of the ball's value 9 pi^2 / 2: near a boundary point where the egg is strictly curved, its
  Bergman geometry approaches the ball's.
