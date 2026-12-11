# Stop 25: integral equations. Predictions

Written 2026-12-11 before any stop-25 code existed. Expected numbers: data/expected/stop-25.json. From memory
and hand reasoning. While planning I read the earlier stops' tables (stop 19's polygon maps, stop 6's
sphere constants and Gegenbauer polynomials, stop 1's list of regular solids, stop 24's traces) and
evaluated the closed formulas below (Gamma functions, elliptic integrals, sines) to fill the JSON. Nothing
else of stop 25 had been computed. For the five regular solids I also worked out by hand the bounds used
in J6 (volume radius, mean-curvature radius, surface radius) to judge whether the orderings are plausible.

Equations in which the unknown function stands under an integral sign: Fredholm's theory on the vibrating
string, Volterra's and Abel's equations, equations on a half-line, and the integral equations of potential
theory on the atlas's curves, polygons and solids.

## What will be built

1. The string's kernel of stop 24: Fredholm determinants, the resolvent, the alternative, Neumann's series.
2. Nystrom's method on a smooth and on a kinked kernel; Love's equation of the two-disc condenser.
3. Abel's equation: the half-integral, the curve of equal descent times, projections of balls.
4. Layer potentials: the double layer on an ellipse (its spectrum, and Dirichlet's problem solved with it),
   the single layer on spheres of dimension 1 to 6.
5. Symm's equation with the logarithmic kernel on stop 1's regular polygons: capacity and conformal radius.
6. The electrostatic capacity of stop 1's five regular solids, by a boundary integral equation.
7. Equations on a half-line (Wiener and Hopf): the value at the wall for three kernels, the same for
   stop 24's Toeplitz matrices, and Chandrasekhar's H-function.

## Predictions

- J1. The kernel G(x, y) = min(x, y)(1 - max(x, y)) on [0, 1].
  (a) Newton's identities applied to stop 24's traces 1/6, 1/90, 1/945 give the first coefficients of its
  Fredholm determinant det(1 - cG): 1, -1/6, 1/120, -1/5040 (to 1e-12), those of sin(sqrt c)/sqrt c.
  (b) With the trapezoid rule on n intervals the matrix h G(x_i, x_j) is exactly the inverse of the
  second-difference matrix (n = 8, 16, 64; to 1e-12); its determinant det(1 - c h G) is exactly
  sin(n t)/(n sin t) with cos t = 1 - c h^2/2 (c = 1, 5, 20; n = 16, 64, 256, 1024; to 1e-10); and the
  distance of that from sin(sqrt c)/sqrt c falls as 1/n^2 (slope within 0.05 of -2 between n = 64 and
  1,024).
  (c) From stop 24's matrices in the Legendre basis, with the exact trace put in, the determinant of G is
  sin(sqrt c)/sqrt c and that of the kernel min(x, y) (which is V V* for stop 24's Volterra operator) is
  cos(sqrt c), at c = 1, 5, 20, -3 (to 1e-6); the first vanishes at c = pi^2, 4 pi^2, 9 pi^2 and the second
  at pi^2/4 (size below 1e-6).
  (d) The equation u - c G u = 1 has the solution cos(sqrt c (x - 1/2))/cos(sqrt c / 2): at x = 0, 0.25,
  0.5, 0.9 for c = 1, 5, 20 (to 1e-8).
  (e) At c = 4 pi^2 the equation is singular (smallest singular value below 1e-10). With right side 1 it
  still has a solution (least-squares residual below 1e-10); with right side x it has none, and the
  least-squares residual is sqrt 2 / (2 pi) = 0.2250791 (to 1e-8).
  (f) Neumann's series for right side 1: the ratio of the 30th term to the 29th is c/pi^2 (for c = 5:
  0.5066059182, to 1e-6) and 60 terms give the solution at x = 1/2 to 1e-10; for c = 12 the 60th term is
  more than 1,000 times the first, although the equation has a solution.
- J2. (a) u(x) - (1/2) integral over [0, 1] of e^(xy) u(y) dy = f(x), with f chosen so that u = e^x: with n
  Gauss-Legendre points the largest error at the points is below 1e-12 for n = 8, and from n = 3 to n = 7
  every added point cuts it by more than 50. (b) u - G u = 1 (exact solution cos(x - 1/2)/cos(1/2)): with
  the trapezoid rule the error falls as 1/n^2 (slope within 0.05 of -2 between n = 16 and 1,024); with 64
  Gauss-Legendre points the error is between 1e-7 and 1e-3: the kink of the kernel on the diagonal defeats
  the high order. (c) Love's equation u(x) -+ (1/pi) integral over [-1, 1] of u(y)/(1 + (x - y)^2) dy = 1:
  with the plus sign u(0) = 0.65741 and u(1) = 0.75572; with the minus sign u(0) = 1.91903 and
  u(1) = 1.63970 (each to 2e-5; digits recalled from the literature).
- J3. The Abel operator (A f)(x) = integral from 0 to x of f(t)/sqrt(x - t) dt.
  (a) A x^p = B(1/2, p + 1) x^(p + 1/2) for p = -1/2, 0, 1/2, 1, 2, 5 at x = 0.3 and 1 (to 1e-10), and
  A(A f)(x) = pi times the integral of f from 0 to x, for f = cos at x = 0.5, 1, 2 (to 1e-9): A is
  sqrt pi times a square root of stop 24's Volterra operator.
  (b) Equal descent times. On the cycloid x = t + sin t, y = 1 - cos t (g = 1) a bead released from rest
  at height 0.1, 0.5, 1, 1.5 or 1.9 reaches the bottom after the time pi (to 1e-9), by integrating the
  motion. On the circle of radius 4 that touches the cycloid at the bottom, released at 10, 45 and 90
  degrees from the bottom, the time is 2 K(sin^2(angle/2)): 3.1475842618, 3.2671726149, 3.7081493546 (to
  1e-9). Down the straight chord from the same three points the time is 4 every time (to 1e-9).
  (c) Projections. The Abel transform F(y) = 2 integral from y to 1 of f(r) r dr / sqrt(r^2 - y^2) of
  f = (1 - r^2)^((d-2)/2), the weight of stop 6's polynomials for the d-sphere, is
  B(1/2, d/2) (1 - y^2)^((d-1)/2), the weight for the (d+1)-sphere, for d = 1 to 6 at y = 0, 0.3, 0.6, 0.9
  (to 1e-9); the constant B(1/2, d/2) is stop 6's ratio of the area of the unit d-sphere to that of the
  (d-1)-sphere. (d) Abel's inversion formula, f(r) = -(1/pi) integral from r to 1 of
  F'(y) dy / sqrt(y^2 - r^2), gives f back from F for d = 2 to 6 at r = 0, 0.3, 0.6, 0.9 (to 1e-8).
- J4. (a) The double-layer operator of the ellipse with half-axes a, b has the eigenvalue of size 1/2 on
  the constants and otherwise the pairs +-(1/2) q^k, q = (a - b)/(a + b), k = 1, 2, ...: for (2, 1) and
  (3, 1) the nine largest in size, from 200 points of the trapezoid rule, to 1e-12; for the circle all
  others are 0 (below 1e-12).
  (b) Dirichlet's problem in the ellipse (2, 1) with boundary values e^x cos y, solved by a double layer
  with n points: at the points (0, 0), (1, 0.3), (-1, -0.4), (0.5, 0.5) the error is below 1e-10 for
  n = 128, and falls at least tenfold from n = 16 to 32 and again from 32 to 64.
  (c) On the unit d-sphere in (d+1)-space the single-layer operator, with the Newtonian kernel normalised
  as the fundamental solution, multiplies every harmonic of degree l by 1/(2l + d - 1): for d = 2 to 6 and
  l = 0 to 12, by Funk and Hecke's formula with stop 6's polynomials and areas (to 1e-10). On the circle
  (d = 1), with the kernel -(1/(2 pi)) log of the distance, the factor is 0 for l = 0 and 1/(2l) for
  l = 1 to 12 (to 1e-8).
- J5. Symm's equation on the regular n-gon with circumradius 1 (stop 1), n = 3 to 12.
  (a) Its logarithmic capacity is sin(pi/n) Gamma(1/n)^2 / (2 pi Gamma(2/n)): 0.7304992, 0.8346268,
  0.8888553, 0.9203714, 0.9402225, 0.9535055, 0.9628193, 0.9695972, 0.9746809, 0.9785905 (relative error
  below 1e-4). (b) The conformal radius of its inside at the centre, from the same operator with another
  right side, equals stop 19's value from the Schwarz-Christoffel map (relative error below 1e-4).
  (c) For every n: conformal radius < radius of the disc of equal area < capacity. (d) A segment of
  length 4 has capacity 1 (to 1e-4). (e) Near a corner the equilibrium charge grows like the distance to
  the power -2/(n + 2): fitted between 1e-5 and 1e-3 of the side, within 0.03 of -0.4, -1/3, -1/4 for
  n = 3, 4, 6.
- J6. The capacity C of the five regular solids with edge 1 (stop 1), in units where the unit ball has
  capacity 1, by a boundary integral equation with constant panels and extrapolation.
  (a) Cube: 0.6607 (within 0.0015; value recalled from the literature).
  (b) For all five: (3V/(4 pi))^(1/3) < C < M/(4 pi), with V the volume and M the integral of the mean
  curvature (half the sum over the edges of length times outer angle); and inradius < C < circumradius.
  (c) C divided by the volume radius (3V/(4 pi))^(1/3) decreases in the order tetrahedron, cube,
  octahedron, dodecahedron, icosahedron; C divided by the surface radius sqrt(S/(4 pi)) is below 1 for all
  five and increases in the same order. (This ordering is a guess from roundness, not a theorem.)
  (d) The charge density at the centre of a face is below the mean density on all five.
- J7. (a) The equation u(x) - w integral over y > 0 of k(x - y) u(y) dy = 1 on the half-line, for an even
  kernel k of total mass 1: u(0) = 1/sqrt(1 - w) and u far from the wall = 1/(1 - w), whatever the kernel.
  For k = e^(-|x|)/2, k = E_1(|x|)/2 and the Gaussian of variance 1, at w = 0.5 and 0.9 (relative error
  below 1e-4). For the exponential kernel the whole solution is (1 - (1 - s) e^(-s x))/s^2, s = sqrt(1 - w)
  (to 1e-4 at x = 0.5, 1, 2, 5).
  (b) The same for stop 24's Toeplitz matrices: with symbol a = 1 - w c(z), c the steps of a symmetric
  walk, the first entry of the solution of T x = (1, 1, ...) is 1/sqrt(G (1 - w)), where G is the limit of
  the ratio of successive determinants (Szego), and the entries in the middle are 1/(1 - w). For steps
  +-1 the first entry is 1.4641016151 (w = 0.5) and 3.7321099373 (w = 0.9); for steps +-1, +-2 the
  relation holds with G from the determinants (size 2,000; to 1e-9).
  (c) Chandrasekhar's H-function, the solution of H(m) = 1 + (w/2) m H(m) integral over [0, 1] of
  H(n)/(m + n) dn. It equals exp(-(m/pi) integral over x > 0 of log(1 - w arctan(x)/x)/(1 + m^2 x^2) dx)
  at m = 0.1, 0.5, 1 (to 1e-7 for w = 0.5 and 0.9, to 1e-6 for w = 1). Its integral is
  (2/w)(1 - sqrt(1 - w)): 1.1715728753, 1.5194938533 (to 1e-8) and 2 (to 1e-6). Far out, 1/H tends to sqrt(1 - w) (at m = 1e6,
  to 1e-5): the wall value of (a). For w = 1: the first moment is 2/sqrt 3 (to 1e-6), H(1) = 2.9078 (to
  5e-5) and the ratio of the second moment to the first is Hopf's constant 0.710446 (to 1e-6); the last
  two are recalled digits.

## Borrowed theorems

Fredholm's determinant and alternative; Plemelj and Smithies's formulas; Euler's product for the sine;
Nystrom's method and its convergence (Anselone, Atkinson); Abel's solution of his equation and Huygens's
tautochrone; Galileo's law of chords; Funk and Hecke's formula; Neumann and Poincare on the double layer;
Symm's equation and the capacity of polygons (Polya, Szego); Poincare, Faber and Szego's inequality and
Szego's bound by the mean curvature; Wiener and Hopf's factorisation; Sparre Andersen's universality (the
square-root law of radiative transfer); Szego's limit theorem; Chandrasekhar's H-functions; Hopf's
constant.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated. J6 (c) is a guess
and may well fail in part; if it does it is reported as failed.
