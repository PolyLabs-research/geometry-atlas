# Stop 34: partial differential equations. Predictions

Written 2026-12-11 before any stop-34 code existed. Expected numbers: data/expected/stop-34.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it, except where
marked recalled. Nothing of stop 34 had been computed. I join to stop 1's coordinates (the regular
polygons and the five solids; its corner coordinates have edge 2 and are scaled here to edge 1).

Three equations on the atlas's shapes: a drum's notes (the Laplacian's eigenvalues with the edge held
down), a bar's stiffness in torsion (Poisson's equation), heat and waves; and one equation that makes
shocks. "Eigenvalue" means a number lambda with -Laplacian u = lambda u for some u not zero, u = 0 on the
boundary; A is area, L perimeter.

## What will be built

1. Four drums whose notes are known exactly: the square and three triangles.
2. What the notes tell: area, perimeter and corners from the heat trace; Weyl's count.
3. The lowest note of stop 1's regular polygons, against the disc.
4. Torsion of the regular polygons.
5. The Laplacian on the surfaces of the five solids.
6. Waves in two and three dimensions; Burgers's shock.

## Predictions

- P1. Exact notes. Square of side 1: pi^2 (m^2 + n^2), m, n >= 1. Right isosceles triangle with legs 1:
  the same with m > n. Equilateral triangle of side 1: (16 pi^2/9)(m^2 + mn + n^2), m, n >= 1 (each ordered
  pair once). Half of it, cut along a height (sides 1/2, sqrt 3/2, 1): the same with m > n. Lowest six:
  square 19.7392, 49.3480, 49.3480, 78.9568, 98.6960, 98.6960; right isosceles 49.3480, 98.6960, 128.3049, 167.7833, 197.3921, 246.7401;
  equilateral 52.6379, 122.8217, 122.8217, 210.5516, 228.0975, 228.0975; half 122.8217, 228.0975, 333.3733, 368.4652, 491.2870, 543.9249.
  Finite elements on each shape (linear elements, three meshes, extrapolated) give these six to 1e-3
  of their size.
- P2. Hearing the shape. From the exact notes, the heat trace (the sum of exp(-lambda t) over all notes)
  at t = 0.005 and 0.01 equals A/(4 pi t) - L/(8 sqrt(pi t)) + c to 1e-8, c being the sum over corners of
  (pi^2 - a^2)/(24 pi a) for corner angle a: 1/4 (square), 1/3 (equilateral), 3/8 (right isosceles), 5/12
  (the half triangle). And the number of notes below 50,000 is A lambda/(4 pi) - L sqrt(lambda)/(4 pi)
  within 2%: 3907.7, 1669.5, 1928.7, 819.4 in the same order as the list of P1.
- P3. Regular polygons, n = 3 to 12 sides (stop 1), lowest note lambda_1 by finite elements on the
  slice between the centre, a corner and the middle of a side. (a) lambda_1 A is 22.7929 for the
  triangle and 19.7392 for the square (to 1e-4 of their size), falls as n grows, and stays above the
  disc's pi j^2 = 18.16841 (j = 2.404825558, the first zero of Bessel's J_0; Faber and Krahn). (b) For the hexagon
  of side 1, lambda_1 = 7.1553 (recalled; to 2e-4 of its size). (c) (lambda_1 A/(pi j^2) - 1) n^3, whose
  limit is 4 zeta(3) = 4.8082 (Grinfeld and Strang; recalled), lies between 4.78 and 4.90 at
  n = 12 and between 4.90 and 5.15 at n = 6.
- P4. Torsion. Let u solve -Laplacian u = 2 inside, u = 0 on the boundary, and P = 2 times the integral
  of u. (a) Equilateral triangle of side 1: u = (4/sqrt 3) d1 d2 d3 (d the distances to the sides),
  largest value 1/18, P = sqrt 3/80 = 0.0216506; finite elements agree to 1e-5. (b) Square of side 1:
  P = (1/3)(1 - (192/pi^5) sum over odd k of tanh(k pi/2)/k^5) = 0.1405770 (to 1e-5). (c) For n = 3 to 12,
  P/A^2 rises with n and stays below the disc's 1/(2 pi) = 0.159155 (Saint-Venant, Polya); and
  P lambda_1^2 falls with n and stays above the disc's pi j^4/2 = 52.5357 (Kohler-Jobin).
- P5. Surfaces of the five solids (edge 1), with the flat metric of their faces; no boundary, so the
  notes start at 0. (a) Tetrahedron: the notes are (4 pi^2/3)(m^2 + mn + n^2) over the points of the
  hexagonal lattice counted in opposite pairs: 13.1595, 39.4784, 52.6379, 92.1163, 118.4353 with multiplicities 3, 3, 3, 6, 3; finite
  elements give the first three groups to 1e-3 of their size; and the heat trace at t = 0.01 and 0.02 is
  A/(4 pi t) + 1/2 (A = sqrt 3) to 1e-8, from the exact notes. (b) For each of the five the first note
  above 0 is triple, and lambda_1 A is below the round sphere's 8 pi = 25.1327 (Hersch). (c) lambda_1 A
  increases in the order tetrahedron, octahedron, cube, icosahedron, dodecahedron (my guess: the more
  corners, the rounder).
- P6. (a) Waves. For u_tt = Laplacian u with u = 0 and u_t = (1 - r^2)^2 inside r < 1 (0 outside) at
  t = 0: in three dimensions the value at the centre is t (1 - t^2)^2 until t = 1 and exactly 0 after;
  in two dimensions it is the integral over r from 0 to min(t, 1) of (1 - r^2)^2 r/sqrt(t^2 - r^2):
  0.350000, 0.118305, 0.056354 at t = 0.5, 1.5, 3 against 0.281250, 0.000000, 0.000000. A finite-difference
  solution of the radial equation agrees to 2e-3. (b) Burgers's equation u_t + u u_x = 0 from sin(pi x)
  on [-1, 1], periodic: smooth until t = 1/pi = 0.318310, the integral of u^2 staying 1 (to 1e-3 at
  t = 0.3); at t = 5 the largest value is the root of u = sin(5 pi u) near 1/5, 0.187962, and the
  integral of u^2 is 0.023560; Godunov's scheme on 4,000 cells agrees to 1%.

## Borrowed theorems

Lame on the equilateral triangle; Weyl; Kac, McKean and Singer on the heat trace and its corner term;
Faber and Krahn; Grinfeld and Strang; Saint-Venant and Polya; Kohler-Jobin; Hersch; Kirchhoff's and
Poisson's formulas for waves; the entropy solution of Burgers's equation.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
