# Stop 40: calculus of variations and optimal control. Predictions

Written 2026-12-12 before any stop-40 code existed. Expected numbers: data/expected/stop-40.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 40 had been
computed. Tables read in full and used here: stop 31's isoperimetric (regular polygons), stop 39's
build log (Laplace's limit), stop 1's polygons and solids (edge 2, scaled).

Curves, surfaces and controls that make something least: time, area, length, effort.

## What will be built

1. The brachistochrone and the tautochrone.
2. Soap films between two rings: catenoids and Goldschmidt's discs.
3. The largest polygon of given perimeter.
4. Steiner's shortest networks on the regular polygons and the cube.
5. Shortest paths on the surfaces of solids.
6. Time-optimal and quadratic optimal control of x'' = u.

## Predictions

- C1. Gravity g = 1. (a) From (0, 0) to (pi, -2) the fastest slide is the cycloid of radius 1 and takes pi;
  minimising the time over paths through 200 points (straight pieces, speed from the height) gives a
  time above pi by less than 0.2%; the straight line takes sqrt(pi^2 + 4) = 3.724192. (b) Released at
  rest anywhere on that cycloid (parameter 0.5, 1, 2, 3), a bead reaches the bottom after time pi
  (integrating the motion along the curve; to 1e-8).
- C2. A soap film between two coaxial rings of radius 1 at distance 2h, bounding a surface of revolution.
  (a) A catenoid r = a cosh(x/a) with a cosh(h/a) = 1 exists exactly for h up to 1/sinh(t*), t* = coth t*,
  which is 0.6627434193: stop 39's Laplace limit. (b) For smaller h there are two; the one with the
  larger waist has area pi a (2h + a sinh(2h/a)): 3.711435, 5.991797 at h = 0.3, 0.5
  (waists 0.952357, 0.848338). Its area is below the two discs' 2 pi exactly when h < 0.527697
  (Goldschmidt; recalled 0.5277, to 1e-3). (c) Minimising the area of a surface of revolution through
  401 points from a start bowed between the rings: at h = 0.3 and 0.5 the area comes within 1e-4 of the
  catenoid's (relative); at h = 0.7 the waist falls below 0.02 and the area to within 0.5% of 2 pi.
- C3. Among n-gons of perimeter 1 (n = 3 to 10), maximising the area from random corners gives the regular
  n-gon: area 1/(4 n tan(pi/n)) (0.048113, 0.062500, 0.068819, 0.072169, 0.074161, 0.075444, 0.076319, 0.076942) to 1e-8, all
  sides equal to 1e-5; and 4 pi area equals stop 31's isoperimetric quotient of stop 1's regular n-gon
  (to 1e-8).
- C4. Shortest networks joining given points, extra (Steiner) points allowed. (a) The regular n-gon of
  circumradius 1: n = 3: 3 (one Steiner point, at the centre); n = 4: sqrt 2 (1 + sqrt 3) = 3.863703;
  n = 5: below the shortest tree without extra points (4.702282) by more than 1e-3; n = 6, 7, 8: equal to
  that tree, the perimeter less one side (5.000000, 5.206605, 5.357568), to 1e-6. All full
  topologies of the extra points are tried. (b) At every extra point three edges meet at 120 degrees
  (to 1e-6). (c) The ratio to the tree without extra points is at least sqrt 3/2, equal for the triangle.
  (d) The eight corners of the unit cube: between sqrt 3/2 times 7 = 6.062178 and
  2(1 + sqrt 3) + 1 = 6.464102 (two face networks and an edge), and 3 sqrt 3 + 1 = 6.196152
  (recalled, less surely; to 1e-3).
- C5. Shortest paths over the surface of a solid, from a graph of points on the edges (400 per edge)
  joined straight across each face (to 1e-4): unit cube, opposite corners sqrt 5 = 2.236068; centres of
  opposite faces 2; regular tetrahedron of edge 1, midpoints of opposite edges 1; regular octahedron of
  edge 1, opposite corners sqrt 3 = 1.732051. Dudeney's spider and fly (a room 30 by 12 by 12; the
  spider on one end wall on its middle line 1 below the ceiling, the fly on the other end wall on its
  middle line 1 above the floor): 40, against 42 over the ceiling, down the far wall (recalled).
- C6. x'' = u. (a) With |u| <= 1, the least time to bring (x, v) to rest at 0 is v + 2 sqrt(v^2/2 + x) above
  the curve x = -v|v|/2 and -v + 2 sqrt(v^2/2 - x) below it: 2.000000, 3.000000, 2.415476, 3.316590, 2.741657 for the five
  starts (1, 0), (0.5, 1), (-2, 0.5), (0.3, -1.5), (3, -1). Linear programs over 400 steps of constant u
  give the least time within 1%, and their controls are +1 or -1 except at most 2 steps, with one change
  of sign. (b) Minimising the integral of x^2 + u^2: the Riccati equation gives P = [[sqrt 2, 1], [1, sqrt 2]],
  feedback u = -x - sqrt 2 v, closed-loop roots -(1 +- i)/sqrt 2 (to 1e-12).

## Borrowed theorems

Johann Bernoulli, Huygens; Euler and Meusnier on the catenoid, Goldschmidt; Zenodorus; Steiner and
Fermat, the 120-degree rule, Du and Hwang on the regular polygons (as I recall), Smith; Alexandrov on
shortest paths on convex surfaces, Dudeney; Pontryagin and bang-bang control, Kalman's Riccati equation.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
