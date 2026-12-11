# Stop 35: potential theory. Predictions

Written 2026-12-11 before any stop-35 code existed. Expected numbers: data/expected/stop-35.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it, except where
marked recalled. Nothing of stop 35 had been computed. Tables read in full before writing this: stop 20's
graph_spectra rows for the five solids, stop 25's polygon_capacity (which already holds the polygons'
capacities and conformal radii), stop 34's regular_polygons. Stop 1's corners have edge 2 and are scaled.

Potentials: of electric current on the solids' frames, of a wandering particle inside the polygons, of
gravity round the solids, of charges that repel on a sphere.

## What will be built

1. The solids' graphs as networks of unit resistors.
2. Brownian motion in the regular polygons: where and when it leaves.
3. The gravitational potential of the five solids.
4. Equal charges on a sphere at the corners of the solids.

## Predictions

- V1. Each edge of a solid's graph is a resistor of 1 ohm. (a) The resistance between the two ends of an
  edge is (V - 1)/E: 1/2 (tetrahedron), 5/12 (octahedron), 7/12 (cube), 11/30 (icosahedron), 19/30 (dodecahedron). (b) Between a corner and the corner
  farthest from it: 1/2 (octahedron), 5/6 (cube), 1/2 (icosahedron), 7/6 (dodecahedron); for the cube, at 1, 2, 3 edges apart: 7/12, 3/4, 5/6.
  All exactly, as fractions. (c) The sum of the resistances over all pairs of corners is V times the sum
  of 1/lambda over stop 20's eigenvalues other than 0 (to 1e-9). (d) A walker stepping to a random
  neighbour takes on average E times that resistance to reach the farthest corner: 6 (octahedron), 10 (cube), 15 (icosahedron), 35 (dodecahedron)
  steps, exactly; and with the corner at potential 1 and the farthest at 0 the potentials of the
  layers between (which are the chances of reaching the first before the second) are
  octahedron 1, 1/2, 0; cube 1, 3/5, 2/5, 0; icosahedron 1, 3/5, 2/5, 0; dodecahedron 1, 5/7, 4/7, 3/7, 2/7, 0.
- V2. Brownian motion started at the centre of stop 1's regular polygon with n = 3, 4, 6 sides of length
  1 (the motion whose squared distance from its start grows on average by 2 per unit of time in the
  plane), followed by a million walks on spheres each. (a) The mean time to leave is the largest value
  of stop 34's torsion function: 0.055556, 0.147343, 0.404789 (within 4 standard errors and 0.5%). (b) Each side
  is the exit with frequency 1/n (within 4 standard errors). (c) The chance of leaving through the middle
  half of a side is 1 - n q/pi, where q is the angle at which the integral of (2 sin(n s/2))^(-2/n) from 0
  reaches a quarter of its value at 2 pi/n: -1.000000, -1.000000, -1.000000 for n = 3, 4, 6 (within 4 standard errors).
  (d) The harmonic function inside the polygon that equals log |x| on the boundary takes at the centre
  the value log(R c), R the circumradius and c stop 25's conformal radius for circumradius 1 (finite
  elements, n = 3 to 12, to 1e-6).
- V3. Gravity of the five solids, edge 1, density 1; U(x) is the integral of 1/|x - y| over the solid.
  (a) At the centre U is half the inradius times the potential there of the surface carrying unit
  charge per area (to 1e-9, the two computed separately); for the cube it is 3 log(2 + sqrt 3) - pi/2 =
  2.3800774 (to 1e-8). (b) U at the centre over the value for the ball of the same volume is below 1
  for all five and increases in the order tetrahedron, cube, octahedron, dodecahedron, icosahedron (my
  guess: the order of roundness). (c) Far away U is M/|x| (M the volume) up to a correction whose size
  relative to M/|x|, at its largest over 2,000 directions, falls like |x|^-k with k = 3 for the
  tetrahedron, 4 for the cube and the octahedron, 6 for the icosahedron and the dodecahedron: the
  exponent fitted between 6 and 12 circumradii is within 0.2 of k.
- V4. Unit charges on the unit sphere at the corners of the five solids; energy = the sum of 1/distance
  over pairs. (a) The energies are 3.674235 (tetrahedron), 9.985281 (octahedron), 19.740774 (cube), 49.165253 (icosahedron), 151.798621 (dodecahedron), from stop 1's coordinates (to 1e-9).
  (b) The least energies known for 4, 6, 8, 12, 20 charges are 3.674235, 9.985281, 19.675288, 49.165253, 150.881568 (recalled):
  the tetrahedron, octahedron and icosahedron reach them (to 1e-6); the cube and the dodecahedron lie
  above. (c) All five are at rest (the force on each charge along the sphere is below 1e-10). Moving the
  charges on the sphere, the energy's second-order change has 3 zero directions (turning the whole) and
  is otherwise positive for the tetrahedron, octahedron and icosahedron, and has at least one negative
  direction for the cube and the dodecahedron (the dodecahedron's is recalled less surely). (d) Turning
  the cube's top face by 45 degrees and adjusting the heights of the two squares gives the recalled
  19.675288 (to 1e-6). A descent from a slightly shaken dodecahedron ends below the dodecahedron's
  energy and not below the recalled 150.881568 less 1e-6.

## Borrowed theorems

Kirchhoff; Foster's theorem; walks and resistance (commute time); Kakutani on Brownian motion and
harmonic functions; the conformal map of the disc on a regular polygon (Schwarz and Christoffel);
Newton on the attraction of solids; the multipole expansion and the invariants of the solids' symmetry
groups; Thomson's problem.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
