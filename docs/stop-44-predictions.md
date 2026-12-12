# Stop 44: probability theory. Predictions

Written 2026-12-12 before any stop-44 code existed. Expected numbers: data/expected/stop-44.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 44 had been
computed. Tables read in full and used here: stop 20's graph_spectra, stop 35's networks (resistances,
hitting times), stop 25's solid_capacities (the mean-curvature radius, which is half the mean width).

## What will be built

1. Random walks on the polytopes' graphs: return, hitting and cover times.
2. The ballot problem; Polya's walk in three dimensions.
3. Buffon's needle and Cauchy and Crofton's formulas on the atlas's polygons and solids.
4. The central limit theorem for dice shaped as the five solids (Berry and Esseen).
5. Polya's urn.
6. Spanning trees and the chance that a random part of a solid's frame stays connected.

## Predictions

- P1. A walk stepping to a random neighbour. (a) On each of the 23 graphs the mean time to come back to the
  start is the number of corners (exact, by linear equations in fractions; Kac). (b) For the five solids the
  mean time from a corner to the farthest one is stop 35's 3, 6, 10, 15, 35, and between
  any two corners the mean there-and-back time is 2E times stop 35's resistance (exact). (c) The mean time to
  visit every corner of the tetrahedron is 3(1 + 1/2 + 1/3) = 11/2; for the octahedron, cube and icosahedron
  (computed exactly over the states (corners visited, position)) it lies between the largest hitting time and
  that times 1 + 1/2 + ... + 1/(V - 1) (Matthews).
- P2. (a) A ballot with a votes for A and b < a for B, counted in random order: A stays ahead throughout with
  chance (a - b)/(a + b), by counting all orders, a + b <= 20. (b) Polya: a walk on the cubic lattice returns
  to its start with chance 1 - 1/u, u = (sqrt 6/(32 pi^3)) Gamma(1/24) Gamma(5/24) Gamma(7/24) Gamma(11/24)
  = 1.516386059 (Watson; recalled), that is 0.340537330 (recalled 0.3405373296); u computed independently as
  the integral of exp(-t) I_0(t/3)^3 over t > 0 agrees to 1e-7.
- P3. Lines 1 apart. (a) A needle of length 1/2 crosses one with chance 1/pi; stop 1's regular n-gons of
  circumradius 0.4, thrown at random, meet a line with chance perimeter/pi: 0.66159, 0.72025, 0.74839, 0.76394, 0.77341, 0.77960, 0.78385, 0.78691, 0.78917, 0.79089 for
  n = 3 to 12 (Cauchy and Crofton; a million throws each, within 4 standard errors). (b) The mean width of each
  of the five solids (edge 1), averaged over a million random directions, is twice stop 25's mean-curvature
  radius: 0.912260 (tetrahedron), 1.500000 (cube), 1.175480 (octahedron), 2.643123 (dodecahedron), 1.742096 (icosahedron) (within 4 standard errors); the cube's is 3/2.
- P4. The sum of n throws of a fair die with k faces (k = 4, 6, 8, 12, 20), by exact convolution: the largest
  distance between its distribution function and the normal one is below 0.4748 rho/(sigma^3 sqrt n) for
  n = 1 to 50 (Berry and Esseen with Shevtsova's constant; recalled), and sqrt(n) times it at n = 50 is within 3%
  of 1/(2 sigma sqrt(2 pi)), half a jump of the lattice: 0.17841, 0.11680, 0.08706, 0.05778, 0.03459.
- P5. Polya's urn starting with one red and one blue ball, drawing and returning with another of the same
  colour: after n draws the number of reds added is equally likely to be 0, 1, ..., n (exact fractions, n up to
  30). Starting with two red and one blue, the share of red after 1,000 draws (100,000 urns) has mean 2/3 and
  variance near that of Beta(2, 1), 1/18 (within 4 standard errors and 3%).
- P6. (a) The number of spanning trees is the product of stop 20's non-zero eigenvalues over the number of
  corners (Kirchhoff), equal (to 1e-9 relative) to an exact whole-number determinant for the 21 graphs
  with at most 128 corners; the icosahedron and the dodecahedron both have 5,184,000. (b) Keeping each edge
  with chance p: the chance that the tetrahedron's frame stays connected is
  16 p^3 q^3 + 15 p^4 q^2 + 6 p^5 q + p^6, 19/32 at p = 1/2; for the octahedron and cube, counted over all 4,096
  edge sets, the lowest coefficient is the number of spanning trees. (c) The icosahedron's frame stays connected
  more often than the dodecahedron's at p = 0.3, 0.5, 0.7 (100,000 trials each).

## Borrowed theorems

Kac; Chandra and others on commute times; Matthews; Bertrand's ballot theorem; Polya and Watson; Buffon,
Cauchy and Crofton; Berry, Esseen, Shevtsova; Polya's urn and de Finetti; Kirchhoff's matrix-tree theorem.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
