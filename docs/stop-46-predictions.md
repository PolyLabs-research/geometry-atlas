# Stop 46: biology and other natural sciences. Predictions

Written 2026-12-12 before any stop-46 code existed. Expected numbers: data/expected/stop-46.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 46 had been
computed. Tables read in full and used here: stop 38's geodesic_grids, stop 40's steiner_trees (the counts of
topologies), stop 33's lucas_open_sets, stop 1's icosahedron.

## What will be built

1. Virus capsids: Caspar and Klug's icosahedral lattices.
2. Phyllotaxis: Vogel's sunflower and the golden angle.
3. Predators and prey; an epidemic.
4. Fixation of a new gene (Moran, Wright and Fisher, Kimura).
5. Murray's law for a branching vessel.
6. Phylogenetic trees counted, against stop 40's Steiner topologies.

## Predictions

- B1. For whole numbers h >= 1, k >= 0, the triangular lattice folded onto stop 1's icosahedron (each face the
  lattice triangle with corners 0, (h, k) and its turn by 60 degrees) gives, pushed out to the sphere, a
  triangulation with 10T + 2 corners, 30T edges, 20T triangles, T = h^2 + hk + k^2, and every corner with six
  neighbours except 12 with five, for the 14 pairs with T <= 31: T = 1, 3, 4, 7, 9, 12, 13, 16, 19, 21, 25, 27, 28, 31. A capsid of
  that kind holds 60T proteins in 12 pentamers and 10(T - 1) hexamers. For k = 0 the corners are stop 38's
  grid of nu = h (12, 42, 92, 162, 252). The possible T up to 100
  (Loeschian numbers) are 36: 1, 3, 4, 7, 9, 12, 13, 16, 19, 21, 25, 27, 28, 31, 36, 37, 39, 43, 48, 49, 52, 57, 61, 63, 64, 67, 73, 75, 76, 79, 81, 84, 91, 93, 97, 100.
- B2. Vogel's sunflower: seed n at angle n times the golden angle 360(2 - phi) = 137.5077640500 degrees, radius sqrt n,
  n = 1 to 3,000. For every seed from n = 50 on, the index difference to its nearest neighbour is a Fibonacci
  number; and across all seeds those differences are consecutive Fibonacci numbers (stop 33's L(2n) are the
  Lucas numbers beside them).
- B3. (a) x' = x(1 - y), y' = y(x - 1): x - ln x + y - ln y stays constant (to 1e-10 relative over 50 periods) on every
  orbit; small orbits round (1, 1) take 2 pi (to 1e-3 from (1.01, 1)), larger ones longer. (b) The epidemic
  S' = -2 S I, I' = 2 S I - I (R0 = 2) from I = 1e-6: the infections peak when S = 1/R0 = 1/2 (to 1e-5), at
  I = 1 - 1/R0 - ln(R0)/R0 = 0.153426 (to 1e-5), and in the end a share z = 1 - exp(-R0 z) = 0.796812 has been
  infected (to 1e-5).
- B4. (a) Moran's process with N = 10 and a mutant of fitness r = 11/10: one mutant takes over with chance
  (1 - 1/r)/(1 - r^-N) = 2357947691/15937424601 = 0.14795036, exactly (fractions). (b) Wright and Fisher, haploid, N = 100: a neutral mutant
  fixes with chance 1/N = 0.01 (to 1e-12); with advantage s = 0.01, with chance within 3% of Kimura's
  (1 - exp(-2s))/(1 - exp(-2Ns)) = 0.022901 (by iterating the exact Markov chain).
- B5. A vessel carrying flow 2 from (0, 0) splits into two carrying 1 each to (-1, 3) and (1, 3); each piece costs
  its length times (flow^2/radius^4 + radius^2) (Poiseuille's power and the blood's volume). Minimising over the
  junction and the three radii: radii in Murray's ratio, daughter over parent 2^(-1/3) = 0.793700526
  (r_0^3 = r_1^3 + r_2^3; to 1e-6); each daughter turned from the parent by arccos(2^(-1/3)) = 37.46731 degrees, so
  74.93462 between them (to 1e-4); the junction at height 1.695234. With equal costs per length it
  would be stop 40's 120 degrees.
- B6. Binary trees with n labelled leaves and no root, built by adding leaves one at a time and told apart
  by their splits: (2n - 5)!! = 1, 3, 15, 105, 945, 10395 for n = 3 to 8, the same as stop 40's counts of full Steiner topologies
  (1, 3, 15, 105, 945, 10395).

## Borrowed theorems

Caspar and Klug; Euler's formula; Vogel, and the golden angle's continued fraction; Lotka and Volterra;
Kermack and McKendrick; Moran, Wright, Fisher, Kimura; Murray; Cavalli-Sforza and Edwards, Felsenstein on
counting trees.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
