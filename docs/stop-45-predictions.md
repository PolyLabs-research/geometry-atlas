# Stop 45: statistical mechanics, structure of matter. Predictions

Written 2026-12-12 before any stop-45 code existed. Expected numbers: data/expected/stop-45.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 45 had been
computed. Tables read in full and used here: stop 7's lattices (determinants, kissing numbers, shells; not
repeated here), stop 1's shapes (truncated octahedron 3d-0009, cuboctahedron 3d-0005, hexagon 2d-0004,
24-cell 4d-0007, the cube for the point groups), stop 20's graphs of the five solids.

## What will be built

1. Ising magnets on the five solids' frames: the antiferromagnet's ground states.
2. Ising on the square lattice: Kramers-Wannier, Onsager, Cardy, by transfer matrices.
3. Voronoi cells of stop 7's lattices: crystals' cells as the atlas's polytopes.
4. The 32 crystal classes.
5. Heat capacities of Einstein and Debye.
6. Ice: Pauling's estimate and Lieb's exact count.

## Predictions

- M1. Spins +-1 on the corners of each solid, energy the sum over edges of s_i s_j (an antiferromagnet).
  By enumerating all 2^V configurations: the least energy leaves unsatisfied (equal spins) as few edges as
  half the number of odd faces, since every triangle or pentagon must have one: 2 (tetrahedron), 4 (octahedron), 0 (cube), 10 (icosahedron), 6 (dodecahedron);
  and the number of ground states is twice the number of perfect matchings of the dual solid's frame (each
  ground state's unsatisfied edges cross a perfect matching of the dual): 6 (tetrahedron), 18 (octahedron), 2 (cube), 72 (icosahedron), 250 (dodecahedron)
  (the cube, whose faces are even, is unfrustrated: 2). The perfect matchings themselves (counted afresh):
  3 (tetrahedron), 9 (cube), 36 (dodecahedron), 125 (icosahedron), the last three recalled.
- M2. The square-lattice Ising model with coupling K, by transfer matrices around cylinders of width L up to 14.
  (a) Kramers and Wannier: the self-dual point tanh K* = exp(-2K), K = K*, is K_c = ln(1 + sqrt 2)/2 = 0.4406867935.
  (b) Onsager's ln Z per site, ln(2 cosh 2K) + (1/(2 pi)) integral over (0, pi) of ln((1 + sqrt(1 - k^2 sin^2 t))/2),
  k = 2 sinh 2K/cosh^2 2K: 0.73453081, 1.60181099, 0.92969540 at K = 0.2, 0.8, K_c. The largest eigenvalue's
  ln lambda/L at L = 14 agrees with it to 1e-5 at K = 0.2 and 0.8. (c) At K_c, L^2 (ln lambda/L - Onsager) at L = 14 is
  within 3% of pi c/6 with c = 1/2, that is pi/12 = 0.261799 (Cardy).
- M3. The Voronoi cell (the points nearer one lattice point than any other) of stop 7's lattices: A2, a regular
  hexagon (stop 1's 2d-0004 up to scale); A3 (face-centred cubic), 14 corners, 24 edges, 12 rhombic faces: the dual
  of stop 1's cuboctahedron; A3* (body-centred cubic), stop 1's truncated octahedron up to scale; D4, stop 1's
  24-cell up to scale. Each cell's volume is the square root of stop 7's determinant (to 1e-9); "up to scale" means
  the sorted distances between corners agree after scaling (to 1e-9).
- M4. The crystal classes: finite groups of rotations and reflections in space whose rotations have orders
  1, 2, 3, 4 or 6, found as all subgroups of the cube's symmetry group (stop 1's cube, 48 elements) and of the
  hexagonal prism's (24 elements), told apart by their elements' (determinant, trace): 32 classes (recalled),
  of orders 1 of order 1, 3 of order 2, 1 of order 3, 5 of order 4, 5 of order 6, 5 of order 8, 6 of order 12, 1 of order 16, 4 of order 24, 1 of order 48 (recalled).
- M5. Heat capacity per atom over 3k. Einstein's at T = Theta_E: e/(e - 1)^2 = 0.920674. Debye's at T = Theta_D:
  0.951732 (recalled 0.9517; to 1e-4), with the cube law (12 pi^4/5)(T/Theta)^3 = 233.7818 (T/Theta)^3 at low
  T (within 1e-3 relative at T/Theta = 0.01), both tending to Dulong and Petit's 1 (within 1e-3 at T/Theta = 10).
- M6. Ice: on the square lattice with an arrow on every bond and two arrows in, two out at every vertex,
  the number of configurations per vertex is (4/3)^(3/2) = 1.5396007 (Lieb; recalled), above Pauling's estimate
  3/2. Transfer matrices around cylinders of even width L = 4 to 12: lambda^(1/L) falls with L, stays above
  Lieb's value, and at L = 12 is within 1% of it.

## Borrowed theorems

Ising, Kramers and Wannier, Onsager, Cardy; the duality of frustration and matchings (Toulouse, Barahona, as I
recall it); Voronoi, Wigner and Seitz; the 32 crystal classes (Hessel, Frankenheim); Einstein, Debye,
Dulong and Petit; Pauling; Lieb.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
