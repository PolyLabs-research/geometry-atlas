# Stop 48: mechanics of deformable solids. Predictions

Written 2026-12-12 before any stop-48 code existed. Expected numbers: data/expected/stop-48.json. From memory
and hand reasoning; every number below was produced by a script from the formula beside it, and I read the
script's output before committing. Tables read in full and used: stop 1's shapes (f-vectors, circumradii for
edge 1, Schlafli symbols), stop 7's lattices (determinants, kissing numbers), stop 43's design strengths,
stop 31's arithmetic-geometric mean of 1 and sqrt 2 (1.1981402347356).

## What will be built

1. Rigidity of bar-and-joint frames on the edges of stop 1's shapes (rigidity matrix, its rank by singular values).
2. The same frames as spring networks (unit masses, unit springs): their vibration spectra.
3. Elastic constants of nearest-neighbour spring networks on stop 7's lattices, whose neighbour shells are stop 1's shapes.
4. Euler's buckling loads by beam finite elements.
5. Euler's elastica (large bending of a pinned strut) by shooting, against elliptic integrals.
6. Kirsch's hole: the stress around a round hole in a plate pulled one way, by plane finite elements.

Conventions. Edges are the pairs of corners at the shortest distance (their number must equal stop 1's f1).
The rigidity matrix has a row per bar: the unit bar direction at one end, its negative at the other. A rank is
the number of singular values above 1e-9 times the largest; each prediction of a rank includes that none lies
between 1e-9 and 1e-5 times the largest (so the rank is unambiguous). Mechanisms = d V - d(d+1)/2 - rank;
self-stresses = E - rank.

## Predictions

- E1. Frames. (a) For all 16 three-dimensional shapes of stop 1, no self-stress, and the mechanisms number
  3V - 6 - E (= the diagonals needed to cut every face into triangles; reason: the triangulated solid is
  rigid and independent by Dehn and Cauchy, and a subset of independent rows stays independent):
  tetrahedron 0, octahedron 0, cube 6, truncated tetrahedron 12, cuboctahedron 6, icosahedron 0, dodecahedron 24, truncated cube 30, truncated octahedron 30, rhombicuboctahedron 18, icosidodecahedron 24, truncated cuboctahedron 66, truncated dodecahedron 84, truncated icosahedron 84, rhombicosidodecahedron 54, truncated icosidodecahedron 174.
  (b) The regular simplicial shapes in dimensions 3 to 8 (simplices, cross-polytopes, icosahedron, 600-cell)
  are infinitesimally rigid in their own dimension (Whiteley, recalled), with self-stresses g2 = E - dV + d(d+1)/2
  (Kalai, recalled): tetrahedron 0, octahedron 0, icosahedron 0, 5-cell 0, 16-cell 2, 600-cell 250, 5-simplex 0, 5-orthoplex 5, 6-simplex 0, 6-orthoplex 9, 7-simplex 0, 7-orthoplex 14, 8-simplex 0, 8-orthoplex 20.
  (c) Every simple shape (each corner on d edges) of stop 1 in dimensions 4 to 8 with d V <= 2400 (41
  shapes) has no self-stress (d independent bars at each corner), so dV/2 - d(d+1)/2 mechanisms.
- E2. Spring networks, unit masses and unit springs at rest length (stiffness matrix = R^T R). (a) For each of the
  39 regular shapes of stop 1 in dimensions 2 to 8, the uniform swelling is a normal mode with
  omega^2 = degree x edge^2/(2 R^2), from stop 1's circumradius (to 1e-9 absolute, and |K b - omega^2 b| < 1e-9 |b|), and the omega^2 add up to 2E
  (to 1e-9 relative).
  Closed forms (the script checked them against stop 1's circumradii, largest difference 4.1e-14): polygon
  4 sin^2(pi/n), simplex d+1, cube 2, cross-polytope 2(d-1), icosahedron 5 - sqrt 5, dodecahedron 3 - sqrt 5,
  24-cell 4, 600-cell 6/phi^2 = 2.291796, 120-cell 1/phi^4 = 0.145898.
  (b) Regular simplices, d = 2 to 8: omega^2 = d+1 once, (d+1)/2 d times, 1 (d+1)(d-2)/2 times, 0 d(d+1)/2 times
  (R R^T = 2 + half the adjacency of the triangular graph). (c) Cubes, d = 2 to 8: every non-zero omega^2 is 2,
  d 2^(d-1) times, and as many zeros (edges at a corner are perpendicular, so R R^T = 2). Values to 1e-9 absolute;
  multiplicities exact (eigenvalues grouped when within 1e-6).
- E3. Nearest-neighbour springs (k = 1) on stop 7's lattices in its scale (roots of squared length 2), stiffness
  C_ijkl = (1/2V) sum over neighbours of r^2 n_i n_j n_k n_l, V = sqrt(det). Neighbour shells: stop 1's shapes
  (hexagon, square, cuboctahedron, cube, cross-polytopes, 24-cell, the 20-, 40-, 72-, 126- and 240-corner shapes 4d-0006, 5d-0009, 6d-0011, 7d-0011, 8d-0011, each with
  circumradius equal to its edge).
  Each shell has as many corners as stop 7's kissing number. Anisotropy = |C - its isotropic part| / |C|
  (isotropic part: mu (d_ij d_kl + d_ik d_jl + d_il d_jk) with mu = sum of C_iijj / (d(d+2)); Frobenius norms). (a) Isotropic (to 1e-12) exactly when the shell is a 4-design:
  A2, D4, E6, E7, E8, with lambda = mu = N/(sqrt(det) d (d+2)) (to 1e-12 relative): A2 0.433013, D4 0.500000, E6 0.866025, E7 1.414214, E8 3.000000.
  (b) Not isotropic (anisotropy above 1e-3): B2, A3, A3*, B3, B4, A4, D5, B5, B6, B7, B8 (B_n is Z^n scaled). (c) Cubic constants
  C11, C12, C44 in the cube's axes (taken from the shell: the octahedron's corners, the cube's edges, the
  cuboctahedron's square faces): A3 (face-centred) 1, 1/2, 1/2 (ratio 2:1:1); A3* (body-centred) 2/3, 2/3, 2/3 (no resistance to
  C11 - C12 shear); B3 1/sqrt 2, 0, 0 (to 1e-12). Stop 43: 24-cell strength 5, cube and cross-polytopes 3.
- E4. Euler buckling, EI = 1, length 1, 200 Hermite beam elements: pinned-pinned 9.869604
  (pi^2) and its 2nd and 3rd loads 39.478418, 88.826440; clamped-clamped 39.478418;
  clamped-free 2.467401; clamped-pinned 20.190729 (x^2, tan x = x); all to 1e-6 relative.
- E5. The elastica: a pinned strut bent until its ends turn by alpha: load over Euler's = (2K(k)/pi)^2, chord over
  length = 2E(k)/K(k) - 1, k = sin(alpha/2) (load ratios to 1e-8 relative, chords to 1e-8 absolute; a negative chord means the ends
  have passed each other): 30 deg 1.035121, 0.932432; 60 deg 1.151720, 0.741020; 90 deg 1.393204, 0.456947; 120 deg 1.884801, 0.123160; 150 deg 3.105362, -0.222268; 170 deg 5.950490, -0.471434.
  The ends touch (chord 0) at alpha = 130.709911 degrees (2E = K, k = 0.908909), load 2.183379
  times Euler's (to 1e-6). At 90 degrees the load ratio is 2/AGM(1, sqrt 2)^2 = 1.393203930 from stop 31's mean (to 1e-8).
- E6. Kirsch: a plate with a round hole of radius 1, pulled with stress 1 along x, modelled as the quarter ring
  1 <= r <= 40 with the far stress's traction on the rim, symmetry on the axes, plane stress, nu = 0.3, linear
  triangles on a polar grid (240 rings, geometric; 120 sectors). Hoop stress at the hole, by a quadratic through
  the three innermost cells along a sector: 3 at 90 degrees and -1 at 0 degrees, both to 1% (0.03 and 0.01; my estimate
  is that the finite rim moves them about 0.1%).

## Borrowed theorems

Maxwell's count; Cauchy, Dehn, Alexandrov, Whiteley (rigidity); Kalai (stresses = g2); Euler's formula;
spherical designs and isotropic tensors; Cauchy-Born for Bravais lattices; Euler buckling; Kirchhoff's elastica
and Legendre's integrals; Gauss's arithmetic-geometric mean; Kirsch 1898; Michell (stress free of nu).

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
