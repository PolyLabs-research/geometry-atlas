# Stop 45 report: statistical mechanics, structure of matter

2026-12-12. Predictions: docs/stop-45-predictions.md (commit fc14af1, before any code). No amendment.
Verdicts: data/matter/judge.json. Sources: docs/sources.md rows 914 to 928.

## Result

5 of 6 held. M5 failed on one clause and is kept as failed. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| M1 | Antiferromagnets on the five solids: ground states = twice the dual's perfect matchings | held (5 rows) |
| M2 | Square-lattice Ising: Kramers-Wannier, Onsager, Cardy, by transfer matrices | held (15) |
| M3 | Voronoi cells of stop 7's lattices are stop 1's polytopes | held (4) |
| M4 | The 32 crystal classes and their orders | held (10) |
| M5 | Heat capacities of Einstein and Debye | FAILED (5) |
| M6 | Square ice: Lieb's count against Pauling's | held (5) |

The failure. M5 says the heat capacity per atom, over 3k, follows (12 pi^4/5)(T/Theta)^3 at low
temperature. That coefficient belongs to C/(N k); measured over 3 N k it is (4 pi^4/5), a third as large.
I recalled the coefficient correctly (Wikipedia gives it for C/(N k)) and attached it to the wrong
normalisation in the same sentence. The computed ratio is exactly 1/3. The other clauses of M5 held:
Debye's value 0.951732 at T = Theta, Einstein's 0.920674, and both within 1e-3 of Dulong and Petit's
1 at ten times Theta.

One more note (part of imprecision 36): my first build left the check of the ice count's half-filled
block against the whole transfer matrix as a placeholder; I wrote it before the judge ran, and the two
agree for widths 4, 6, 8.

What each check is worth. M1 is the find of this stop. By enumerating every spin configuration (2^20
for the dodecahedron), the antiferromagnet's ground states number 6, 18, 2, 72 and 250. Each ground
state's unsatisfied edges cross exactly one edge of each odd face, forming a perfect matching of the
dual frame. The perfect matchings, counted afresh, are 3, 9, 36 and 125. M2's Onsager formula was
recalled and matches transfer matrices to 6e-10 away from the critical point. At it the value is
2G/pi + (1/2) ln 2. Cardy's correction came within 0.3%. M3 compares Voronoi cells with stop 1's
coordinates to 7e-16 and their volumes with stop 7's determinants to 1e-9. M4 counts subgroups
exactly. M6's transfer matrices are exact; the 1% at width 12 was met with 0.36%.

No self-test was run before the build.

## What was built (data/matter/)

- antiferromagnets (5), ising_strips (15), voronoi_cells (4), crystal_classes (10),
  heat_capacities (5), ice (5).

## The pieces, in plain terms

Frustrated magnets. Put a tiny magnet at each corner of a solid, each wanting to point opposite to
its neighbours. On the cube that is possible. On a triangle it is not: one pair must agree. On the
tetrahedron, octahedron, icosahedron and dodecahedron at least one edge of every face is unhappy. The
best arrangements are exactly as many as twice the ways of pairing up the faces of the dual solid:
6, 18, 72 and 250. The cube has 2.

The square-lattice magnet. Onsager solved it in 1944. The temperature where it orders is fixed by a
symmetry between hot and cold (Kramers and Wannier): K_c = 0.4406868. Computing it exactly on rings
of width up to 14 reproduces Onsager's free energy to 1e-9 away from that point. At it, the free energy
is off by pi/(12 L^2) per site, the signature of a critical system with central charge 1/2.

Cells of crystals. The region of space nearer one atom than any other, in stop 7's lattices: a regular
hexagon for the plane's densest lattice; the rhombic dodecahedron (the dual of stop 1's cuboctahedron)
for the face-centred cubic one; stop 1's truncated octahedron for the body-centred cubic one; and stop 1's
24-cell for the four-dimensional D4. Each cell's volume is the square root of stop 7's determinant.

Crystal symmetry. A crystal can have rotations only of order 1, 2, 3, 4 or 6. All the groups of rotations
and reflections built from those, found inside the symmetries of the cube and of the hexagonal prism, fall
into 32 classes: 1 of order 1, 3 of order 2, ..., 4 of order 24 and 1 of order 48.

Heat. Einstein's model of a solid has 92.1% of the classical heat capacity at its characteristic
temperature, Debye's 95.2%; both reach the classical value at high temperature, and Debye's falls as the
cube of the temperature when cold.

Ice. Each water molecule in ice has two hydrogens close and two far, and many arrangements obey that rule.
Pauling estimated 1.5 per molecule. Lieb found exactly 1.5396 for the square-lattice version, and rings of
width 4 to 12 approach it from above: 1.589, 1.562, 1.552, 1.548, 1.545.

## Joins to earlier stops

- Stop 1: the five solids, the hexagon, cuboctahedron, truncated octahedron, 24-cell, the cube's
  symmetries. Stop 7: the lattices and their determinants. Stop 20/41: the solids' frames.

## Not predicted, read from the data

- The octahedron has 8 perfect matchings (the dual of the cube, which is unfrustrated).
- The cube's group of 48 has 98 subgroups, the hexagonal prism's of 24 has 54.
- Ising differences at width 14: 3.7e-10 (K = 0.2), 5.6e-10 (K = 0.8); at K_c, L^2 times the difference runs
  0.2664, 0.2643, 0.2633, 0.2629, 0.2626 for L = 6 to 14, falling towards pi/12 = 0.2618.
- The ice counts at width L exceed Lieb's by 3.2%, 1.4%, 0.81%, 0.52%, 0.36%; the c = 1 correction exp(pi/(6 L^2)) - 1
  gives 3.3%, 1.5%, 0.82%, 0.52%, 0.36%.

## Limits

1. Ising ground states only (no temperature) on the five solids.
2. Strips to width 14 for Ising, 12 for ice; finite-size corrections read, not fitted.
3. Voronoi cells for four lattices; the crystal classes told apart by (determinant, trace) multisets.
4. Model heat capacities, not real materials.
5. Not found in a source (rows 915, 924, 926): the matching duality, the class counts by order, Debye's
   0.952. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop45.build   # about 5 seconds; needs the data of stops 1, 7 and tools of stops 10, 20, 25, 29, 41
    uv run python -m atlas.stop45.judge
