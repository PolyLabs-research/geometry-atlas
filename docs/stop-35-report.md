# Stop 35 report: potential theory

2026-12-11. Predictions: docs/stop-35-predictions.md (commit f00a1b9, before any code). Amendment 1:
docs/stop-35-amendment-1.md (commit da13376, also before any code). Verdicts: data/potential/judge.json.
Sources: docs/sources.md rows 753 to 768.

## Result

4 of 4 held, V2 with the three numbers of amendment 1.

| | Prediction | Result |
|---|---|---|
| V1 | The solids' graphs as resistor networks: resistances, walks, potentials | held (19 rows) |
| V2 | Brownian motion in the polygons: when and where it leaves; the Green's function at the centre | held (13) |
| V3 | Gravity of the five solids: at the centre, against the ball, far away | held (5) |
| V4 | Charges on a sphere at the solids' corners | held (7) |

Three slips of mine, on the record (imprecision 28).

a. Numbers committed unread. The script that wrote the predictions printed -1 for the three chances of
   V2 (c), and I committed without reading that line. The rule in the text was right; my integral ran
   up to the next corner, where the integrand is infinite. Amendment 1 gives the numbers from the same
   rule (0.857845, 0.728113, 0.628945) and was committed before any code. The judged V2 uses them.
b. A rule too coarse. For the potential at a solid's centre I first used 16 quadrature points a side.
   For the tetrahedron that was off by 9e-9, and V3 (a) says 1e-9. With 48 points the two sides agree to
   2e-15. The first value is kept in the table. Seen in the first build's output, before the judge
   existed.
c. A sample I disturbed. The first build's walks left through the middle half a little less often than
   predicted for all three polygons (1.5, 1.0 and 1.0 standard errors low). To see whether that was
   chance I added a second sample to the build, which moved the random numbers of the first. I noticed,
   gave the second sample its own generator, and the judged run is the first build's again. The moved
   run also passed (its worst figure: one side of the hexagon 3.2 standard errors from 1/6). Ten
   million further walks give 0.857854 for the triangle and 0.728121 for the square, within 0.1
   standard errors of the prediction: the low values were chance.

What each check is worth. V1 is exact arithmetic in fractions against values worked out by hand
(Foster's rule, the layer argument) and against stop 20's eigenvalues. In V2 the exit times test stop
34's finite elements by a quite different method, at the level of 3 parts in 10,000; the chances test
the conformal map to 5 parts in 10,000 (and to 1 in 10,000 with the further walks); (d) is a third
computation of stop 25's conformal radii. In V3 the two sides of (a) are computed by different tools
(a volume rule; stop 25's exact potential of a triangle); the order in (b) was a guess that could have
failed; the windows in (c) were wide (0.2) and the values fell within 0.03. In V4 the least energies
are recalled numbers confirmed by a source; that the cube and the dodecahedron are saddles was less
sure and held.

No self-test was run before the build.

## What was built (data/potential/)

- resistances (14: every distance in every solid), networks (5).
- brownian_exits (3), green_at_the_centre (10).
- gravity (5).
- charges (5).

## The pieces, in plain terms

Networks. Make each edge of a solid a 1-ohm resistor. Between the ends of an edge the resistance is
(V - 1)/E: 1/2, 5/12, 7/12, 11/30, 19/30 for the tetrahedron, octahedron, cube, icosahedron,
dodecahedron. Across the cube it is 7/12, 3/4, 5/6 at 1, 2, 3 edges; across the dodecahedron 19/30,
9/10, 16/15, 17/15, 7/6. The same numbers govern a random walk: from a corner to the opposite corner
takes on average 6, 10, 15, 35 steps (octahedron, cube, icosahedron, dodecahedron), and the chance of
reaching one corner before its opposite, seen from the layers between, is 3/5 and 2/5 for the cube and
5/7, 4/7, 3/7, 2/7 for the dodecahedron.

A particle wandering in a polygon. Started at the centre of the triangle, square or hexagon of side
1, Brownian motion leaves after 0.0556, 0.1473, 0.4047 units of time on average: the height of stop
34's torsion function at the centre, which is the same problem. It leaves by each side equally often,
but not evenly along a side: the corners are hard to reach, and the middle half of a side takes 85.8%,
72.8% and 62.9% of the exits (it would be 50% for a circle).

Gravity. At the centre of a solid the potential is half the inradius times the potential of its
surface: 2.380077 for the unit cube. Measured against a ball of the same volume it is 0.9440
(tetrahedron), 0.9843 (cube), 0.9871 (octahedron), 0.9970 (dodecahedron), 0.9979 (icosahedron): the
ball gathers its mass closest. Far away every solid pulls like a point, and the first sign of its
shape fades with the 3rd power of the distance for the tetrahedron, the 4th for the cube and
octahedron, the 6th for the icosahedron and dodecahedron, the degrees of the simplest polynomials
their symmetries allow.

Charges on a sphere. Equal charges at the corners of each solid are at rest. For 4, 6 and 12 charges
the tetrahedron, octahedron and icosahedron are the best arrangements known (3.674235, 9.985281,
49.165253). The cube (19.740774) and the dodecahedron (151.798621) are not: each sits on a saddle,
with 2 and 8 directions in which the energy falls. Turning one face of the cube by 45 degrees and
letting the squares settle gives 19.675288, and a shaken dodecahedron slides down to 150.881568.

## Joins to earlier stops

- Stop 1: corners of the polygons and solids. Stop 20: eigenvalues of the solids' graphs.
- Stop 25: conformal radii of the polygons; its exact potential of a triangle; its faces of a solid.
- Stop 34: the torsion function's largest value; its finite elements.
- Stop 33's graph of a solid; stop 32's ordering of a polygon's corners.

## Not predicted, read from the data

- Resistances at every distance: icosahedron 11/30, 7/15, 1/2; dodecahedron 19/30, 9/10, 16/15, 17/15,
  7/6. Sums over all pairs: 3, 13/2, 58/3, 28, 548/3.
- The settled twisted cube has its squares at height 0.5604 (the cube's are at 0.5774).
- The cube's steepest descent is -0.360 against a smallest stiffness of 1.94; the dodecahedron's -2.18.
- The largest far-field correction at 6 circumradii: 1.8e-4 (tetrahedron), 1.9e-5 (octahedron), 2.0e-5
  (cube), 2.3e-7 (icosahedron), 2.7e-7 (dodecahedron).
- A second million walks: mean times 0.05554, 0.14729, 0.40481; middle halves 0.85756, 0.72774, 0.62868.

## Limits

1. Walks stop within 1e-7 of the boundary; a million per polygon, so 3 to 5 parts in 10,000.
2. Three polygons for the walks; the solids' graphs only (no other networks).
3. The far field is sampled in 2,000 directions at three distances; the exponent is one fit.
4. "Saddle" is read from the second-order change of the energy at the solid; the descent from the
   dodecahedron is one run and ends with a force of 3e-6 left.
5. Nothing on capacity here (stop 25 has it), on fine topology, or on potentials in other kernels.
6. Not found in a source (rows 753, 754, 759, 761, 762, 763, 765, 766): Foster's rule, the solids'
   resistances, the exit time as torsion, the chances by the middle half, the two identities at the
   centre, the ball's extremal property, the far-field powers. All but the ball's property are
   covered by computation.

## Reproduce

    uv run python -m atlas.stop35.build   # about 25 seconds; needs the data of stops 1, 20, 25, 34 and tools of stops 25, 32, 33, 34
    uv run python -m atlas.stop35.judge
