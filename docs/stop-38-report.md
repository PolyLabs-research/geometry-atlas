# Stop 38 report: geophysics

2026-12-12. Predictions: docs/stop-38-predictions.md (commit d7ccec3, before any code; the script's output
read before committing). No amendment. Verdicts: data/geophysics/judge.json. Sources: docs/sources.md rows
806 to 821.

## Result

6 of 6 held. No prediction was changed. The first build ran through without a change to any tool.

| | Prediction | Result |
|---|---|---|
| T1 | Maclaurin's spheroids from direct potentials; the fastest one; Jacobi's branch; the Earth's flattening | held (8 rows) |
| T2 | Gravity above a buried cube: Gauss's mean, weaker over faces, the 4th power | held (5) |
| T3 | Geodesic grids from the icosahedron: counts, neighbours, areas | held (18) |
| T4 | Four maps: which keep shapes, which keep areas, great circles on the gnomonic map | held (5) |
| T5 | The shadow of a slow core | held (6) |
| T6 | Equilibrium tides of Moon and Sun | held (2) |

One slip of mine, on the record (imprecision 31). T5 says 100,001 rays; my first build traced 14,001.
I saw it on re-reading the prediction after the first judge run; the build now traces 100,001 and the
numbers moved in the fourth decimal. Also: the rays' take-off angles are spaced evenly in the angle at
which they meet the core, not evenly in themselves. Evenly spaced take-off angles miss the grazing
rays and would put the shadow's far edge at 138.82 degrees instead of 137.67. The prediction did not
say which spacing; it should have.

What each check is worth. T1 (a) is the strongest: the surface potential of a spheroid is computed
from nothing but chords through the body, and Maclaurin's formula comes out to 2e-14 with the surface
level to 8e-15. T1 (c) finds Jacobi's branch by building a slightly three-axis body in equilibrium;
the short axis was predicted by a symmetry argument and met to 1e-7. T1 (d) is arithmetic on recalled
constants. T2 (b, c) and T3 (c) were hand calculations with their tolerances derived beforehand (the
3% for the grid was from an estimate of 1.1/nu; the data give 1.7% at nu = 64, as estimated). T4 tests
formulas against numerical derivatives. T5 sets a formula of mine against rays traced by vectors. T6's
first clause is arithmetic; its second compares it with the exact potential.

No self-test was run before the build.

## What was built (data/geophysics/)

- maclaurin (5), buried_cube (5), geodesic_grids (18), maps (4), core_shadow (6), tides (2).

## The pieces, in plain terms

A spinning fluid planet. A uniform fluid body spinning steadily is flattened, and its surface must be
level: gravity plus the centrifugal effect the same everywhere on it. Computing the gravity directly
gives Maclaurin's relation between spin and flattening. The spin cannot exceed
Omega^2 = 0.4493 pi G rho, reached at eccentricity 0.930. Beyond eccentricity 0.8127 a second family
exists, with three unequal axes (Jacobi): a body with equatorial axes 1 and 0.999 balances at a short
axis of 0.58243. A uniform Earth would be flattened by 1/231.9; the real one, denser towards the
centre, by 1/298.3, and Radau and Darwin's rule from its moment of inertia gives 1/299.0.

A buried cube. From far off a cube pulls like a point. Closer in, it pulls a little less straight
above a face (by 0.09% at 3 edge lengths) and a little more along a diagonal (0.06%), because its
corners stick out. The difference fades with the fourth power of distance, and averaged over all
directions it vanishes exactly.

Geodesic grids. Cutting each face of the icosahedron into nu^2 triangles and pushing the corners out
to the sphere gives a grid of 10 nu^2 + 2 points, each with six neighbours except the icosahedron's
own 12 corners, which keep five. The triangles are not equal: those at the middle of a face are
largest, and the ratio of largest to smallest climbs with nu (1.20, 1.52, 1.74, 1.86, 1.93, 1.96 for
nu = 2 to 64) towards 1.9928.

Maps. Mercator's map keeps shapes and blows areas up by 1/cos^2 of the latitude (32 times at 80
degrees). Lambert's cylindrical map keeps areas and squashes shapes by the same factor. The
stereographic map keeps shapes. The gnomonic map shows every great circle as a straight line. None
does everything.

The core's shadow. In a planet with a slower core, rays that miss the core reach 113.78 degrees from
the source. Rays that enter are bent, and come up no nearer than 137.68 degrees. Between the two
nothing arrives directly. (The real Earth's shadow is from about 104 to 140 degrees, its mantle not
being uniform.)

Tides. An ocean following the Moon's pull would rise and fall by 0.535 m, and 0.246 m for the Sun:
46% as much. Using the Moon's exact potential, high water under the Moon is 0.363 m and on the far
side 0.351 m, and the range is 1.1% more.

## Joins to earlier stops

- Stop 1: the cube, the icosahedron and the dodecahedron (the middles of the icosahedron's faces
  point exactly at the dodecahedron's corners in stop 1's coordinates).
- Stop 35: its rule for integrals over a solid. Stop 34: its cutting of triangles. Stop 25: faces.

## Not predicted, read from the data

- With axes 1 and 0.99 the three-axis body balances at a short axis of 0.57979 and a rate of
  0.374215: the rate falls along Jacobi's family.
- The cube's shortfall above a face: 4.4e-3, 8.8e-4, 2.8e-4, 5.6e-5, 1.8e-5 at distances 2, 3, 4, 6, 8;
  the excess along a diagonal is about 0.7 of it, with exponent -4.05.
- The least total angle of a ray through the core is 174.295 degrees, at an incidence of 32.57
  degrees: rays through the middle of the core come up just short of the antipode.
- The exact Moon tide is 12 mm higher under the Moon than opposite it.

## Limits

1. Uniform bodies only: no layered planet, no Clairaut equation solved.
2. One three-axis figure near the branch and one further along; Jacobi's family is not traced.
3. The grid is the plain one (flat cut, then pushed out); equal-area variants are not built.
4. Two uniform shells for the seismic rays; the real Earth's speeds vary with depth.
5. Tides are the equilibrium ones; real tides are a response of ocean basins.
6. Not found in a source (rows 806, 809, 810, 812, 813, 815, 821): Maclaurin's formula as such,
   the short-axis rule near the branch, Newton's 1/230, Gauss's mean, the cube's pull, the grid's
   limit, the tide ranges. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop38.build   # about 3 seconds; needs the data of stop 1 and tools of stops 25, 34, 35
    uv run python -m atlas.stop38.judge
