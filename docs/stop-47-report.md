# Stop 47 report: classical thermodynamics, heat transfer

2026-12-12. Predictions: docs/stop-47-predictions.md (commit 19dc333, before any code). No amendment.
Verdicts: data/thermo/judge.json. Sources: docs/sources.md rows 941 to 961.

## Result

5 of 5 held, on the first judged build. Three slips in my tool code, none in a prediction (imprecision 37):
the first critical-point solver drifted off to huge volumes, where its residuals fade to 0 (caught in a test
before the build); the spinodal helper returned its two pressures in swapped order and crashed the first build
in its last section; the view-factor summary grouped face pairs by angle rounded to 6 decimals, which split the
opposite faces of the icosahedron and dodecahedron into two groups (an unjudged table). After both fixes the
build was rerun from the same seeds; the judge's output was byte for byte the same.

| | Prediction | Result |
|---|---|---|
| H1 | Carnot, Otto, Diesel integrated along their strokes; 10,000 random T-S cycles never beat Carnot | held (10,004 rows) |
| H2 | Heat on the five solids' surfaces dies away at stop 34's first note | held (5) |
| H3 | The Stefan problem: melting front at 2 lambda sqrt t, lambda = 0.620063 | held (3) |
| H4 | View factors: cube 0.199825 (opposite) and 0.200044 (adjacent), tetrahedron 1/3 | held (42) |
| H5 | Van der Waals: critical point (1, 1, 1), Z_c = 3/8, saturation pressure 0.647 at T = 0.9 | held (12) |

What each check is worth. H1: each stroke is integrated numerically; the three efficiencies equal the textbook
formulas to 12 digits, the first law closes to 2e-15 and Clausius's integral of dQ/T to 5e-16. The random cycles
are a weak test of the bound: the best of 10,000 reaches only 0.534 (the rectangle reaches 0.7 exactly). H2 is
sharp: on all five solids the measured rate sits 2.1e-6 above the mesh's own note, which is the predicted
time-step term 0.005^2/12 = 2.08e-6, so any error in the solver above about 1e-5 would have shown. Against stop
34's extrapolated notes the rate is 0.02% (dodecahedron) to 0.32% (tetrahedron) high: that is the mesh's error
at 16 cuts, well inside the 1% allowed. H3 is a weak check as written: the front was within 2.1e-5 of Neumann's
at all 20 times measured, where 1% was allowed. H4: the largest of 42 face pairs is 2.95 standard errors off;
Hottel's value was recalled, and the ray tracing confirms it independently (pooled 0.19998 +- 0.00016). H5: the
critical point is found by a solver started away from it, to 1e-15; Z_c is 3/8 to 9e-16 for 11 gases whose a, b and
R span several orders of magnitude; the saturation pressure 0.646998 matches Johnston's published table, which
also agrees with my liquid and gas volumes at all 9 temperatures we share, to its 4 figures.

No self-test was run before the build apart from the small checks of the van der Waals and Neumann tools.

## What was built (data/thermo/)

- cycles (3), cycle_strokes (12), ts_polygons (10,000), surface_heat (105), surface_heat_rates (5),
  stefan_front (20), view_factors (610 face pairs), view_factor_classes (14), vdw_critical (11),
  vdw_coexistence (17); build_log.json holds the rectangle, Neumann's lambda and Hottel's value.

## The pieces, in plain terms

- Heat engines. A gas is squeezed, heated, let expand and cooled; the share of the heat put in that comes out
  as work is the efficiency. Integrating along each stroke gives Carnot 0.7 (between temperatures 1 and 0.3),
  Otto 0.5647 (petrol engine, squeeze ratio 8), Diesel 0.6316 (squeeze 18, fuel burning while the volume doubles).
  Drawn with temperature against entropy, any engine is a closed loop whose area is the work; Carnot's is the
  rectangle, and no loop squeezed between the same two temperatures does better.
- Heat on the solids. All the heat starts at one corner of a hollow solid's surface and spreads. Late on, the
  unevenness shrinks by the same factor in each unit of time, and that rate is the surface's lowest note from
  stop 34: about 13.2 for the tetrahedron down to 1.22 for the dodecahedron. Big, round surfaces even out slowly.
- Melting. A block of ice at 0 degrees, warmed from one face: the melted layer grows like the square root of time,
  2 x 0.620 x sqrt t, from a classical formula of Neumann's, and a plain grid method that only tracks how much
  heat each cell holds lands on the same front to 0.002%.
- Radiation inside a solid. Each face glows evenly; what share of its light lands on each other face? For a cube,
  0.1998 on the opposite face and 0.2000 on each of the four neighbours; for the tetrahedron one third each.
- Van der Waals's gas. Two corrections to the ideal gas (molecules take up room and attract) give a critical
  point where liquid and gas stop being different, at p V / (R T) = 3/8 for every gas, and below it Maxwell's
  equal areas give the boiling pressure: 0.647 of the critical pressure at 0.9 of the critical temperature.

## Joins to earlier stops

- Stop 34's surface notes and meshes (H2 runs on its middle mesh and decays at its notes); stop 1's solids and
  stop 25's faces (view factors, the hot corner); stop 36's ray tracing in spirit (cosine-weighted rays).

## Not predicted, read from the data

- View factors of all five solids (pooled by the angle between the faces' normals): the cube (0.2000 adjacent,
  0.1998 opposite) and the dodecahedron (0.09083 adjacent, 0.09098 next, 0.09096 opposite) are within 0.2% of
  even shares 1/5 and 1/11. The octahedron (0.1369, 0.1488, 0.1428) spreads 8% about 1/7 and the icosahedron
  (0.0479 to 0.0548) 13% about 1/19. Inside a sphere every patch sends its light in proportion to the other
  patch's area (from memory, not checked): the square- and pentagon-faced solids come close to that, the
  octahedron and icosahedron do not (the tetrahedron is even by symmetry).
- Of the 10,000 random T-S cycles, 49.85% run as engines (positive work); the best is a four-cornered one at
  0.534, and no cycle reaches more than 0.875 of the Carnot limit of its own temperature range.
- The mean temperature on each surface stays fixed to 1e-16; for the tetrahedron it is exactly 1/1024, the
  corner's share of the area at 16 cuts. The mesh keeps the first note threefold to 3e-14.
- Van der Waals's coexistence from T = 0.6 (pressure 0.087, gas 39 times the liquid's volume) to 0.99.

## Limits

1. Ideal gas with fixed gamma; every stroke reversible; no friction or heat leaks.
2. Heat on one mesh (16 cuts); against stop 34 the difference is this mesh's error.
3. One-phase Stefan problem at Stefan number 1, on one grid.
4. View factors only between flat faces of convex solids, by a million rays per face (standard error about 1e-4).
5. Van der Waals is a model, not a real gas; Maxwell's rule is taken as given.
6. Not found in a source (rows 948, 951, 955, 956): Neumann's lambda at St = 1, Crank-Nicolson's error term, the
   two cube view factors as numbers. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop47.build   # about 20 seconds; needs the data of stops 1 and 34 and tools of stops 25, 34
    uv run python -m atlas.stop47.judge
