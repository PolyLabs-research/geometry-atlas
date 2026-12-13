# Stop 40 report: calculus of variations and optimal control

2026-12-12. Predictions: docs/stop-40-predictions.md (commit 398bb1c, before any code). No amendment.
Verdicts: data/variations/judge.json. Sources: docs/sources.md rows 845 to 860.

## Result

5 of 6 held. C5 failed and is kept as failed. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| C1 | The brachistochrone by minimising over 200 pieces; the tautochrone | held (7 rows) |
| C2 | Soap films between rings: the largest gap (stop 39's number), Goldschmidt's gap, least areas | held (4) |
| C3 | The largest polygon of given perimeter is regular (stop 31's quotients) | held (8) |
| C4 | Steiner's shortest networks on the regular polygons and the cube | held (7) |
| C5 | Shortest paths on the surfaces of solids; Dudeney's spider and fly | FAILED (5) |
| C6 | Time-optimal bang-bang control; the quadratic regulator | held (6) |

The failure. C5 gives five shortest paths "to 1e-4", found on a graph of 400 points per edge. Four
came within 3e-6. The fifth, Dudeney's spider and fly in a room 30 by 12 by 12, came out at 40.00013:
1.3e-4 from 40. The answer itself (40 over five faces, not the obvious 42) is clearly there. The
tolerance was mine and too tight for the room's long edges, where points are 0.075 apart. When I
chose it I had estimated the error at 1e-4 to 3e-4 and kept 1e-4 anyway. Run (not judged) with 200
and 800 points per edge, the error is 1.9e-5 and 2.9e-5. It depends on where the points happen to
fall near the true crossings, not steadily on how many there are, so 400 was an unlucky grid.

Two slips in my build and checks, on the record with the above (imprecision 33). Neither touched a
prediction.

a. The wrong cost. C6 (b) minimises the integral of x^2 + u^2. My build first gave the Riccati
   equation the weight x^2 + v^2 + u^2, a different problem, and found sqrt 3 where the prediction has
   sqrt 2. I saw it in the build's output before the judge existed and corrected the weight; the first
   result is kept in the build log.
b. A check on the wrong tree. The 120-degree rule concerns the shortest networks. My check first
   measured angles on the hexagon's best full topology (length 5.000000017), which is not the
   shortest network: that is the tree without extra points, of length 5, which has no Steiner points
   at all. The first judge run therefore marked C4 failed at 0.003 degrees. I replaced the check to
   test the tree actually reported and kept the first value in the table.

What each check is worth. Independent and exact or nearly: the tautochrone (1e-12); the least areas
of surfaces of revolution against the catenoid's formula (1e-7); the largest polygons against stop
31's quotients (1e-17); the Steiner trees over every full topology (1, 3, 15, 105, 945, 10,395) against
hand values for n = 3, 4 and against the trees without extra points for n = 6, 7, 8; the cube's tree
against the recalled 3 sqrt 3 + 1 (to 1e-9, confirmed afterwards in the OEIS); least times by linear
programs against the formula (within 0.0006%). A join that is an identity: the largest gap a soap film
can span between rings of radius 1 is 1/sinh(y) with y = coth y, the same equation as Laplace's limit
in stop 39, hence the same number. The discrete brachistochrone came within 2.8e-6 of pi where 0.2% was
allowed.

No self-test was run before the build.

## What was built (data/variations/)

- brachistochrone (7), soap_films (4), zenodorus (8), steiner_trees (7), surface_paths (5),
  least_time (5).

## The pieces, in plain terms

Fastest slide. A bead sliding from (0, 0) to (pi, -2) is fastest on a cycloid, in time pi. Searching
over all paths made of 200 straight pieces finds pi to 3 parts in a million, with the path within
2e-5 of the cycloid; a straight ramp takes 3.724. Released anywhere on the cycloid, the bead reaches
the bottom in the same time pi.

Soap films. A film between two rings of radius 1 takes the shape of a catenoid as long as the rings
are no more than 2 x 0.66274 apart, the number of stop 39. Before that, from a half-gap of 0.52770, two
flat discs have less area than the film. Asked for the least area surface of revolution, the computer
found the catenoid at half-gaps 0.3 and 0.5 (areas 3.7114, 5.9918); at 0.7 it let the waist close and
fell to the two discs.

Most area for a given fence. Started from random corners, the polygon of most area for its perimeter
turns into the regular one every time, n = 3 to 10, and its area is stop 31's isoperimetric quotient.

Shortest networks. To join the corners of a regular polygon (circumradius 1) with the least total
length, extra junctions help for few corners and not for many: 3 instead of 3.464 for the triangle
(one junction at the centre), 3.864 instead of 4.243 for the square, 4.574 instead of 4.702 for the
pentagon (three junctions), while for 6, 7, 8 corners the best is to walk round the perimeter and leave
out one side. Junctions always join three edges at 120 degrees. The cube's eight corners need 6.1962
= 3 sqrt 3 + 1 (against 7 without junctions): six junctions, in three levels, the upper pair turned a
quarter turn from the lower pair.

Shortest paths on surfaces. From a cube's corner to the opposite corner over the surface: sqrt 5,
across two faces. From an octahedron's corner to the opposite one: sqrt 3, crossing the middle of an
edge. Between the midpoints of opposite edges of a tetrahedron: 1. Dudeney's spider reaches the fly
in 40, crossing five of the room's six faces, while the obvious route over the ceiling takes 42.

Control. To bring a cart x'' = u with |u| <= 1 to rest at the origin as fast as possible, push fully one
way and then fully the other, switching once. Linear programs over 400 steps confirm the formula's
times (2, 3, 2.4155, 3.3166, 2.7417 for five starts) and choose controls that are full one way, then
full the other, with at most one step in between. Trading position error against effort instead gives
the feedback u = -x - sqrt 2 v.

## Joins to earlier stops

- Stop 39: Laplace's limit is the catenoid's largest half-gap.
- Stop 31: the isoperimetric quotients of stop 1's regular polygons.
- Stop 1: the regular polygons, the cube, the tetrahedron and the octahedron; stop 25's faces of a
  solid; stop 32's ordering of a polygon's corners.

## Not predicted, read from the data

- The cube's Steiner tree: junctions at (+-1/4, 0, 0.3557), (0, 0, +-0.2113), (0, +-1/4, -0.3557) from the
  centre (edge 1).
- The pentagon's tree has three junctions; its ratio to the tree without junctions is 0.97279.
- For the hexagon a full topology comes to 5.000000017 with its junctions creeping onto four corners:
  it approaches the perimeter-less-a-side tree from above.
- At half-gap 0.6, beyond Goldschmidt's point, the catenoid (area 6.9996) is still the least among
  surfaces of revolution near the start, though the discs have less (6.2832).
- Least times by linear programs exceed the formula by 0 to 6e-6 relative; at (1, 0) the switch falls
  exactly between two steps, so no step is off the bounds.

## Limits

1. The brachistochrone and the soap films are computed for one pair of end points or rings.
2. Steiner trees: Smith's iteration gives upper bounds for each topology; equality with the trees
   without junctions is shown to 1e-6, not proved; cube and polygons to 8 corners only.
3. Shortest paths only between chosen points (no maps of distance); the grid method's error is not
   monotone in the grid.
4. Control: one linear system, one cost; no state constraints.
5. Not found in a source (rows 849, 854, 856, 857): Goldschmidt's 0.5277, the count of topologies,
   Smith's convergence, the three unfoldings. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop40.build   # about 55 seconds; needs the data of stops 1, 31, 39 and tools of stops 25, 32
    uv run python -m atlas.stop40.judge
