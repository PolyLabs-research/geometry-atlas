# Stop 44 report: probability theory

2026-12-12. Predictions: docs/stop-44-predictions.md (commit 9078256, before any code). No amendment.
Verdicts: data/probability/judge.json. Sources: docs/sources.md rows 898 to 913.

## Result

6 of 6 held. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| P1 | Walks on the 23 graphs: return times; hitting and commute times (stop 35); cover times | held (27 rows) |
| P2 | Bertrand's ballot; Polya's walk in three dimensions | held (111) |
| P3 | Buffon and Crofton on stop 1's polygons; the solids' mean widths (stop 25) | held (16) |
| P4 | Berry and Esseen for dice shaped as the solids | held (5) |
| P5 | Polya's urn | held (31) |
| P6 | Spanning trees (stop 20's eigenvalues); the chance a random part of a frame stays connected | held (30) |

One slip of mine, on the record (imprecision 35). My build first reduced each walk to its distance
layers, which is exact only if the graph is distance-regular. I had taken that for granted for all 23,
but the 24-cell's, 600-cell's and 120-cell's graphs are not: at distance 2 from a corner some corners
have other neighbour counts than the rest. So the first build gave no return time for those three. I
replaced the method, before the judge existed, by a refinement of the corners into classes that is
exact for any graph, and it agrees with a full solve on every graph of up to 30 corners.

What each check is worth. Exact, in fractions or whole numbers: every return time, hitting time and
commute time; the ballot counts; the urn's uniform law; the spanning-tree determinants (to 2e-13 of
stop 20's eigenvalue products, up to 3.97e123 for the 600-cell); the connected edge sets. Independent
methods agreeing: Watson's formula with gamma functions against a Bessel integral (3e-11); the solids'
mean widths sampled against stop 25's radius from the dihedral angles (within 1.2 standard errors). Only
bounds: the cover times lie between Matthews's limits, which are loose. The Berry-Esseen bound is a
theorem; the half-jump limit was a sharper claim and the icosahedral die (20 faces) came within 2.6% of
my 3%.

No self-test was run before the build.

## What was built (data/probability/)

- walks (23), cover_times (4), ballot (110), buffon (11), mean_widths (5), berry_esseen (5),
  polya_urn (30), spanning_trees (21), reliability (3), percolation (6).

## The pieces, in plain terms

Wandering on a frame. A walker stepping to a random neighbour comes back to its start after as many
steps on average as the frame has corners, on every one of the 23 polytopes. Reaching the farthest
corner takes 3, 6, 10, 15, 35 steps on the five solids, exactly stop 35's numbers. Visiting every
corner takes 5.5 steps on the tetrahedron, 11.8 on the octahedron, 21.0 on the cube, 37.7 on the
icosahedron.

Counting votes. If A gets a votes and B fewer, b, the chance that A leads throughout the count is
(a - b)/(a + b), checked by counting all orders. A walker on a cubic lattice comes home with chance
0.3405 only; on a line or a plane it always does.

Dropping things on lines. A needle half as long as the gap between lines crosses one with chance 1/pi.
A polygon crosses one with chance perimeter/pi, whatever its shape, if it is narrower than the gap.
The average width of a solid over all directions is set by its edges and dihedral angles: 3/2 for the
unit cube, 0.912 for the tetrahedron, 2.643 for the dodecahedron.

Adding dice. The sum of many throws of a fair die approaches the normal curve, never by more than
Berry and Esseen allow. The largest gap shrinks like half a jump of the distribution: 0.178/sqrt n for
a four-sided die, 0.035/sqrt n for a twenty-sided one.

Polya's urn. Start with one red and one blue ball and add a ball of the drawn colour each time. After
n draws every number of added reds from 0 to n is equally likely.

Frames that hold together. The icosahedron and the dodecahedron have exactly the same number of
spanning trees, 5,184,000, though their frames look nothing alike. In Kirchhoff's theorem with stop 20's
eigenvalues the irrational pairs multiply out: (5 - sqrt 5)(5 + sqrt 5) = 20 for the icosahedron and
(3 - sqrt 5)(3 + sqrt 5) = 4 for the dodecahedron, and the products come out equal. Keeping each edge with a coin toss,
the tetrahedron's frame stays connected 19/32 of the time, the octahedron's 83/128, the cube's
1083/4096; the icosahedron's 65%, the dodecahedron's 2.5%.

## Joins to earlier stops

- Stop 20: corners, edges and eigenvalues of the 23 graphs. Stop 35: resistances and hitting times.
- Stop 25: the solids' mean-curvature radii. Stop 1: the polygons and solids. Stop 41's graph tool.

## Not predicted, read from the data

- The graphs of the 24-cell, 600-cell and 120-cell are not distance-regular. The exact refinement
  splits their corners into 5, 9 and 45 classes; for every other graph the classes are the distance
  layers. The class counts equal stop 20's number of distinct eigenvalues for all but the 120-cell (45
  classes against 27 eigenvalues).
- Hitting times on the dodecahedron by distance: 19, 27, 32, 34, 35; on the 600-cell two corners at the
  same distance can differ (14293/105 and 2948/21 at distance 2).
- Connected edge sets of the cube by size: 384, 408, 212, 66, 12, 1 for 7 to 12 edges; of the octahedron
  384, 740, 744, 489, 220, 66, 12, 1 for 5 to 12.
- At edge probability 0.3 the dodecahedron's frame was never connected in 100,000 trials; the
  icosahedron's 7.6% of the time.

## Limits

1. Cover times only for the four solids with up to 12 corners (the dodecahedron has 2^20 states).
2. One needle length; polygons narrower than the gap only.
3. Dice to 50 throws.
4. Spanning trees for 21 graphs (to 128 corners); exact reliability for three solids, sampled for two.
5. Not found in a source (rows 898, 900, 901, 904, 907, 909, 913): Kac's return time, Matthews's bounds,
   the tetrahedron's cover time, Watson's formula, the polyhedral mean width, the half-jump limit, the
   tetrahedron's reliability. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop44.build   # about 5 seconds; needs the data of stops 1, 20, 25, 35 and a tool of stop 41
    uv run python -m atlas.stop44.judge
