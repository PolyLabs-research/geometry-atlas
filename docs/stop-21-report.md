# Stop 21 report: differential geometry

2026-12-10. Predictions: docs/stop-21-predictions.md (commit 781039b, before any code; amendment 1 in
commit 9de4ea4, also before any code). Verdicts: data/diffgeo/judge.json. Sources: docs/sources.md rows 359 to 390.

## Result

7 of 7 held, one of them (V3) only after I replaced a faulty check of my own.

| | Prediction | Result |
|---|---|---|
| V1 | The 31 compact simple groups: Ricci = metric/4; curvature of root planes 1/(4h); second Einstein metrics at t = c/(2 - c) | held (31 + 8) |
| V2 | 24 symmetric spaces: rows of stop 2, Ricci = metric/2, ranks, curvature ranges, closed geodesics, complex structures | held (24) |
| V3 | Gauss and Bonnet on ellipsoids and a torus; parallel transport round 90 triangles; stop 12's surfaces X(p) | held after the check was repaired |
| V4 | The Hopf map; the 600-cell's and 24-cell's vertices over polyhedra of stop 1; 72 great decagons | held |
| V5 | Eight torus curves: total curvature, linking number pq in size, writhe + twist = linking | held (8) |
| V6 | The moment map of projective space is uniform on the simplex; volumes pi^n/n! | held (212 statistics) |
| V7 | Shortest closed geodesics of stop 12's quotients = 2 pi / largest element order | held (41) |

Two slips of mine, both on the record (imprecisions 14 and 15).

V2's counts. I wrote "26 symmetric spaces" and "16 of rank 1"; the list I had named has 24 and 14. I
noticed it and registered amendment 1 before any code.

V3's first verdict. The judge first marked V3 failed: the integral of the absolute curvature of the torus
came out as 8 pi (1 - 2e-5). I had used the quadrature rule for smooth periodic functions on a function
with kinks (where the curvature changes sign). The error equals that rule's known error on |cos| to 11
digits. I replaced it by Gauss-Legendre nodes on the outer and inner band separately; the value is then
8 pi to 1e-13. The prediction was not changed. Stop 17's lesson, in another form: a check must be right
for the function it is applied to.

What each check is worth. V1 (c) was the most open: Ricci formulas and seven numbers (1/11, 1/7, 3/17,
1/2, 3/5, 2/3, 3/5) that I derived by hand, tested against a Ricci tensor computed independently from the
connection. V2 (d), (e) and V7 are also hand-derived numbers. V2 (a), (c), (f) and V4 (c) are joins to
stops 1 and 2 that could have failed row by row. V1 (a), V2 (b), V3 and V5 are theorems; they test the
constructions (and, for V1 (b), stop 2's dual Coxeter numbers and root counts by a different route).
V6 is statistical: 212 statistics, the largest 2.93 standard errors from its expected value.

Before the build (after the predictions were committed) a self-test of the tools showed: dimensions,
closure and negative Killing forms for su(2), su(3), so(5), sp(2), sp(3), G2, F4 and E6 (both
constructions); the Ricci tensor of su(2) (a quarter of the metric: one row of V1 (a)); the turn pi/2
round an octant of the sphere; the linking number of two round circles. The first build stopped in the
higher-rank part of V2 on a coding slip (the wrong side of a singular value decomposition), and the
geodesic times were at first rounded to 9 digits; both were corrected and the build rerun in full.

## What was built (data/diffgeo/)

- group_curvature (31), left_invariant_metrics (8).
- symmetric_spaces (24).
- gauss_bonnet (4), triangles (90), surface_curvature (5).
- hopf_polytopes (5), torus_curves (8).
- moment_map (212), projective_volumes (9).
- closed_geodesics (42).

## The pieces, in plain terms

Curvature of groups. A compact group carries a natural metric (minus its Killing form). Computed from
the brackets alone, through the connection: every one of the 31 groups, from SU(2) (dimension 3) to E8
(dimension 248), has Ricci curvature exactly a quarter of the metric. The most curved planes are those
of the long roots, with curvature 1/(4h), h being stop 2's dual Coxeter number: 1/8 for SU(2), 1/120 for
E8. Short-root planes have a half of that (a third for G2), in stop 2's numbers. Planes inside a torus
are flat.

Other metrics on the same group. Shrinking the metric by a factor t along a subgroup K keeps it
left-invariant but not bi-invariant. The Ricci curvature then takes two values, and they agree again at
exactly one other t: 1/11 for SU(3) with SO(3), 1/7 for SU(4) with SO(4), and so on: a second Einstein
metric. SU(2) has none (Berger's spheres).

Symmetric spaces. Dividing a group by the fixed subgroup of an involution gives a symmetric space. For
24 of them the two parts have the dimensions of a row of stop 2's table of real forms, the Ricci
curvature is half the metric, and the rank is as predicted. On the spheres the curvature is constant;
on the complex, quaternionic and octonionic projective spaces it runs from a quarter of its largest
value to that value (1/72 to 1/18 on the octonionic plane F4/Spin(9), built from stop 16's Jordan
algebra). On all 14 spaces of rank 1 every geodesic closes up after the same length. The nine spaces stop 2
marks hermitian are the ones where K has a circle for centre, and that circle turns p into a complex
space.

Gauss and Bonnet. The curvature of an ellipsoid integrates to 4 pi whatever its axes; that of a torus
to 0 (+4 pi on the outer band, -4 pi on the inner). Carrying a vector round a triangle turns it by the
angle sum minus pi: a positive turn on the sphere, a negative one on the hyperbolic plane. For the
triangle of each of stop 1's 50 groups of rank 3 the turn is pi (1/p + 1/q + 1/r - 1), and for the three
finite groups the order times the turn is 4 pi. For stop 12's surfaces the turn round the triangle
(2, 3, p) times the number of such triangles gives 2 pi times the Euler characteristic: 2, 2, -4, -50, -98.

The Hopf map. The 3-sphere is a union of great circles, one over each point of a 2-sphere of radius
1/2, any two linked once. Along an axis of order 5 the 600-cell's 120 vertices lie 10 at a time over the
12 vertices of an icosahedron; along axes of order 3 and 2, over a dodecahedron (6 each) and an
icosidodecahedron (4 each). The 24-cell's lie over a tetrahedron and an octahedron.

Curves. A trefoil on a torus has total curvature 5.67 pi, above the 4 pi every knot needs. Its copy
pushed off the torus links it 6 times; in general pq times; and the linking number is the writhe plus
the twist, neither of which is a whole number.

The moment map. Squaring the lengths of the coordinates of a random point of a sphere in complex space
gives a point spread evenly over a simplex (for the ordinary sphere this is Archimedes's theorem that the
height of a random point is uniform).

Closed geodesics. On each of the 41 quotients the shortest loop that cannot be contracted has length
2 pi divided by the largest order of an element of the group: pi on projective space, pi/5 on
Poincare's sphere, pi/15 on four kinds of manifold (eight classes).

## Joins to earlier stops

- Stop 1: the 50 groups of rank 3; five polyhedra; the simplices. Stop 2: dual Coxeter numbers, numbers
  of long and short roots, 24 rows of the table of real forms (fixed part, split, hermitian, centre).
- Stop 6: areas of spheres. Stops 10 and 12: the 600-cell, the census of 42 classes, the surfaces X(p).
- Stop 16: octonions, the Jordan algebra of dimension 27 (F4, E6), the lattice construction (E6, E7, E8).
- Stop 20: the rotation matrices; its angle defects are the polyhedral form of this stop's 4 pi.

## Not predicted, read from the data

- Whatever the group and subgroup, the Ricci curvature across the subgroup is 1/2 - t/4: it turns
  negative when the subgroup's directions are stretched more than twofold.
- The Einstein constants of the second metrics: 21/44 for SU(3), 13/28 for SU(4), 31/68 for SU(5); 3/8,
  7/20 and 1/3 for the rotation groups.
- The largest curvature on the spaces of higher rank: 1/3, 1/4, 1/5 for SU(n)/SO(n); 1/24 for E6/F4.
- Closed geodesics in units of pi: 2 sqrt 2 on the 2-sphere, 4 on CP^3, 2 sqrt 18 on the octonionic plane.
- Among the 44 hyperbolic triangles the smallest turn is pi/42, for (2, 3, 7); the largest 4 pi/7, for (7, 7, 7).
- All linking numbers came out negative with the orientations used: -1 for Hopf fibres, -pq for the
  torus curves. For the trefoil the writhe is -3.518 and the twist -2.482.

## Limits

1. Curvature is computed at one point from brackets: homogeneous spaces only. No metric given by
   functions, no numerical geodesics on a general manifold.
2. Left-invariant metrics only of one kind (scaled along a subgroup). No flows of metrics.
3. 24 compact symmetric spaces with explicit involutions, not all 132 of stop 2's real forms, and none of
   the non-compact partners.
4. Largest and smallest curvatures are found by numerical optimisation from 20 starts (to 1e-6); that no
   plane of a group exceeds 1/(4h) is tested on random planes only.
5. Symplectic geometry through one moment map, checked statistically. No submanifolds beyond three
   surfaces; no holonomy groups beyond triangles; no comparison theorems.

## Reproduce

    uv run python -m atlas.stop21.build   # about 40 seconds; needs the data of stops 1, 2, 6, 12
    uv run python -m atlas.stop21.judge
