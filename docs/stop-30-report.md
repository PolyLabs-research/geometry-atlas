# Stop 30 report: measure and integration

2026-12-11. Predictions: docs/stop-30-predictions.md (commit 4348c44, before any code; every decimal in it
machine-evaluated from its formula). No amendment. Verdicts: data/measure/judge.json. Sources:
docs/sources.md rows 615 to 636.

## Result

5 of 5 held, on the first run of the judge. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| L1 | Cantor's set, the fat Cantor set, the devil's staircase, Cantor's measure and its Fourier coefficients | held (24 rows) |
| L2 | Touching ratios of flakes from stop 29's gauge; similarity dimensions; cell counts; dimensions from sampled points | held (41) |
| L3 | Iterated integrals that disagree; the Gaussian integral and stop 6's volumes; limits under the integral | held (21) |
| L4 | A coordinate on a high-dimensional sphere; shells of balls; the cube against balls | held (18) |
| L5 | Random rotations; characters of SU(2); the rotation groups of the five solids | held (24) |

Three slips of mine, on the record (imprecision 23). None touched a prediction.

a. A wrong generator. My code for Sierpinski's carpet kept 4 of the 9 sub-squares instead of 8, so it
   drew a Cantor dust: the first build gave its dimension as 1.26 instead of 1.89 and counted 4^k cells
   instead of 8^k. I saw both in the build's output before running the judge and corrected the rule.
b. A count that could not be finished. I first counted cells by sampling 4 million points, which cannot
   reach all 3,200,000 cells of the sponge at the fifth level. Replaced by exact enumeration.
c. A loose word. L2 (c) says cells that "meet" the set; the counts 2^k, 8^k, 20^k are for cells whose
   inside meets it. Counting closed cells, as L1 (a) does, gives about 2.5 times as many for Cantor's set.

The first build also stopped once in a progress print (a division by a zero standard error); no number
was involved.

What each check is worth. Worked out by hand before the build and met by computation: the staircase's
integrals 1/2 and 3/10, the lengths of its approximations, the size 0.3714 of the Fourier coefficients,
the rule g/(1 + g) for the touching ratio, the integral of the absolute value, the limits under the
integral, the law of one coordinate on a sphere, the density of a random rotation's angle, the angle
counts of the five rotation groups. Recalled values met: the n-flake's formula, the dimensions of the
classical fractals, Fubini's pi/4 and -pi/4. Statistical checks (the sampled sphere, cube and
rotations) have the tolerance of their sample: 5 standard errors, and the worst came out at 2.2. The
dimensions from sampled points were given 5% and came within 4.1%.

No self-test was run before the build.

## What was built (data/measure/)

- cantor_covers (5), fat_cantor_covers (4), staircase (8), cantor_fourier (7).
- flake_ratios (15), correlation_dimensions (11), cell_counts (15).
- iterated_integrals (2), absolute_integral (3), sphere_identities (10), limits_of_integrals (6).
- sphere_coordinate (5), shells (4), cube_and_ball (9).
- random_rotations (4), su2_characters (15), solid_rotation_groups (5).

## The pieces, in plain terms

Length. Cantor's set is what is left of an interval when middle thirds are removed for ever; its length
is 0, and covering it by small cells shows it: the cells that touch it have total length 0.0057 at the
fifteenth level. Remove thinner middles (a quarter, a sixteenth, ...) and a set of length 1/2 is left
that still contains no interval. Covering it by cells of length h always costs more than 1/2, by about
2 sqrt h, and no cell fits inside it: Riemann's integral cannot measure it, Lebesgue's gives 1/2.

The staircase. Cantor's function climbs from 0 to 1 while being flat almost everywhere. Its integral is
1/2 and that of its square 3/10; its graph has length 2, the most a rising graph in the unit square can
have (1.4142, 1.5352, 1.8769, 1.9997 for the approximations of step 0, 1, 5, 20). The measure it
defines lives on Cantor's set; its Fourier coefficients at 1, 3, 9, ..., 729 all have the size
0.3714373567 and never fade, unlike those of any ordinary density.

Dimension from the atlas's shapes. Shrink a polygon or solid towards each of its corners until the
copies just touch, and repeat for ever. The ratio at which they touch is g/(1 + g), where g is the size
of an edge measured in the norm whose unit ball is the shape's difference body (stop 29): 1/2 for the
triangle, square, tetrahedron, octahedron and cube; 0.3820 for the pentagon and the icosahedron; 1/3
for the hexagon; 0.2764 for the dodecahedron. What is left has a dimension between those of a curve
and a solid: 1.585 for the triangle, 1.672 for the pentagon, 2 exactly for the tetrahedron, 2.585 for
the octahedron, 2.582 for the icosahedron, 2.330 for the dodecahedron. The cube and the square give
back themselves (3 and 2). Estimating the dimension from nothing but the distances between 40,000
sampled points recovers these to within 4.1%.

The order of integration. For (x^2 - y^2)/(x^2 + y^2)^2 on the unit square, integrating first over y
gives pi/4 and first over x gives -pi/4. Nothing is wrong: the integral of its absolute value over
[e, 1]^2 is log(1/e) - pi/2 + 2 arctan e, which grows without bound (0.93, 3.05, 5.34 for e = 0.1,
0.01, 0.001), and Fubini's theorem asks for that to be finite. When it is finite the same change of
order is what gives the Gaussian integral, and with it stop 6's areas and volumes of spheres and balls,
checked here for dimensions up to 10.

Limits. The functions n x^(n-1)/(1 + x) pile up at x = 1: their integrals tend to 1/2, the value of
1/(1 + x) there (0.5249, 0.5025, 0.50025 for n = 10, 100, 1000). The functions n^2 x e^(-n x) tend to 0
at every point while their integrals stay 1: the mass escapes to a spike of height n/e.

High dimensions. On a sphere in d dimensions any one coordinate has variance exactly 1/d, so nearly all
of the sphere lies close to any equator: the band within 2/sqrt d holds 96.3%, 95.5%, 95.46% for
d = 10, 100, 1000. A ball's volume sits in its skin: the outer shell of thickness 1/d holds 63%. The
ball inscribed in a cube holds 79% of it in the plane, 52% in space, 8% in six dimensions, a quarter of
one per cent in ten. In a hundred dimensions the cube's points lie at distance 2.88 +- 0.13 from the
centre: far outside the inscribed ball (radius 0.5), far inside the corners (5).

Uniform measure on a group. A rotation drawn at random turns by 126.5 degrees on average and by at most
a quarter turn with probability 18.2%. Averaging over a finite group is the same idea with counting:
for the 12, 24 and 60 rotations of the five solids the trace averages to 0, its square to 1, and the
number of corners left in place to 1 (Burnside).

## Joins to earlier stops

- Stop 1: the regular polygons, the five solids and their symmetries (by stop 25's tool).
- Stop 6: areas of spheres and volumes of balls.
- Stop 29: facets of a hull, used for the gauge of the difference body.

## Not predicted, read from the data

- The fat Cantor set's excess over 1/2, divided by sqrt h: 1.875, 1.96875, 1.9921875, 1.998046875 for
  h = 2^-8, 2^-12, 2^-16, 2^-20. It tends to 2.
- Closed cells touching Cantor's set: 3, 8, 78, 2558, 81918 at levels 1, 2, 5, 10, 15: 2.5 times 2^k in
  the limit.
- The flakes' dimensions do not fall steadily with the number of sides: 1.585, 2, 1.672, 1.631, 1.652,
  1.693, 1.621, 1.595, 1.591, 1.599 for n = 3 to 12, with peaks at the square and the octagon.
- The size g of an edge in the difference body: 1 for the triangle, square, tetrahedron, octahedron and
  cube; 0.618 (1/phi) for the pentagon and the icosahedron; 0.382 for the dodecahedron.
- The sampled dimensions are low for every set but Cantor's (+1.1%): -0.5% to -1.3% for the flakes
  and curves, -3.0% for the carpet, -4.1% for the sponge.
- Rotations turning at most a quarter turn: 8.3% of the tetrahedron's, 29.2% of the cube's, 21.7% of
  the icosahedron's, against 18.2% for all rotations.
- The inscribed ball's share of the cube: 0.785, 0.524, 0.308, 0.164, 0.081, 0.037, 0.016, 0.0064,
  0.0025 for d = 2 to 10.

## Limits

1. Lebesgue measure on the line and in space, and self-similar sets with equal ratios and no turning
   (but for Koch's curve). No Hausdorff measure as a number, no sets that are not measurable, no
   differentiation of measures.
2. The dimension from sampled points is one fit of a slope over one range of distances per set; it is
   biased low by up to 4%.
3. "No Riemann integral" is shown by covers down to cells of 2^-20, not proved.
4. Sampling: a million points or rotations per check; the worst deviation was 2.2 standard errors.
5. Haar measure on the rotation group and SU(2) only; the finite groups are those of the five solids.
6. Not found in a source (rows 617, 619, 623, 627, 628, 630): the Riemann statement, the staircase's
   integrals, the gauge rule for touching ratios, the integral of the absolute value, the array, the
   two limits.

## Reproduce

    uv run python -m atlas.stop30.build   # about 13 seconds; needs the data of stops 1, 6 and the tools of stops 25, 29
    uv run python -m atlas.stop30.judge
