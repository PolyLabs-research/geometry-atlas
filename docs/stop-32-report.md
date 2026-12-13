# Stop 32 report: general topology

2026-12-11. Predictions: docs/stop-32-predictions.md (commit 915d1d4, before any code; every number in it
from a script). Amendment 1: docs/stop-32-amendment-1.md (commit b5d46ec). Verdicts:
data/gentopology/judge.json. Sources: docs/sources.md rows 674 to 702.

## Result

6 of 7 held as committed. G7 failed and is kept as failed. Its amended form G7b held.

| | Prediction | Result |
|---|---|---|
| G1 | Every topology on 1 to 6 points: how many, of which kinds, with how many open sets | held (82 rows) |
| G2 | Closure and complement: never more than 14 sets, 14 first on 7 points, the set on the line | held (21) |
| G3 | Polygons, solids and 4-polytopes as finite spaces; the smallest spaces with a hole | held (25) |
| G4 | Cantor's set against the 2-adic integers, its square and the interval; Hilbert's curve | held (48) |
| G5 | Gluing the edges of a polygon in pairs: which surface | held (43) |
| G6 | Hausdorff's distance between the atlas's shapes and the circle or sphere round them | held (18) |
| G7 | A table of 18 classical spaces and 13 properties, from memory, against pi-base | FAILED (233) |
| G7b | The same table with one space matched by its definition (amendment 1) | held (233) |

The failure. G7 says the spaces are matched to pi-base "by name" and allows 2 disagreeing cells. One of
my rows is called "closed long ray" and I did not define it. I meant omega_1 x [0,1) in the
lexicographic order, which is what Wikipedia calls the closed long ray, and the row is marked not
compact. pi-base gives that name to a different space, the same ray with a last point added. Matched
by name, 4 cells of that row disagree (compact, Lindelof, first countable, path connected), so G7 fails
as written. That is imprecision 25: a space named and not defined.

The amendment. After seeing those 4 cells and pi-base's three definitions, and before seeing any
property pi-base gives for the other space, I registered G7b: the row matched to pi-base's "Long ray",
which has my definition; nothing in the table changed. Result: pi-base decides 233 of the 234 cells
and none disagrees. The cell it does not decide is whether the Sorgenfrey plane is locally compact (I
say no).

What each check is worth. Recalled numbers met by exhaustive computation: the numbers of topologies
(to 9,535,241 on 7 points), of T0 and connected ones, the classes up to relabelling, 14 sets first on
7 points, Dedekind's 168 and 7,581 through the tetrahedron and the 5-cell, Harer and Zagier's
numbers, the 6 and 90 smallest spaces with a hole. Worked out by hand and met: the counts by number of
open sets, Lucas's numbers for the polygons, the distance bounds for Cantor's set, the 13 exact points
of Hilbert's curve, the square's four surfaces, the angle sums, the Hausdorff distances. Weaker
checks: in G3 (a) "T0" holds by construction; in G5 (b) the homology test uses the same corner classes
as the classification it is compared with; in G6 both figures for a solid come from the same face
planes; in G3 (d) "a hole" means a Betti number mod 2, not the homotopy type. In G7b 214 of the 233
cells are not stated in pi-base but derived from its theorems by an engine I wrote; the derived values
break none of pi-base's 948 theorems on these spaces, and all 19 implications I used follow from them.

No self-test was run before the build. The first build ran through without a change to any tool. (A
helper that reads the downloaded pi-base files stopped once on a pattern of mine that was too strict;
no number was involved.)

## What was built (data/gentopology/)

- topology_counts (6), open_set_counts (76), small_topologies (185: every topology on up to 5 points,
  up to relabelling).
- kuratowski (7), kuratowski_line (14), kuratowski_seven_points (6).
- polytope_spaces (19), small_models (6).
- cantor_two_adic (10), cantor_square (5), staircase_ends (12), hilbert_orders (8), hilbert_points (13).
- gluings_by_genus (6), gluings_all (26), polygon_gluings (11).
- hausdorff (15), hausdorff_pairs (3).
- spaces_and_properties (247: 234 cells matched by name, 13 by definition).
- data/sources/pibase/extract.json: the part of pi-base used (CC BY 4.0).

## The pieces, in plain terms

All topologies on a few points. A topology on a finite set is the same thing as a rule saying which
points lie "below" which, and its open sets are the sets closed upwards. There are 1, 4, 29, 355,
6,942 and 209,527 topologies on 1 to 6 labelled points; 1, 3, 19, 219, 4,231, 130,023 of them tell all
their points apart; 1, 3, 19, 233, 4,851, 158,175 are in one piece. Up to relabelling there are 1, 3,
9, 33 and 139 on 1 to 5 points: the table small_topologies lists all 185 with their properties. On 4
points a topology can have 2, 3, ..., 10, 12 or 16 open sets but not 11, 13, 14 or 15: the largest one
short of all 16 has 12, and in general 3/4 of all subsets.

Fourteen sets. Start from one subset and take closures and complements for as long as new sets
appear. On 1 to 7 points the most that can be had is 2, 4, 6, 8, 10, 12, 14: two more for each point,
until Kuratowski's bound of 14, which is first reached on 7 points and never passed (checked on every
subset of all 9,535,241 topologies on 7 points: 1,220,510,848 subsets). The classical subset of
the line, (0,1) + (1,2) + {3} + the rationals of [4,5], gives exactly 14.

Shapes as finite spaces. Take one point for each corner, edge and face of a shape's boundary, and
call a set of them open when with each face it holds every face containing it. A polygon with n sides
becomes a space of 2n points with L(2n) open sets, a Lucas number (18, 47, 123, ... 103,682); the
tetrahedron one of 14 points with 166 open sets, the cube and the octahedron 26 points with 15,935
each, the 5-cell 30 points with 7,579. These small spaces still have the holes of the shapes: counting
chains of faces gives Betti numbers 1, 1 for the polygons, 1, 0, 1 for the solids, 1, 0, 0, 1 for the
4-polytopes, as stop 10 found for the shapes themselves. No point can be dropped from them by Stong's
rule; add one point for the solid body and the rule strips everything down to a single point.

The smallest spaces with a hole. Among all T0 topologies, a loop first appears on 4 points (6
labelled spaces, all of one shape: two points below two points), and an enclosed void first on 6
points (90, all of one shape: three layers of two).

Cantor's set. Writing a whole number's binary digits as ternary digits 0 and 2 carries the 2-adic
integers onto Cantor's set: two numbers whose difference is divisible by 2^k and no higher power land
between 3^-(k+1) and 3^-k apart, so "close" means the same on both sides. Dealing a point's digits
alternately to two new points carries Cantor's set one-to-one onto its own square, roughly taking
square roots of distances (the squared distance over the distance stays between 0.146 and 5.95). The
staircase carries it onto the whole interval, hitting each fraction k/2^n twice. Hilbert's curve
carries the interval onto the whole square, cell by cell; it cannot do so one-to-one, and the centre
of the square is reached three times, at 1/6, 1/2 and 5/6. Points t apart on the curve are never more
than sqrt(6 t) apart; on the grids of order 1 to 6 the worst pairs give 1, 2.5, 3.625, 4.48, 5.23, 5.62.

Gluing polygons. Glue the 2n edges of a polygon in pairs and a closed surface results. Glued so that
it has two sides, the numbers by genus are 1; 2, 1; 5, 10; 14, 70, 21; 42, 420, 483; 132, 2310, 6468,
1485 for 2 to 12 edges. With both directions allowed, the square gives the sphere twice, the torus
once, the projective plane 5 times and the Klein bottle 4 times. Gluing each side of stop 1's regular
2n-gon to the opposite side by sliding gives a surface of genus n/2 rounded down: the square and
hexagon a torus, the octagon and decagon genus 2, up to genus 6 for the 24-gon. All corners become one
point when n is even, with angle (2n-2) pi round it, and two points when n is odd, with (n-1) pi
each. Gluing after a half turn instead always gives the projective plane.

Distance between shapes. Hausdorff's distance between the unit circle and the regular n-gon inside
it is 1 - cos(pi/n): 0.5, 0.293, 0.191, ..., 0.034 for 3 to 12 sides, so the polygons close in on the
circle. Between the unit sphere and the solids inside it: 0.667 (tetrahedron), 0.423 (cube and
octahedron), 0.205 (dodecahedron and icosahedron).

The table of spaces. Eighteen standard examples (the line, the rationals, Cantor's set, the
Sorgenfrey line and plane, Sierpinski's space, the long ray, the first uncountable ordinal, and so on)
against 13 properties, written from memory and then set against the pi-base database: see the result
above.

## Joins to earlier stops

- Stop 1: corners of the regular polygons, the five solids and four regular 4-polytopes.
- Stop 10: f-vectors and Betti numbers of the polytope surfaces.
- Stop 12: names of the surfaces (3 of the 8 kinds found here occur in its table).
- Stops 29, 30, 31: facets of a solid, Cantor's set, the exact staircase.

## Not predicted, read from the data

- The largest number of sets from closure and complement is exactly twice the number of points, up to
  7. Only even numbers occur. On 7 points 10,080 labelled topologies have a 14-set; they are of 6
  shapes, with 19 to 26 open sets, 3 of them in one piece; each has exactly 8 such subsets. None of
  the six is T0: each has two points that no open set tells apart, as the rationals and irrationals of
  [4,5] are in the example on the line.
- Open sets of the larger shapes: 21,655,879,925 for the dodecahedron and the icosahedron alike,
  59,757,702,069 for the tesseract and the 16-cell alike. The 24-cell's number was not reached.
- Spaces with a loop: 410 labelled T0 spaces on 5 points (8 shapes), 26,420 on 6 points (71 shapes).
- Of the 139 topologies on 5 points up to relabelling, 85 strip down to one point by Stong's rule
  (after merging points that cannot be told apart) and 4 cannot be reduced at all.
- The projective plane arises 1, 5, 22, 93, 386 times from the 2-, 4-, ..., 10-gon. These are
  2^(2n-1) - C(2n-1, n), the first five terms of OEIS A000346; I have not proved the rule. The Klein
  bottle arises 4, 42, 304, 1,870 times from the square on.
- Hilbert's curve: the worst pair at order 6 is cells 1962 and 2133 of 4096.
- In stop 1's positions the square and the pentagon are 0.292893 apart, exactly the square's distance
  from the circle; triangle and square 0.465926, pentagon and hexagon 0.185505.
- pi-base states only 19 of the 233 cells; the other 214 follow from its theorems (86 of them used).
  From between 2 and 16 stated properties per space its theorems fix 239 to 251 of its 251 properties.

## Limits

1. Finite spaces only to 6 points (7 for closure and complement); up to relabelling only to 5.
2. The example on the line is computed on a model of 14 pieces, where closure is exact.
3. "A hole" is a Betti number mod 2 of the complex of chains. Homotopy type is not computed.
4. Hilbert's ratios are for cell centres to order 6; the bound 6 is approached, not reached.
5. Gluings to 12 edges two-sided, to 10 edges in all directions.
6. Hausdorff's distance between two shapes depends on how they are placed: stop 1's positions only.
7. The table is 18 spaces and 13 properties, checked against one database, mostly through my own
   derivation from its theorems; I chose which pi-base space each row is.
8. No infinite space is computed here: nothing on compactness as such, Baire category, function
   spaces, uniform spaces or dimension.
9. Not found in a source (rows 678, 681, 690, 692, 694, 702): the counts by number of open sets, 14
   first on 7 points, the distance bounds for Cantor's set, the exact points of Hilbert's curve, the
   square's counts, the Sorgenfrey plane's cell. The first five are covered by computation.

## Reproduce

    uv run python -m atlas.stop32.build   # about 105 seconds; needs the data of stops 1, 10, 12, the tools of stops 10, 29, 31
                                          # and data/sources/pibase/extract.json (without it G7 is judged on no rows)
    uv run python -m atlas.stop32.judge
