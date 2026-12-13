# Stop 34 report: partial differential equations

2026-12-11. Predictions: docs/stop-34-predictions.md (commit 2e09a95, before any code; every number in it
from a script). No amendment. Verdicts: data/pde/judge.json. Sources: docs/sources.md rows 732 to 752.

## Result

6 of 6 held. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| P1 | Exact notes of the square and three triangles, met by finite elements | held (24 rows) |
| P2 | Area, perimeter and corners from the heat trace; Weyl's count | held (12) |
| P3 | Lowest note of the regular polygons: above the disc, falling, the hexagon, the 4 zeta(3)/n^3 law | held (10) |
| P4 | Torsion of the regular polygons: triangle and square exact, two inequalities | held (10) |
| P5 | The Laplacian on the surfaces of the five solids: tetrahedron exact, Hersch's bound, the order | held (19) |
| P6 | Waves in two and three dimensions; Burgers's shock | held (10) |

Two loose ends of mine, on the record (imprecision 27). Neither changes a verdict.

a. A tolerance met by luck. P2 gives the heat traces "to 1e-8". Seven of the eight differences are below
   2e-15; the eighth, the half triangle at t = 0.01, is 8.8e-9. I had reckoned the neglected term at
   about 1e-10. It is far larger, and it stayed inside my tolerance by 12%.
b. A credit not confirmed. I named Kac, McKean and Singer for the corner term of the heat trace. The
   sources I read confirm the formula and do not confirm that credit.

What each check is worth. Worked out by hand before the build and met: the notes of the two right
triangles as the odd half of the square's and the equilateral triangle's; the corner constants 1/4,
1/3, 3/8, 5/12; the torsion function of the triangle as a cubic and P = sqrt 3/80; the tetrahedron's
surface as a folded torus, with its notes, multiplicities and heat trace; the values of the waves at
the centre; the largest value and the energy of Burgers's solution at t = 5. Recalled and met: the
hexagon's 7.1553; the square's torsion 0.140577; the law 1 + 4 zeta(3)/n^3. A guess that could have
failed and held: the order of the five solids by lambda_1 A. The windows for the n^3 law were set from
two further terms I recalled and did not state; the values landed where those terms put them (5.01
and 4.84). Loose: Godunov's scheme was given 1% and came within 0.2%; the energy at t = 0.3 was given
1e-3 and lost 6e-4, which is the scheme's own friction, not the equation's.

No self-test was run before the build. The first build ran through without a change to any tool.

## What was built (data/pde/)

- exact_drums (24), heat_traces (8), weyl_counts (4).
- regular_polygons (10: lowest note and torsion for 3 to 12 sides).
- solid_surfaces (5), tetrahedron_surface (12), tetrahedron_heat_trace (2).
- waves (6), burgers (4).

## The pieces, in plain terms

Drums. A membrane held at its edge sounds at notes fixed by its shape. For the square of side 1 they
are pi^2 (m^2 + n^2); for the equilateral triangle (16 pi^2/9)(m^2 + mn + n^2); the two right triangles
got by halving these keep exactly the notes whose pattern changes sign across the cut. A finite
element solver written for this stop reproduces the first six of each to two parts in a million.

Hearing the shape. Add up exp(-lambda t) over all notes. For small t the sum is A/(4 pi t) less
L/(8 sqrt(pi t)) plus a constant that depends only on the corner angles: 1/4, 1/3, 3/8, 5/12 for the
four drums. So the notes give away the area, the perimeter and something of the corners. The count of
notes below 50,000 is 3,912, 1,670, 1,931, 820 against 3,908, 1,670, 1,929, 819 from area and perimeter.

The regular polygons. Lowest note times area: 22.79 (triangle), 19.74 (square), 18.92, 18.59
(hexagon), ... 18.22 (12 sides), falling towards the disc's 18.17 and never reaching it: of all drums
of one area the round one is lowest. The excess over the disc shrinks like 4.81/n^3.

Torsion. Twist a bar whose cross-section is the polygon; its stiffness is P = twice the integral of
the solution of -Laplacian u = 2. For the triangle u is the product of the three distances to the
sides (times 4/sqrt 3) and P = sqrt 3/80; for the square P = 0.140577. Measured by the square of the
area, P rises with the number of sides (0.1155, 0.1406, 0.1494, 0.1534, ... 0.1584) towards the
disc's 0.1592: the round bar is stiffest. The product P lambda_1^2 falls (59.99, 54.77, 53.49, ...
52.57) towards the disc's 52.54.

The surfaces of the solids. A solid's surface is a closed flat world with a few cone points. The
tetrahedron's is a flat torus folded in two, so its notes are exact: 13.16, 39.48, 52.64, each three
times, then 92.12 six times; its heat trace is A/(4 pi t) + 1/2. For all five the first note is
triple, as on a round sphere, and lambda_1 times area is 22.79 (tetrahedron), 24.79 (octahedron),
25.00 (cube), 25.11 (icosahedron), 25.13 (dodecahedron), against 25.133 for the round sphere, which
no surface of this kind can pass.

Waves. Strike a region at rest inside the unit ball and listen at the centre. In space the signal
is t (1 - t^2)^2 and stops dead at t = 1. In the plane it never stops: 0.350, 0.118, 0.056 at t = 0.5,
1.5, 3. A finite-difference solution of both agrees to 2e-7.

A shock. Burgers's equation carries each value of u at its own speed, so a sine wave steepens and
breaks at t = 1/pi. Until then the integral of u^2 keeps its value 1; after, it is lost in the shock:
0.0236 at t = 5, when the wave is a sawtooth of height 0.188.

## Joins to earlier stops

- Stop 1: corners of the regular polygons (edge scaled to 1) and of the five solids; faces by stop
  10's tool.
- Stop 32's tool for putting a polygon's corners in order.

## Not predicted, read from the data

- The octahedron's first note, 7.15538, is the hexagon's lowest note 7.15534 to the accuracy of the
  surface mesh. By hand: four faces round a corner of the octahedron are four sixths of a hexagon
  round its centre, the hexagon's lowest pattern has sixfold symmetry, and the square equator is a
  mirror; so the pattern, continued with a change of sign, is a note of the whole surface.
- The tetrahedron's lambda_1 A is the equilateral triangle's, 22.7929, exactly (4 pi^2 sqrt 3/3).
- The second group of notes: three for the tetrahedron (at exactly 3 times the first); two then three
  for the octahedron (2.45 and 3.48 times); three then two for the cube (2.76 and 3.39 times); five
  together for the icosahedron (2.991 times) and the dodecahedron (2.9975 times). On a round sphere it
  is five at 3 times.
- lambda_1 A over 8 pi: 0.9069, 0.9862, 0.9946, 0.9990, 0.9997.
- The excess times n^3 for 3 to 12 sides: 6.87, 5.53, 5.16, 5.01, 4.94, 4.90, 4.87, 4.85, 4.84, 4.84.
- The largest value of u in the square is 0.14734 and in the hexagon of side 1 0.40479.
- The heat trace's neglected term for the half triangle at t = 0.01 is -8.8e-9.
- Godunov's scheme at t = 5: largest value 0.187997 against 0.187962, energy 0.023597 against 0.023560.

## Limits

1. Linear finite elements on three meshes with one step of extrapolation. For the polygons what the
   extrapolation changed is below 4e-7; for the surfaces of the solids up to 3e-4 in the note (1e-3 in
   lambda_1 A), which is far less than the gaps between the solids, the smallest being 0.017.
2. Only the lowest note of each polygon, from one slice with its symmetry assumed.
3. The octahedron and hexagon agree to 5 figures; my argument for exact equality is by hand.
4. The heat trace and Weyl's count use the four shapes whose notes are exact; no polygon beyond them.
5. Waves at the centre only, for one initial state; one shock, one scheme.
6. Nothing on existence or regularity theory, on elliptic systems, or on equations in more than three
   variables.
7. Not found in a source (rows 732, 734, 737, 740, 744, 746, 747, 748, 750, 752): among them the
   hexagon's 7.1553, the triangle's torsion, Kohler-Jobin's and Hersch's inequalities and the
   tetrahedron's notes. All but the credit of row 737 are covered by computation.

## Reproduce

    uv run python -m atlas.stop34.build   # about 13 seconds; needs the data of stop 1 and tools of stops 10 and 32
    uv run python -m atlas.stop34.judge
