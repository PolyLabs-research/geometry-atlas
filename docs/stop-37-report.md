# Stop 37 report: fluid mechanics

2026-12-12. Predictions: docs/stop-37-predictions.md (commit 963c900, before any code; the script's output
read before committing). No amendment. Verdicts: data/fluids/judge.json. Sources: docs/sources.md rows 789
to 805.

## Result

6 of 6 held. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| Q1 | Pipes of polygonal section: friction, peak speed, the approach to steady flow | held (10 rows) |
| Q2 | Added mass of a moving polygon, from stop 25's capacities and by boundary elements | held (11) |
| Q3 | Point vortices on a sphere at the solids' corners: at rest; stable or not | held (5) |
| Q4 | Water waves: group speed, Kelvin's wake at four speeds, the slowest ripple | held (11) |
| Q5 | Boundary layers: Blasius, the stagnation point, separation | held (7) |
| Q6 | Karman's vortex street: its speed and its one spacing without growth | held (5) |

Slips of mine, on the record (imprecision 30). None touched a prediction.

a. Two tools stopped the build before any judged result. A bracket for the wave number held no root
   for waves running nearly across the ship's track. And I shot at the stagnation-point profile from a
   bracket whose ends both miss on the same side; the problem is too sensitive for that, and the tool
   now bisects on whether the profile overshoots.
b. Two thresholds had no derivation. Q3 (c) says the cube's vortices leave their corners by 0.1 before
   t = 100; that needs a growth rate above 0.115 and I had not worked the rate out (it is 0.154). Q6's
   "above 0.01" was a guess too (the values are 0.07 to 0.30). Both held, but not because I had earned
   them.

What each check is worth. Q1 (a) and (b) are arithmetic on stop 34's table (they test my reading of
the pipe problem as the torsion problem, and the recalled 15.05); Q1 (c) is a fresh computation in
time and meets stop 34's notes to 8 parts in 100,000. Q2 sets a formula from stop 25's capacities
against a boundary-element solution written for this stop: 0.07% apart at worst, and the same code
gives 1.00003 for a 200-gon. Q3 reproduces a published result (Kurakin) from stop 1's coordinates.
Q4 (b) was worked out by hand for four speeds and met to 2e-7 degrees. Q5 compares recalled constants
with a shooting solution; two of them agree with Wikipedia's to 12 figures. Q6 finds Karman's ratio
as the one spacing of five with no growth.

No self-test was run before the build.

## What was built (data/fluids/)

- pipes (10), added_mass (11), sphere_vortices (5), water_waves (11), boundary_layers (7),
  vortex_street (26).

## The pieces, in plain terms

Pipes. Slow flow along a pipe obeys the same equation as a twisted bar, so stop 34's numbers give it.
The friction factor times the Reynolds number is 13.33 for a triangular pipe, 14.23 for a square
one, 15.05 for a hexagonal one, rising to 15.71 at 12 sides; a round pipe has 16. The fastest
filament runs at 2.22, 2.10, 2.03 times the mean speed (round: 2). Turn the pressure on and the flow
settles at a rate equal to the lowest note of the section as a drum: stop 34's 52.64, 19.74, 7.155.

Added mass. A body pushed through ideal fluid drags fluid with it and feels heavier by an "added
mass". For a regular polygon it is the displaced mass times 1.581 (triangle), 1.188 (square), 1.049
(hexagon), 1.006 (12 sides), the same in every direction, and it follows from the capacity stop 25
computed for quite another purpose.

Vortices on a sphere. Equal vortices at the corners of any of the five solids stand still. Nudged,
those of the tetrahedron, octahedron and icosahedron only tremble (they stay within 0.00003 of their
corners); those of the cube and the dodecahedron run away, at rates 0.154 and 0.498, and are far
from their corners by t = 100. It is the same division as for charges in stop 35.

Water. In deep water a group of waves travels at half the speed of its crests. A ship's wake fills a
wedge of 19.47 degrees either side whatever the speed; on shallow water the wedge opens as the ship
nears the speed sqrt(g h) (19.48 degrees at half of it, 24.3 at 0.8, 46.1 at 0.95) and beyond it
closes again to arcsin(sqrt(g h)/U): 41.81 and 30 degrees at 1.5 and 2 times. The slowest ripple on
water moves at 23.1 cm/s and is 1.71 cm long.

Boundary layers. Along a flat plate the wall shear is 0.33206 in Blasius's units, the layer displaces
the stream by 1.7208 and has momentum thickness 0.66411. At a stagnation point the shear is 1.23259.
Against a rising pressure the shear falls and vanishes at b = -0.198838: the flow separates.

The vortex street. Two staggered rows of opposite vortices travel along themselves at
tanh(pi h/a)/(2a). Small disturbances grow at every spacing tried except h/a = 0.2806, where the
growth is 2e-8; close by it rises in proportion to the distance from that ratio.

## Joins to earlier stops

- Stop 34: torsion, largest value and lowest note of the polygons; its finite elements.
- Stop 25: capacities of the polygons. Stop 1: the polygons and the five solids. Stop 32's ordering.

## Not predicted, read from the data

- For the vortices the log-energy has 0, 0, 2, 0, 8 directions of descent (tetrahedron, octahedron,
  cube, icosahedron, dodecahedron): the same counts as for the charges of stop 35.
- The stable solids' fastest tremble: 0.119, 0.159, 0.367 (tetrahedron, octahedron, icosahedron).
- Boundary elements with half the panels: 1.5857, 1.1899 (triangle, square) against 1.5822, 1.1888
  and the formula's 1.5811, 1.1884: the computed values come down towards the formula.
- Near Karman's ratio the growth is 0.037 at 0.270, 0.016 at 0.276, 0.002 at 0.280, 0.012 at 0.284,
  0.033 at 0.290.
- Blasius's form with the other scaling has wall shear 0.4695999884.

## Limits

1. Pipes: steady, slow flow only; the friction numbers are stop 34's numbers in other units.
2. Added mass by boundary elements is good to about 0.1% (it falls towards the formula as panels are
   added); only polygons.
3. Vortices: one nudge per solid, followed to t = 100; stability read from the linear rates.
4. The wake angle is the edge of where energy can go, not a picture of the wake.
5. The street's disturbances are those of period 8a; viscosity is absent throughout except in Q1, Q5.
6. Not found in a source (rows 789, 791, 792, 793, 794, 796, 802, 805): the pipe-torsion link, the
   three friction numbers, the rate of approach, the added-mass formula and the square's 1.188, the
   vortex equation, two of Blasius's numbers, Karman's ratio. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop37.build   # about 5 seconds; needs the data of stops 1, 25, 34 and tools of stops 32, 34
    uv run python -m atlas.stop37.judge
