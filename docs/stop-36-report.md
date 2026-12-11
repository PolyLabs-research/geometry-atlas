# Stop 36 report: optics and electromagnetic theory

2026-12-11. Predictions: docs/stop-36-predictions.md (commit 9fed516, before any code; I read the script's
output before committing). Amendment 1: docs/stop-36-amendment-1.md (commit 28cf924). Verdicts:
data/optics/judge.json. Sources: docs/sources.md rows 769 to 788.

## Result

5 of 6 held as committed. O2 failed and is kept as failed; its amended form O2b failed as well.

| | Prediction | Result |
|---|---|---|
| O1 | Kaleidoscopes of two and three mirrors; the corner reflector | held (14 rows) |
| O2 | Diffraction by a polygonal opening: formula, symmetries, decay, the 12-gon's first zero | FAILED (10) |
| O2b | The decay measured by a compensated envelope (amendment 1) | FAILED (12) |
| O3 | Waveguides: the free notes of the polygons against the disc and against stop 34's drum notes | held (10) |
| O4 | A flat surface: Fresnel, Brewster, total reflection; quarter-wave films | held (96) |
| O5 | Polarisers, wave plates, the geometric phase round the faces of the solids | held (9) |
| O6 | The two rainbows; stable and unstable resonators | held (144) |

The failure. O2 (c) says the intensity of the pattern falls like |k|^-2 along the normal of a side and
like |k|^-4 through a corner of an even polygon, "fitted exponents within 0.15", the fit being the
largest value in one window of |k| against the next. Clauses (a), (b) and (d) held. For (c) the
exponents along a normal were within 0.13 of -2, but through a corner of the square, hexagon and octagon
they came out at -3.83, -3.67, -4.59. The rule of measurement was mine and could not carry the
tolerance: the first crest inside a window can sit anywhere within one period of its lower end.

The amendment, registered after seeing those exponents and before computing anything else: multiply the
intensity by the power it is said to fall with and compare the largest values in the two windows, to
15%. For the even polygons this is met to 0 to 2% (the corner values are 64.0 and 64.0 for the square,
192.0 and 192.0 for the hexagon): the fourth power is plainly right. But for odd polygons the two
values differ by 1%, 8% and 16.5% (3, 5, 7 sides), and 16.5% is beyond my 15%. There the next term falls
only like 1/|k| and is still large at |k| = 100; I had not worked that out. O2b failed. What the data
support: the powers 2 and 4; what failed: both of my tolerances.

Five faults in my build and checks, on the record with the above (imprecision 29). None touched a
prediction.

a. A search that could not end. I looked for the pattern's first zero by a change of sign. For odd
   polygons there need be none, and the first build ran until I stopped it; for the square along its
   diagonal the far field is a square (sin x/x)^2 that touches zero without crossing. Replaced by a
   search for the first minimum of |F|.
b. A test point at infinity for two mirrors at a right angle (I had used the tangent of pi/2).
c. A wrong sign in comparing the two phases under total reflection, which gave 179.85 degrees where
   the answer is 45.24.
d. A criterion in the judge that the prediction does not have (|F| below 1e-9 at the 12-gon's zero),
   which my minimiser could not meet. Replaced by an exact root; |F| there is 7e-17.
e. One starting ray for the resonators. For two unstable ones it lay exactly along the direction that
   shrinks, so they looked stable. Two rays are used now; the first values are kept in the table.

What each check is worth. Exact or nearly: the kaleidoscopes against stop 1's coordinates (1e-14),
the far field two ways (6e-15), the films (1e-15), the geometric phases (1e-15). Worked out by hand and
met: Brewster's and the critical angle, the largest phase difference and where it occurs, the chain of
polarisers, the two rainbow angles (traced ray by ray, 42.0297 and 50.9781), the resonator rule (142
pairs). A guess that held: the drum note over the free note falls with the number of sides and stays
above the disc's. Loose: the 12-gon's first zero was given 1% and came within 2 parts in a million of
the equal-area disc's. In O4 (a) the formulas and the boundary conditions are the same algebra.

No self-test was run before the build.

## What was built (data/optics/)

- kaleidoscopes (14). diffraction (10). waveguides (10).
- fresnel (90), films (6). polarisers (4), geometric_phase (5). rainbow (2), resonators (142).

## The pieces, in plain terms

Kaleidoscopes. Two mirrors meeting at pi/n show 2n copies of a point. Three mirrors set at the angles
of a solid's symmetry show 24, 48 or 120, and if the point is equally far from all three the copies
are exactly the corners of stop 1's truncated octahedron, truncated cuboctahedron and truncated
icosidodecahedron. Three mirrors at right angles send any ray straight back.

Diffraction. Light through a polygonal hole spreads into a pattern that is the Fourier transform of
the hole. It has a bright streak across each side, so a triangle gives six streaks and a square four.
Along a streak the intensity falls like the inverse square of the distance, between streaks like the
inverse fourth power. For the 12-gon the first dark ring is at 3.92109, the place it has for the
disc of the same area.

Waveguides. A hollow pipe passes a wave only above a cut-off set by its cross-section: one family has
the notes of the drum (stop 34), the other those of the membrane with a free edge. The lowest free
note is 17.546 for the triangle, 9.870 for the square, always double; times the area it rises from
7.60 to 10.64 towards the disc's 10.65, where the drum's falls. The free note is always the lower, so
the first wave through is of that family, and the gap to the next family shrinks from a factor 3
(triangle) and 2 (square) to 1.713 (12 sides); the disc has 1.706.

A surface of glass. Solving the conditions at the surface gives Fresnel's amplitudes. Glass of index
1.5 reflects 4% head on, nothing of one polarisation at 56.31 degrees, and everything from inside
beyond 41.81 degrees, where the two polarisations are shifted against each other by up to 45.24
degrees. A quarter-wave film of index sqrt 1.5 removes the reflection; one of 1.38 leaves 1.41%; 2, 5
and 10 pairs of films of 2.3 and 1.38 reflect 70.7%, 98.4% and 99.99%.

Polarisation. Two crossed polarisers pass nothing; put one between at 45 degrees and an eighth of the
light passes; with 11 in steps of 9 degrees 39%, with 101 steps 48.8%. A wave plate turns the sphere of
polarisation states about an axis. Carry a state round a face of a solid drawn on that sphere and it
comes back with a phase of half the face's solid angle: 90, 60, 45, 30, 18 degrees for the
tetrahedron, cube, octahedron, dodecahedron, icosahedron, the same for every face.

Rainbows and resonators. Rays through a drop of index 4/3 pile up at 42.03 degrees after one
reflection inside and at 50.98 after two. A ray between two mirrors stays near the axis exactly when
0 < g_1 g_2 < 1: 50 of the 142 pairs tried.

## Joins to earlier stops

- Stop 1: three uniform solids (corners, circumradii), the regular polygons, the five solids.
- Stop 34: the lowest drum notes of the polygons; its finite elements. Stop 25's faces of a solid.

## Not predicted, read from the data

- The square's far field along its diagonal first vanishes at 2 pi, touching zero; odd polygons have
  no exact zero on the lines tried (|F| dips to 0.049 for the pentagon, 0.003 for the heptagon).
- A turn by pi/n changes an even polygon's pattern by up to 0.18 (square), 0.06, 0.03, 0.015, 0.006
  (12 sides) of an intensity whose largest value is the squared area: the patterns become round.
- The third free note over the first: 3 (triangle), 2 (square), 2.57, 2.69, 2.72, ... 2.75 (12 sides).
- The rainbow rays enter at heights 0.8607 and 0.9501 of the drop's radius.

## Limits

1. The decay of the diffraction pattern is shown between |k| = 50 and 200 only, and for odd polygons
   it has not settled there.
2. Waveguides: the lowest free note only; nothing on losses or on fields.
3. One glass (1.5), one water (4/3), normal incidence for the films, ideal polarisers and plates.
4. No Maxwell solver: the cavity and the fields of the modes are not computed.
5. Not found in a source (rows 772, 773, 776, 777, 778, 784, 787): the far-field sum over sides, the
   decay powers, Szego and Weinberger's bound, the ratio's fall, the wave plate as a rotation, the
   second rainbow's angle. All but the decay powers are covered by computation within tolerance.

## Reproduce

    uv run python -m atlas.stop36.build   # about 10 seconds; needs the data of stops 1, 34 and tools of stops 25, 32, 34
    uv run python -m atlas.stop36.judge
