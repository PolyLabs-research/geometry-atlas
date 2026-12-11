# Stop 28 report: mechanics of particles and systems

2026-12-11. Predictions: docs/stop-28-predictions.md (commit 293c20e, before any code; amendment 1, a
corrected decimal, before any code). Verdicts: data/mechanics/judge.json. Sources: docs/sources.md rows
569 to 591.

## Result

5 of 5 held, on the first build and the first run of the judge. No prediction's content was changed.

| | Prediction | Result |
|---|---|---|
| M1 | Kepler's problem: conserved quantities and period, the brackets of L and A, time averages against stop 22, Bertrand's angles | held (22 rows) |
| M2 | Moments of inertia of the five regular solids, full and hollow; Euler's equations for a free body | held (8) |
| M3 | Masses and springs on stop 20's 23 regular polytopes: traces, motions without energy, the simplices' modes | held (41) |
| M4 | Lagrange's points of the Earth-Moon system, Routh's limit, the figure-eight, masses on regular polygons | held (26) |
| M5 | Leapfrog against Runge-Kutta; an adiabatic invariant; Foucault's pendulum | held (7) |

One slip of mine, on the record (imprecision 21). The committed text of M5 (c) gave the Foucault turn at
latitude 48.85 degrees as -4.7313631; -2 pi sin(48.85 degrees) is -4.7311722. The formula and the JSON
were right and the difference lies inside the tolerance. I found it on re-reading and noted it as
amendment 1 before any code.

What each check is worth. Recalled digits met by computation: the moments of the dodecahedron and
icosahedron, the three Lagrange points and their Jacobi constants, the figure-eight's starting values
and period. Worked out by hand before the build: the 23 counts of motions without energy, the
simplices' spectra, the 5/3 rule for hollow solids, the frequencies at the triangular points, the
polygons' angular speeds, the classical value n^2 against stop 22's n^2 - 1. Recalled formulas met by
computation: Bertrand's angles, the wobble and growth rates of a free body, the time averages. M3 (b)
is the sharpest: the counts follow from two different arguments (rigidity of polytopes with triangular
faces; no self-stress where d edges meet at a corner), and all 23 came out as predicted.

No self-test was run before the build.

## What was built (data/mechanics/)

- kepler_orbits (4), kepler_brackets (5), kepler_shells (5), apsidal_angles (8).
- inertia (5), euler_body (3).
- frameworks (23), simplex_modes (18).
- lagrange_points (5), triangular_points (4), figure_eight (7), polygon_equilibria (10).
- integrators (2), adiabatic (2), foucault (3).

## The pieces, in plain terms

Kepler. A planet's orbit keeps more than energy and angular momentum: a third vector A, pointing to the
nearest point of the orbit, stays fixed, and its length is the eccentricity. That is why the ellipse
does not turn. The six quantities L and A have brackets among themselves that are those of rotations
in four dimensions; stop 22 found the same symmetry in the hydrogen atom. The match is exact up to one
unit: the classical L^2 + A^2/(-2H) is n^2 at the energy of the n-th shell, the quantum value n^2 - 1.
Averaged over time the potential energy is twice the total, in the orbits here (to 2e-11) and in stop
22's 15 hydrogen states (to 2e-13). Change the force law and the orbit no longer closes: under a force
r^n a nearly round orbit swings from nearest to farthest point through pi/sqrt(3 + n), and only the
inverse square (n = -2) and the spring (n = 1) keep that angle at every size of orbit.

Rigid bodies. Each of the five regular solids has the same moment of inertia about every axis through
its centre: 1/20, 1/6, 1/10, 0.6074, 0.2618 of mass times edge squared for the tetrahedron, cube,
octahedron, dodecahedron and icosahedron. The hollow shells have exactly 5/3 of those. A body with
three different moments (1, 2, 3) spins steadily about its first and last axes, wobbling at 0.577 and
1.000 of the spin rate, but about the middle axis a disturbance grows at 0.577 of the spin rate.

Frameworks. Put a unit mass at every corner of a regular polytope and a unit spring along every edge.
The sum of the squared frequencies is twice the number of edges: the trace of stop 20's spectrum.
How many motions cost no energy tells whether the framework is rigid. The simplices, the
cross-polytopes, the icosahedron, the 24-cell and the 600-cell have only the rigid motions of space
(6 in three dimensions, 10 in four, up to 36 in eight). The cubes, the dodecahedron and the 120-cell
are floppy: 12, 30 and 1,200 motions, more than any others in their dimension. The d-simplex rings at
three notes: squared frequency d + 1 (all corners breathing together), (d + 1)/2 and 1.

Three bodies. In the frame turning with the Earth and Moon a small body can rest at five points: three
on the line, at 0.836915, 1.155682 and -1.005063 of the Earth-Moon distance, and two at the corners of
equilateral triangles. The triangular points are stable only if the lighter body has less than
0.0385209 of the total mass; for the Moon the small motions have frequencies 0.954 and 0.298 of the
orbital one. Three equal masses can chase each other round a figure-eight, each a third of the period
behind the next: integrated from Simo's starting values it returns to 3e-8. N equal masses on a
regular N-gon turn rigidly with a period from 8.27 (N = 3) down to 2.81 (N = 12).

Integrators and slow changes. Leapfrog makes an energy error of 0.0037 on an orbit of eccentricity 0.6
and keeps it there for a thousand periods; Runge-Kutta of order 4 starts a hundred times smaller and
loses energy steadily, a hundred times more after a thousand periods than after ten. Leapfrog also
keeps the angular momentum to rounding. When an oscillator's frequency is doubled slowly its energy
doubles too, and energy over frequency moves by 9e-12; done abruptly it nearly doubles. Foucault's
pendulum turns its plane by 2 pi sin(latitude) a day.

## Joins to earlier stops

- Stop 1: the five solids (coordinates, scaled to edge 1) and the regular polygons.
- Stop 20: the 23 regular polytopes, their edges and the traces of their spectra.
- Stop 22: the so(4) shells (n^2 - 1, dimension n^2) and the mean potential of 27 radial states.
- Stop 25's tool for ordering the faces of a solid; stop 23's automatic differentiation for the brackets.

## Not predicted, read from the data

- Every cube rings at one note only: all its non-zero squared frequencies are 2, in every dimension from
  3 to 8. Its edges meet at right angles, so each spring moves on its own.
- The golden ratio in the spectra: the dodecahedron's squared frequencies run from 3 - sqrt 5 = 0.7639
  to 2.6180 (the golden ratio squared); the 120-cell's from 0.1459 to 2.6180; the icosahedron's from
  2 - sqrt 2 = 0.5858 to 3.4271; the 600-cell's from 0.5086 to 6.5451.
- The cross-polytopes' highest squared frequency is 2(d - 1): 4, 6, 8, 10, 12, 14 for d = 3 to 8.
- Rigid frameworks with spare springs: the 16-cell has 2 more springs than it needs, the 24-cell 10,
  the 600-cell 250; the cross-polytopes 5, 9, 14, 20 in dimensions 5 to 8.
- Bertrand's angle at 0.7 of the circular speed under the force 1/r: 2.2027, against 2.2214 for a
  round orbit. Near the round orbit the five angles are right to 3e-14, 6e-13, 2e-7, 7e-8, 5e-6.
- Just above Routh's limit (0.0386) the two frequencies have merged at 0.7073 and the motion grows at
  the rate 0.0157; at 0.05 at 0.182.
- The figure-eight exchanges the bodies in the order 3, 1, 2 after a third of the period.
- Halving leapfrog's step divides its energy error by 4.016.

## Limits

1. Point masses, rigid bodies without torque, linear springs. No friction, no collisions, no heavy
   top, no continuum (that is stop 30 and after).
2. Frameworks are judged by counting eigenvalues below 1e-8; the smallest other one is 0.146 (the
   120-cell), so the count is not in doubt. Rigidity here is infinitesimal rigidity.
3. The higher-dimensional rigidity theorem I used (all two-dimensional faces triangles) was only
   partly found in a source (row 581); the counts are computed.
4. Three bodies: one mass ratio for the points on the axis, one orbit for the figure-eight, statics
   for the polygons (only the triangle was integrated, for one turn).
5. One step size and one orbit for the comparison of integrators.
6. Not found in a source (rows 571, 576, 578, 582, 583): the classical n^2, Bertrand's angle formula,
   the 5/3 rule, the count for polytopes with d edges at a corner, the simplices' spectrum.

## Reproduce

    uv run python -m atlas.stop28.build   # about 3 seconds; needs the data of stops 1, 20, 22 and the tools of stops 23, 25
    uv run python -m atlas.stop28.judge
