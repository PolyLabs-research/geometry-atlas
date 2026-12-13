# Stop 23 report: relativity and gravitational theory

2026-12-11. Predictions: docs/stop-23-predictions.md (commit 5f04767, before any code).
Verdicts: data/relativity/judge.json. Sources: docs/sources.md rows 422 to 447.

## Result

5 of 5 held, on the first run of the judge. No amendment.

| | Prediction | Result |
|---|---|---|
| E1 | The Lorentz group from 2 x 2 matrices; composition of boosts; the sky (circles, cross-ratios of stop 1's icosahedron); spinors; the Lorentz algebra from Dirac's matrices; polarisations | held (19 rows) |
| E2 | Schwarzschild: advance of the closest approach on 5 orbits and for Mercury; bending of light; special orbits; Kepler's law; free fall | held (22) |
| E3 | Curvature of 10 metrics from their components: vacuum solutions, squared Riemann tensors, Einstein metrics, expanding universes, ages | held (16) |
| E4 | Regge's deficit angles on 38 four-dimensional shapes; the six regular ones against the round 3-sphere | held (38) |
| E5 | Kerr holes: area and angular velocity from the metric, first law, Smarr's formula, the extremal hole | held (6) |

One slip of mine in the build, on the record (imprecision 16). My integrand for the bending of light by
quadrature carried a factor sqrt 2 too many. The Sun's value came out as 268,412 seconds of arc, which I
saw in the build's output before running the judge. After the correction the quadrature and the direct
integration of the ray agree to 5e-11. The prediction was not changed.

One thing the source check turned up. For the second-order term of the perihelion advance I found two
other expressions in the literature, with other coefficients. They use other definitions of the orbit's
size, or another space-time. Mine, (6 pi / p)(1 + (18 + e^2)/(4p)) with p and e taken from the nearest and
farthest distances, was not found stated anywhere. The data settles it for that definition: the
integrated orbits reproduce the exact elliptic formula to 8e-12, and the gap between that and my
second-order formula is 23 to 25 times 1/p^2 on all five orbits, from p = 23 to p = 1,010. A wrong
second-order term would leave a gap falling only as 1/p.

What each check is worth. The six Regge ratios (E4) were computed by hand to four digits before the
build, from dihedral angles and cell counts; the build gets them from stop 1's coordinates. The elliptic
formula, its expansion and the bound 30/p^2, the rotation angle of two boosts, the free-fall times and
the bending series (E1 b, E2) were also derived or recalled by hand and then met by numerical
integration. E3 and E5 test recalled formulas against curvature computed from the metric by automatic
differentiation; the first law in E5 ties the metric's frame dragging to a derivative of the area.
E1 a, c, d are theorems.

Before the build (after the predictions were committed) the self-test showed only that the tools work:
derivatives against finite differences, the scalar curvature 2 of the unit 2-sphere, a flat plane in
polar coordinates, and the Lorentz map of the identity.

## What was built (data/relativity/)

- lorentz_checks (9), wigner_rotations (10).
- orbits (5), solar_system (2), light_bending (6), special_orbits (3), circular_orbits (4), free_fall (2).
- curvature (10 metrics), universes (3), ages (3).
- regge (38). kerr_holes (6).

## The pieces, in plain terms

The Lorentz group. Every 2 x 2 complex matrix of determinant 1 gives a Lorentz transformation, and every
transformation comes from exactly two matrices: the same double cover as stop 22's spin. Two boosts in
one direction add their velocities by the famous rule; two boosts at right angles give a boost and a
rotation: 8 degrees at half the speed of light each, 74 degrees at 99%. On the sky a boost moves the
stars towards the direction of motion, but circles stay circles: with the 12 corners of stop 1's
icosahedron as stars, all 495 cross-ratios stay fixed while the angles between them change. A spinor is
a point of the sky (stop 22's Bloch vector), and the group acts on it linearly.

Round a black hole. Geodesics were integrated with the connection taken from the metric itself. A bound
orbit does not close: its nearest point advances each turn, by an exactly known elliptic integral; for
Mercury 42.98 seconds of arc per century. Light passing at distance b is bent by 4/b and a little more:
1.75 seconds of arc at the Sun's edge. Light can circle at r = 3; the last stable circular orbit is at
r = 6; a ray aimed 0.1% inside the critical distance 3 sqrt 3 falls in, 0.1% outside escapes. On circular
orbits Kepler's third law holds exactly. A fall from rest at r = 10 ends at the centre after 35.124 units
of the faller's time; inside the horizon nothing lasts longer than pi.

Curvature from the metric. Automatic differentiation gives the Riemann tensor of any metric written as
a formula. Schwarzschild's and Kerr's metrics are empty space (Ricci tensor zero to 1e-16) with squared
curvature 48/r^6 and its Kerr analogue. de Sitter and anti-de Sitter space have constant curvature, the
Lorentzian sisters of stop 21's 4-sphere, with the same ratio 3 of Ricci constant to curvature. A plane
wave is empty space exactly when its profile is harmonic. Universes expanding as t^(2/3), t^(1/2) and
exp(Ht) hold dust, radiation and a cosmological constant; a universe of 30% matter and 70% constant is
0.9641 Hubble times old.

Regge. On the boundary of a four-dimensional shape the cells are flat and curvature sits on the edges:
the angles of the cells round an edge fall short of a full turn. That shortfall is positive on every edge
of all 38 shapes. Summed with the edge lengths it approximates the curvature of a round 3-sphere of the
same volume, always from above: 41% too much for the 5-cell, 2.0% for the 600-cell, 1.3% for the 120-cell.

Black holes. For a spinning hole the area of the horizon, integrated from the metric, is 8 pi r+, and the
horizon turns at the same rate at every latitude. Changing the mass and spin a little changes the area
as the first law says, with the surface gravity as the hole's temperature. At the largest spin the
surface gravity is zero and 29.29% of the mass is rotational energy.

## Joins to earlier stops

- Stop 1: the icosahedron on the sky; 38 four-dimensional shapes with their edge and cell counts.
- Stop 6: the volume 2 pi^2 of the 3-sphere. Stop 10: the faces of the 38 shapes.
- Stop 20: angle defects (the same idea one dimension down, where the sum is exact).
- Stop 21: the 4-sphere's ratio of Ricci constant to curvature; Einstein metrics.
- Stop 22: the Bloch vector; Dirac's matrices; the double cover.

## Not predicted, read from the data

- All 38 shapes approach the round sphere from above. The closest is not a regular one: the shape with
  7,200 edges and 2,640 cells (4d-0037) is 0.43% above; five others lie within 1.1%.
- The curvature of the wave with profile x^2 + y^2 is exactly minus half the Laplacian of the profile.
- At p = 23 the closest approach advances by 1.027 radians per turn, 25% more than 6 pi / p.
- The rotation from two boosts at right angles: 0.29 degrees at 0.1 c each, 8.2 at 0.5 c, 42.9 at 0.9 c,
  73.9 at 0.99 c.
- Surface gravity of the spinning holes: 0.25, 0.244, 0.222, 0.152, 0.062, 0 for a = 0, 0.3, 0.6, 0.9, 0.99, 1;
  irreducible mass 1, 0.988, 0.949, 0.847, 0.755, 0.707.
- The next term of the bending series shows in the data: at b = 1,000 and 10,000 the gap is 10.7/b^2 (that is, 32/3).

## Limits

1. Test particles and light on fixed metrics. No solving of Einstein's equations, no gravitational
   radiation from sources, no numerical relativity.
2. Ten metrics given by formulas, at 20 random points each. No Petrov types, no horizons found
   numerically, no global structure (no Penrose diagrams).
3. Regge's calculus only as curvature of fixed shapes; the lengths were not varied, so no equations of
   motion.
4. Cosmology as three scale factors and three age integrals.
5. Black-hole mechanics for Kerr and Schwarzschild; the surface gravity of Kerr is taken from its formula
   and tested through the first law, not computed from the metric.
6. The second-order perihelion term rests on my derivation and the numerical test, not on a source.

## Reproduce

    uv run python -m atlas.stop23.build   # about 10 seconds; needs the data of stops 1, 10, 21 and the tools of stop 22
    uv run python -m atlas.stop23.judge
