# Stop 38: geophysics. Predictions

Written 2026-12-12 before any stop-38 code existed. Expected numbers: data/expected/stop-38.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 38 had been
computed. I join to stop 1's coordinates (icosahedron, dodecahedron, cube; edge 2, scaled) and to stop
35's rule for integrals over a solid.

A planet as a geometric body: the shape rotation gives it, the pull of a buried solid, grids and maps
of the sphere, the shadow its core throws, its tides.

## What will be built

1. Maclaurin's spheroids and where Jacobi's ellipsoids branch off; the Earth's flattening.
2. Gravity above a buried cube.
3. Geodesic grids from the icosahedron.
4. Four map projections.
5. Seismic rays through a planet with a slow core.
6. Equilibrium tides.

## Predictions

- T1. A uniform fluid body turning about its short axis, eccentricity e. (a) Maclaurin:
  Omega^2/(pi G rho) = 2 sqrt(1 - e^2) (3 - 2e^2) arcsin(e)/e^3 - 6 (1 - e^2)/e^2. For e = 0.1, 0.5, 0.8127,
  0.93, 0.99 the gravitational potential on the surface, computed directly as half the integral over
  directions of the squared chord through the body, plus the centrifugal term with this Omega, is the
  same at 5 latitudes (to 1e-9 of its size), and the Omega^2 that equalises pole and equator is the
  formula's (to 1e-9). (b) The rate is largest at e = 0.92996, where Omega^2/(pi G rho) = 0.449331.
  (c) Jacobi's three-axis figures branch off at e = 0.81267, Omega^2/(pi G rho) = 0.37423 (recalled): a
  body with equatorial axes 1 and 0.999 is in equilibrium (surface potential the same at the ends of all
  three axes) for a short axis of 0.58243 (to 2e-4; that is sqrt(1 - e^2) times sqrt 0.999, the figure
  depending on the two long axes only through even powers of their difference), at a rate within 1e-4 of
  0.37423. (d) The Earth: m = Omega^2 a^3/GM = 0.0034614; a uniform Earth would have flattening
  1/231.9 (Newton's 1/230; from (a) solved numerically); with the moment of inertia 0.3307 M a^2, Radau and
  Darwin's rule (5m/2)/(1 + (25/4)(1 - (3/2)(0.3307))^2) gives 1/299.0, within 0.5% of the observed
  1/298.257.
- T2. A cube of edge 1 and density 1 (stop 1's cube), its pull computed with stop 35's rule. (a) The
  mean over all directions of the pull towards the centre at distance 3 is the point mass's 1/9 (to
  1e-9; Gauss). (b) Straight above the middle of a face the pull is weaker than a point mass's, and
  along a diagonal through a corner stronger. (c) Above a face the shortfall relative to the point mass
  falls with the 4th power of the distance: between distances 3 and 6 the fitted exponent is within 0.15
  of -4 (the next term is smaller by about (edge/distance)^2, at most a tenth at distance 3).
- T3. Cut each face of stop 1's icosahedron into nu^2 equal triangles and push the corners out to the
  sphere. (a) There are 10 nu^2 + 2 corners, 30 nu^2 edges, 20 nu^2 triangles; 12 corners have five
  neighbours and all others six (nu = 1 to 16); for nu = 1 they are stop 1's icosahedron and the middles
  of its faces point at the corners of stop 1's dodecahedron. (b) The spherical areas of the triangles
  add up to 4 pi (to 1e-9). (c) The largest area over the smallest grows with nu (nu = 2, 4, ..., 64)
  towards (R/r)^3 = 1.99281 (R, r the icosahedron's circumradius and inradius; the projection shrinks
  areas by the cube of the cosine of the angle from the face's middle) and at nu = 64 is below it by at
  most 3% (by hand: about 1.1/nu).
- T4. Maps of the unit sphere, their distortion measured from numerical derivatives at 1,000 random
  points between latitudes -80 and 80 degrees. (a) Mercator's map stretches equally in all directions
  (the two principal scales agree to 1e-6) by 1/cos(latitude). (b) Lambert's cylindrical map keeps
  areas (product of the scales 1, to 1e-6) and does not keep shapes. (c) The stereographic map from the
  south pole keeps shapes, with scale 2/(1 + sin(latitude)). (d) On the gnomonic map every great circle
  is a straight line (1,000 random triples of points of one great circle, to 1e-9).
- T5. A planet of radius 6371 with a core of radius 3480 in which waves travel at 8.0/13.7 of their
  speed in the mantle (both uniform). A ray that meets the core at incidence i comes out after a total
  angle 2 (i - arcsin(q sin i)) + pi - 2 arcsin(v sin i) round the centre (q, v the two ratios). Rays that
  miss the core reach distances up to 2 arccos(q) = 113.783 degrees. Rays through the core arrive
  between 137.673 and 180 degrees (the total angle runs from 180 down to 174.295 at
  i = 32.57 degrees and up to 222.327 at grazing, counted the short way round). So nothing direct
  arrives between 113.78 and 137.67 degrees: the shadow. Rays traced by vectors through the two spheres
  (100,001 take-off angles) give these three numbers to 0.01 degrees and put no arrival in the shadow.
- T6. Equilibrium tides: the range between high and low water of an ocean following the Moon's
  potential is (3/2)(M_moon/M_earth)(R/d)^3 R = 0.5352 m; the Sun's is 0.2458 m, 0.4592 of the
  Moon's (masses 1/81.30 and 332,946 Earths, distances 384,400 and 149.6 million km, R = 6371 km).
  Taking the exact potential of the distant body instead of its first term changes the Moon's range by
  less than 2.5% (the next term is R/d = 1.7% of the first, over 1.5) and the Sun's by less than 1e-3.

## Borrowed theorems

Maclaurin; Jacobi and Meyer on the branching; Newton and Clairaut on the Earth's figure, Radau and
Darwin's rule; Gauss's flux theorem; the lowest harmonic invariant of the cube; Euler's formula;
Mercator, Lambert and the stereographic and gnomonic maps; Snell's law in a sphere and the core's
shadow (Oldham, Gutenberg); the equilibrium tide.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
