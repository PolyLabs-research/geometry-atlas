# Stop 36: optics and electromagnetic theory. Predictions

Written 2026-12-11 before any stop-36 code existed. Expected numbers: data/expected/stop-36.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 36 had been
computed. Tables read in full earlier and used here: stop 1's shapes and coordinates (edge 2, scaled),
stop 34's regular_polygons.

Light on the atlas's shapes: mirrors arranged as its reflection groups, openings shaped as its polygons,
pipes with its polygons as cross-section, the solids' corners as states of polarisation; and the
classical laws at a flat surface, in a raindrop and between two mirrors.

## What will be built

1. Kaleidoscopes of two and three mirrors.
2. Fraunhofer's diffraction by a polygonal opening.
3. Waveguides with a regular polygon as cross-section.
4. Fresnel's formulas, total reflection, thin films.
5. Polarisation: polarisers, wave plates, the geometric phase.
6. The rainbow; a resonator of two mirrors.

## Predictions

- O1. (a) A point between two mirrors that meet at the angle pi/n has, with itself, 2n images
  (n = 2 to 12; found by reflecting until nothing new appears). (b) Three mirrors through one point with
  angles (pi/p, pi/q, pi/2) between them, (p, q) = (3, 3), (4, 3), (5, 3): a point off the mirrors has
  24, 48, 120 images. If it is equally far from the three mirrors, the images are the corners of
  stop 1's truncated octahedron, truncated cuboctahedron and truncated icosidodecahedron: the same
  sorted list of distances between corners (to 1e-9, scaled to edge 1) and circumradius
  1.581139, 2.317611, 3.802394. (c) Three mirrors at right angles send every ray back the way it came:
  after the three reflections its direction is exactly reversed (1,000 random rays).
- O2. The far field of a uniformly lit opening P is F(k) = the integral over P of exp(-i k.x). For
  stop 1's regular n-gons with circumradius 1: (a) F(0) is the area, and the sum over the sides
  (i/|k|^2) sum (k.normal) L exp(-i k.m) sinc(k.t L/2) (m the middle of a side, t its direction, L its
  length, sinc(x) = sin(x)/x) equals a direct numerical integral at 50 random k with |k| <= 30, to 1e-9,
  for n = 3 to 12. (b) The intensity |F|^2 is unchanged by a turn of 2 pi/n and by k -> -k, so for odd n
  by a turn of pi/n: the triangle's pattern is six-fold. (c) Along the normal of a side the envelope of
  |F|^2 (its largest value over |k| from 50 to 100 against 100 to 200) falls like |k|^-2; along the
  direction of a corner it falls like |k|^-4 for n = 4, 6, 8 and like |k|^-2 for n = 3, 5, 7 (fitted
  exponents within 0.15). (d) For the 12-gon the first zero of F along the direction of a corner and
  along the normal of a side is within 1% of the disc's j_(1,1)/R = 3.9211, R = 0.977205 the radius of the
  disc of equal area (j_(1,1) = 3.831706, recalled).
- O3. A pipe with perfectly conducting walls whose cross-section is the regular n-gon carries two
  families of waves: TM, whose cut-offs are the notes of the drum (stop 34), and TE, whose cut-offs are
  the notes of the free membrane (eigenvalues with no condition at the edge, 0 left out). (a) The
  lowest free note is 16 pi^2/9 = 17.5460 for the triangle of side 1 and pi^2 = 9.8696 for the square
  (finite elements, to 1e-4 of their size), and for every n from 3 to 12 it is double. (b) Times the
  area it rises with n and stays below the disc's pi j'^2 = 10.6499 (j' = 1.841184, the first zero of
  the derivative of J_1, recalled; Szego and Weinberger). (c) It is always below stop 34's lowest drum
  note, so the first wave to pass is a TE wave; the ratio of the two falls with n from 3 (triangle) and
  2 (square) and stays above the disc's (j/j')^2 = 1.7060 (my guess).
- O4. A flat surface between air and glass of index 1.5, the amplitudes found by solving the boundary
  conditions as linear equations at each angle. (a) They are Fresnel's formulas (to 1e-12); reflected
  plus transmitted power is 1; at normal incidence 0.0400 is reflected. (b) Light polarised in the plane
  of incidence is not reflected at Brewster's angle arctan 1.5 = 56.3099 degrees. (c) From inside,
  reflection is total beyond 41.8103 degrees, and the two polarisations then differ in phase by at most
  2 arctan((n^2 - 1)/(2n)) = 45.2397 degrees, at 51.6712 degrees (to 1e-3). (d) Films a quarter wave thick,
  by the matrix method: one film of index sqrt 1.5 on the glass reflects nothing (below 1e-12); one of
  1.38 reflects 0.014110; N pairs of 2.3 and 1.38 reflect 0.707184, 0.984005, 0.999903 for N = 2, 5, 10 (to 1e-9).
- O5. (a) Unpolarised light through N + 1 ideal polarisers, each turned by 90/N degrees from the last,
  keeps (1/2) cos^(2N)(pi/2N) of its power: 0.125000, 0.390273, 0.487813 for N = 2, 10, 100; through two crossed
  ones alone, 0. (b) A wave plate of retardance d with its axis at angle a acts on the sphere of
  polarisation states (Stokes's vectors) as a rotation by d about the axis (cos 2a, sin 2a, 0) or its
  opposite (20 random plates, to 1e-12). (c) Put the corners of a solid from stop 1 on that sphere as
  states of polarisation. Carried round a face from corner to corner, the state returns with a phase
  (the argument of the product of the overlaps <a|b><b|c>...<z|a>) equal in size to half the solid
  angle of the face, 2 pi/F: 1.570796 (tetrahedron), 1.047198 (cube), 0.785398 (octahedron), 0.523599 (dodecahedron), 0.314159 (icosahedron), for every face (to 1e-9).
- O6. (a) Rays through a drop of water of index 4/3, traced by Snell's law for 200,001 heights: with
  one reflection inside, the angle between the incoming and the returning ray has the largest value
  42.0297 degrees; with two, the smallest value 50.9781 degrees (to 1e-3): the two rainbows.
  (b) Two mirrors with g_1 = 1 - d/R_1 and g_2 = 1 - d/R_2: a ray bounced 2,000 times stays near the
  axis exactly when 0 < g_1 g_2 < 1, for all g_1, g_2 from -1.5 to 1.5 in steps of 0.25 not on the border
  g_1 g_2 = 0 or 1.

## Borrowed theorems

Coxeter on kaleidoscopes and Wythoff's construction; Fraunhofer and Airy; waveguide modes and the
Laplacian (Rayleigh); Szego and Weinberger; Fresnel, Brewster, Snell; Abeles's matrices for films;
Malus, Jones, Mueller, Stokes, Poincare, Pancharatnam; Descartes on the rainbow; Kogelnik and Li on
resonators.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
