# Stop 30: measure and integration. Predictions

Written 2026-12-11 before any stop-30 code existed. Expected numbers: data/expected/stop-30.json. From memory
and hand reasoning. Every decimal below was produced by a script from the closed formula beside it (the
script only evaluates formulas; nothing of stop 30 had been computed). The tables I join to (stop 1's
polygons and solids, stop 6's sphere constants) were read in full for earlier stops; I also use stop 29's
tool for facets and stop 25's for symmetries.

How big is a set, and what does it mean to integrate: Cantor's set and its staircase, sets of fractional
dimension built from the atlas's shapes, integrals whose order matters, where the volume of a
high-dimensional body sits, and the uniform measure on groups of rotations.

## What will be built

1. Cantor's set, the fat Cantor set, the devil's staircase and Cantor's measure.
2. Self-similar sets: the ratio at which copies of a polygon or solid just touch, similarity dimensions,
   and dimensions estimated from sampled points.
3. Iterated integrals that disagree, the Gaussian integral and stop 6's volumes, limits under the
   integral sign.
4. Concentration: a coordinate of a random point of a sphere, shells of balls, the cube against balls.
5. Haar measure: random rotations, characters of SU(2), the rotation groups of the five solids.

## Predictions

- L1. (a) After n steps of Cantor's construction the length left is (2/3)^n. Covering by cells of length
  3^-k, the cells that meet Cantor's set have total length below 0.01 at k = 15: the set has length 0 in
  Riemann's sense too. (b) The fat Cantor set (remove middle intervals of length 4^-n at step n) has
  measure 1/2; the cells of length 2^-m that meet it have total length above 1/2 for m = 8, 12, 16, 20,
  decreasing, within 0.01 of 1/2 at m = 20, and the excess divided by the square root of the cell length
  stays between 0.5 and 4; no cell lies inside it. Its indicator has Lebesgue integral 1/2 and no Riemann
  integral. (c) The devil's staircase has integral 1/2 and integral of its square 3/10 (to 1e-5); the
  graph of its n-th approximation has length 1 - (2/3)^n + sqrt(1 + (4/9)^n): 1.4142136, 1.5351838,
  1.8769463, 1.9996993 for n = 0, 1, 5, 20, tending to 2 (to 1e-9). (d) Cantor's measure has mean 1/2
  and second moment 3/8 (to 1e-8). Its Fourier coefficients at 3^n do not die away: their size is the
  product of |cos(2 pi/3^k)| over k >= 1, 0.3714373567, for every n from 0 to 6 (to 1e-9).
- L2. (a) Copies of a convex shape P shrunk towards each corner just touch when the ratio is g/(1 + g),
  g being the size of an edge vector in the norm whose unit ball is the difference body P - P (stop 29's
  gauge). For the regular n-gon this is 1/(2 (1 + sum of cos(2 pi k/n) for k up to n/4)):
  0.5000000, 0.5000000, 0.3819660, 0.3333333, 0.3079785, 0.2928932, 0.2577728, 0.2360680, 0.2215655, 0.2113249 for n = 3 to 12; for the tetrahedron, octahedron and
  cube 1/2, for the icosahedron 1/(1 + phi) = 0.3819660, for the dodecahedron 1/(2 + phi) =
  0.2763932 (to 1e-9). (b) The similarity dimensions log N/log(1/ratio):
  1.58496, 2.00000, 1.67228, 1.63093, 1.65226, 1.69343, 1.62076, 1.59499, 1.59113, 1.59867 for the polygons; 2.00000,
  2.58496, 3.00000, 2.58193, 2.32962 for the tetrahedron,
  octahedron, cube, icosahedron, dodecahedron. (c) Counting cells exactly: 2^k, 8^k, 20^k cells of side
  3^-k meet Cantor's set, Sierpinski's carpet and Menger's sponge (k = 1 to 5). (d) The dimension estimated
  from the distances between sampled points (the slope of the fraction of pairs closer than r) is within
  5% of the similarity dimension for: Cantor set 0.6309; Koch curve 1.2619; Sierpinski triangle 1.5850; pentagon flake 1.6723; hexagon flake 1.6309; Sierpinski carpet 1.8928; Sierpinski tetrahedron 2.0000; octahedron flake 2.5850; icosahedron flake 2.5819; dodecahedron flake 2.3296; Menger sponge 2.7268.
- L3. (a) For (x^2 - y^2)/(x^2 + y^2)^2 on the unit square, integrating first over y and then over x gives
  pi/4 = 0.7853982, in the other order -pi/4 (to 1e-8). The integral of its absolute value over
  [e, 1]^2 is log(1/e) - pi/2 + 2 arctan e: 0.9311261, 3.0543732, 5.3389590 for e = 0.1, 0.01,
  0.001 (to 1e-7): it grows without bound. (b) The array with 1 on the diagonal and -1 just below it has
  row sums adding to 1 and column sums adding to 0 (exactly, 200 terms). (c) With stop 6's areas, the area
  of the unit (d-1)-sphere times Gamma(d/2)/2 is pi^(d/2), d = 1 to 10 (the Gaussian integral in polar
  coordinates), and the volume of the d-ball is the integral of the (d-1)-ball's volume times
  (1 - x^2)^((d-1)/2) over [-1, 1], d = 2 to 10 (to 1e-10). (d) The integral over [0, 1] of
  n x^(n-1)/(1 + x) is (n/2)(psi((n+1)/2) - psi(n/2)): 0.524877401, 0.502499875, 0.500250000 for
  n = 10, 100, 1000 (to 1e-9), tending to 1/2, the value of 1/(1 + x) at 1. The integral of n^2 x e^(-n x)
  over x > 0 is 1 for n = 1, 10, 100 although the functions tend to 0 at every point.
- L4. (a) One coordinate of a point drawn uniformly from the unit sphere in d dimensions has variance 1/d
  (d = 2, 3, 10, 100, 1000; to 1e-9 by quadrature). The part of the sphere with that coordinate within
  2/sqrt d of 0 has measure I(4/d; 1/2, (d-1)/2): 0.963212502, 0.955065275, 0.954553977 for
  d = 10, 100, 1000 (to 1e-9), tending to erf(sqrt 2) = 0.954499736; a million sampled points
  agree within 5 standard errors. (b) The outer shell of thickness 1/d holds 1 - (1 - 1/d)^d of a
  d-ball: 0.703704, 0.651322, 0.633968, 0.632305 for
  d = 3, 10, 100, 1000, tending to 1 - 1/e = 0.632121. (c) The ball inscribed in the unit cube
  holds stop 6's ball volume divided by 2^d of it, d = 2 to 10 (sampled for d up to 6: within 5 standard
  errors); the part of the cube nearer the centre than sqrt(d/12) is within 0.02 of 1/2 at d = 100.
- L5. (a) A rotation drawn from the uniform measure on the rotation group turns by an angle with density
  (1 - cos t)/pi: mean pi/2 + 2/pi = 2.2074161, probability of at most a quarter turn
  1/2 - 1/pi = 0.1816901 (a million rotations from random quaternions: within 5 standard errors).
  (b) The characters sin((2j+1)a)/sin a of SU(2), j = 0, 1/2, 1, 3/2, 2, are orthonormal for the measure
  (2/pi) sin^2 a da (to 1e-12 by quadrature; the sampled averages within 5 standard errors).
  (c) The rotation groups of the five solids, found from stop 1's coordinates, have 12, 24, 24, 60, 60
  elements (tetrahedron, octahedron, cube, icosahedron, dodecahedron); the average of the trace is 0,
  of its square 1, and of the number of corners left in place 1 (to 1e-12). Their angles: tetrahedron
  0, 120, 180 degrees (1, 8, 3 elements); octahedron and cube 0, 90, 120, 180 (1, 6, 8, 9); icosahedron
  and dodecahedron 0, 72, 120, 144, 180 (1, 12, 20, 12, 15).

## Borrowed theorems

Lebesgue's and Riemann's integrals; Cantor, Smith, Volterra; Hutchinson and Moran on self-similar sets;
Fubini and Tonelli; monotone and dominated convergence; the Gaussian integral; Levy's concentration on
spheres; Haar's measure and Weyl's integration formula; Burnside's lemma.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
