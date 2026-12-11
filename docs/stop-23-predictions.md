# Stop 23: relativity and gravitational theory. Predictions

Written 2026-12-11 before any stop-23 code existed. Expected numbers: data/expected/stop-23.json. From memory
and hand reasoning. While planning I read the earlier stops' tables (stop 1's four-dimensional shapes,
stop 21's 4-sphere row); nothing of stop 23 had been computed.

Space-time as geometry: the Lorentz group and the sky, motion round a black hole, the curvature of exact
solutions of Einstein's equations computed from their metrics, curvature on the edges of the atlas's
four-dimensional shapes (Regge), and the mechanics of black holes. Units with G = c = 1 and mass M = 1
unless said otherwise; signature - + + +.

## What will be built

1. The map from 2 x 2 complex matrices of determinant 1 to Lorentz transformations; boosts and their
   composition; the action on the sky (null directions) and on stop 1's icosahedron placed there;
   spinors; the Lorentz algebra from stop 22's Dirac matrices; polarisation of waves.
2. Geodesics of the Schwarzschild metric by numerical integration, with Christoffel symbols obtained from
   the metric by automatic differentiation: bound orbits, light rays, special orbits, free fall.
3. Riemann, Ricci and Einstein tensors of exact solutions from their metrics, by the same
   differentiation: Schwarzschild (two coordinate systems), Kerr, Reissner-Nordstrom, de Sitter,
   anti-de Sitter, Schwarzschild-de Sitter, plane waves, expanding universes.
4. Regge's discrete curvature on the boundaries of stop 1's four-dimensional shapes: deficit angles at
   the edges, and the action (sum of edge length times deficit) against that of a round 3-sphere.
5. Kerr black holes: horizon area and angular velocity from the metric, surface gravity, the first law.

## Predictions

- E1. (a) L(A) with entries (1/2) trace(sigma_mu A sigma_nu A*) preserves the Minkowski form, has
  determinant 1 and positive time-time entry, satisfies L(A) L(B) = L(AB), and L(A) = L(B) only for
  B = +-A (200 random pairs). (b) Two boosts along one line compose to the boost with velocity
  (u + v)/(1 + uv); two boosts at right angles compose to a boost and a rotation by the angle e with
  cos e = (g1 + g2)/(1 + g1 g2), g the Lorentz factors (10 pairs of velocities); for small velocities
  e is uv/2. (c) The boost exp(eta sigma_z / 2) moves a null direction at angle t from the z-axis to the
  angle t' with cos t' = (cos t + b)/(1 + b cos t), b = tanh eta; a Lorentz transformation maps circles
  on the sky to circles (20 random circles and transformations) and keeps all 495 cross-ratios of the 12
  corners of stop 1's icosahedron placed on the sky, while changing their mutual angles. (d) For a
  spinor psi the vector with components psi* sigma_mu psi is null and future-pointing, its direction is
  stop 22's Bloch vector, and L(A) carries it to that of A psi. (e) With stop 22's Dirac matrices,
  gamma^0 = beta and gamma^i = beta alpha_i satisfy the Clifford relations of signature (+ - - -);
  S^(mu nu) = (i/4)[gamma^mu, gamma^nu], J_i = (1/2) eps_ijk S^jk, K_i = S^0i satisfy [J, J] = iJ, [J, K] = iK,
  [K, K] = -iJ (with eps); (J + iK)/2 and (J - iK)/2 commute and each is a spin 1/2 on half of the
  space and 0 on the other half. (f) A rotation by an angle about the direction of travel turns the
  two transverse polarisations of a vector wave by that angle and the two transverse traceless
  polarisations of a tensor wave by twice that angle.
- E2. (a) For five bound orbits, the angle between successive closest approaches exceeds a full turn by
  4 K(m) / sqrt(1 - (6 - 2e)/p) - 2 pi, m = 4e / (p - 6 + 2e), K the complete elliptic integral, p and e being
  read off the orbit's nearest and farthest distances (to 1e-8); this lies within 30/p^2 (relatively)
  of (6 pi / p)(1 + (18 + e^2)/(4p)). For Mercury (GM/c^2 = 1476.625 m, a = 5.7909e10 m, e = 0.20563,
  period 87.969 days) it is 42.98 seconds of arc per century, to 0.01. (b) A light ray with impact
  parameter b is bent by an angle d with d b / 4 = 1 + (15 pi / 16)/b up to 20/b^2, for b = 20, 50, 100,
  1,000, 10,000, 100,000 (by quadrature; and by integrating the ray itself for b = 20, 50, 100, agreeing to
  1e-6 relatively); at the Sun's edge (b = 6.957e8 m) it is 1.751 seconds of arc. (c) Found from the
  metric by root finding: light circles at r = 3 with impact parameter 3 sqrt 3; the innermost stable
  circular orbit is at r = 6 with energy sqrt(8/9) and angular momentum 2 sqrt 3; the circular orbit
  with energy 1 is at r = 4. A ray with impact parameter 0.1% below 3 sqrt 3 falls in, one 0.1% above
  escapes. (d) On circular orbits at r = 8, 10, 20, 100 the angular velocity in coordinate time obeys
  Kepler's third law exactly, w^2 r^3 = 1 (to 1e-9), and proper time runs at the rate sqrt(1 - 3/r).
  (e) Free fall from rest at r = 10 reaches the centre after proper time pi 10^(3/2) / (2 sqrt 2) = 35.1241
  (to 1e-4), integrated through the horizon in Painleve and Gullstrand's coordinates; from rest at
  r = 2.0001 it takes pi (to 1e-3).
- E3. At 20 random points each: (a) the Ricci tensor vanishes (to 1e-9) for Schwarzschild in both
  coordinate systems, Kerr (a = 0.6), the plane wave with profile (x^2 - y^2) h(u), and the empty
  expanding universe (scale factor t, curvature -1), whose whole Riemann tensor vanishes; for the wave
  with profile (x^2 + y^2) h(u) it does not. (b) The sum of squares of the Riemann tensor is 48/r^6 for
  Schwarzschild, 48 (r^6 - 15 a^2 r^4 c^2 + 15 a^4 r^2 c^4 - a^6 c^6)/(r^2 + a^2 c^2)^6 with c = cos(theta)
  for Kerr, and 48/r^6 - 96 Q^2/r^7 + 56 Q^4/r^8 for Reissner-Nordstrom. (c) de Sitter space of radius l
  has Ricci = (3/l^2) metric, anti-de Sitter -(3/l^2), both with constant curvature +-1/l^2 and sum of
  squares 24/l^4; Schwarzschild-de Sitter has Ricci = Lambda times the metric. The ratio 3 of Ricci
  constant to curvature is that of stop 21's 4-sphere. (d) Reissner-Nordstrom has zero scalar curvature
  and mixed Einstein tensor diag(-1, -1, 1, 1) Q^2/r^4. (e) For expanding flat universes with scale
  factor t^(2/3), t^(1/2), exp(Ht) the Einstein tensor gives pressure over density 0, 1/3, -1. (f) The age
  of a flat universe in units of 1/H0 is 2/3 (matter only), 1/2 (radiation only) and 0.9641 for 30%
  matter and 70% cosmological constant, by quadrature (to 1e-4).
- E4. On the boundary of each of stop 1's 38 four-dimensional shapes that stop 10 has faces for, the
  angles of the cells round every edge add up to less than a full turn. For the six regular ones, with
  S the sum over edges of length times deficit and rho the radius of the 3-sphere of equal volume,
  S / (6 pi^2 rho) is 1.4101 (5-cell), 1.2052 (16-cell), 1.1470 (tesseract), 1.0759 (24-cell), 1.0202
  (600-cell), 1.0129 (120-cell), to 1e-3: the action of the round sphere is approached from above.
- E5. For Kerr holes with a = 0, 0.3, 0.6, 0.9, 0.99: (a) the area of the horizon r+ = 1 + sqrt(1 - a^2),
  by integrating the metric over it, is 8 pi r+; the angular velocity -g_t,phi / g_phi,phi there is the same
  at every latitude and equals a / (2 r+). (b) With area A(M, J) = 8 pi (M^2 + sqrt(M^4 - J^2)), differences
  give dM = (k / 8 pi) dA + W dJ with k = sqrt(1 - a^2)/(2 r+) and W the angular velocity from the metric
  (to 1e-6); and M = k A / (4 pi) + 2 W J exactly. (c) At a = 1 the surface gravity vanishes and the
  irreducible mass sqrt(A / 16 pi) is 1/sqrt 2: 29.29% of the mass can be extracted. For Schwarzschild
  k = 1/4 is half the slope of 1 - 2/r at the horizon, the temperature k / (2 pi) is 1/(8 pi) and the
  entropy A/4 is 4 pi.

## Borrowed theorems

The spinor map of the Lorentz group; Thomas and Wigner's rotation; Penrose and Terrell on the shape of
circles; geodesic equations; Schwarzschild's, Kerr's, Reissner and Nordstrom's, de Sitter's and Friedmann's
solutions; Regge's calculus; the laws of black-hole mechanics (Bardeen, Carter, Hawking; Smarr;
Christodoulou's irreducible mass); Hawking's temperature and Bekenstein's entropy.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated; 1e-9 for tensor
identities at random points (relative to the size of the metric's second derivatives).
