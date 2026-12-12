# Stop 55: integral transforms, operational calculus. Predictions

Written 2026-12-12 before any stop-55 code existed. Expected numbers: data/expected/stop-55.json. From memory and hand
reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in full and
used: stop 1's 16 regular polygons and 16 solids with their facet types (surface areas for edge 1:
tetrahedron 1.7321, octahedron 3.4641, cube 6.0000, truncated tetrahedron 12.1244, cuboctahedron 9.4641, icosahedron 8.6603, dodecahedron 20.6457, truncated cube 32.4347, truncated octahedron 26.7846, rhombicuboctahedron 21.4641, icosidodecahedron 29.3060, truncated cuboctahedron 61.7552, truncated dodecahedron 100.9908, truncated icosahedron 72.6073, rhombicosidodecahedron 59.3060, truncated icosidodecahedron 174.2920); stop 54's theta function of Z.

## What will be built

1. The Radon transform (chord lengths) of stop 1's polygons, and filtered back-projection.
2. Abel transforms of round functions, forward and inverse.
3. Numerical inversion of Laplace transforms (fixed Talbot contour).
4. Mellin transforms: the Gamma function, and the zeta function from the theta function of Z (Riemann's route).
5. Hilbert transforms and the Kramers-Kronig relations.
6. Shadows of stop 1's solids (the 3-dimensional projection transform) and Cauchy's formula.

## Predictions

- T1. Radon transform of each of stop 1's 16 regular polygons (circumradius 1), at 360 directions: (a) the chord length
  integrates over the offset to the area (n/2) sin(2 pi/n) (to 1e-12; exact for a piecewise linear function); (b) the
  widths average to the perimeter over pi (Cauchy), 2n sin(pi/n)/pi (to 1e-4 for 360 directions); (c) filtered
  back-projection (Ram-Lak kernel, 360 angles, 1,001 offsets on [-1.25, 1.25], a 201 x 201 grid on [-1.1, 1.1]^2)
  rebuilds the triangle, square and hexagon: every pixel farther than 0.05 from the boundary is within 0.05 of 1
  inside and of 0 outside.
- T2. Abel transforms A f(s) = 2 int_s^inf f(r) r dr / sqrt(r^2 - s^2), by quadrature, at 50 points: the disk's indicator
  gives 2 sqrt(1 - s^2) (the chord, = T1's limit), exp(-r^2) gives sqrt(pi) exp(-s^2), sqrt(1 - r^2) gives (pi/2)(1 - s^2)
  (to 1e-10); and the inverse, f(r) = -(1/pi) int_r^inf A'(s) ds / sqrt(s^2 - r^2), returns 1 from 2 sqrt(1 - s^2) at
  20 radii inside (to 1e-8).
- T3. Laplace inversion by Abate and Valko's fixed Talbot contour with M = 20 nodes in double precision: 1/(s+1) -> e^-t,
  1/(s^2+1) -> sin t, 1/sqrt s -> 1/sqrt(pi t), 1/(s(s+1)) -> 1 - e^-t, exp(-sqrt s)/s -> erfc(1/(2 sqrt t)), at
  t = 0.5, 1, 2, 5, each to 1e-7 relative.
- T4. (a) The Mellin transform of e^-x at s = 0.5, 1.5, 2.5, 3.7 is Gamma(s) (to 1e-12). (b) Riemann: with
  psi(t) = sum_(n>=1) exp(-pi n^2 t) (half of stop 54's theta of Z, minus one half),
  pi^(-s/2) Gamma(s/2) zeta(s) = 1/(s(s-1)) + int_1^inf psi(t) (t^(s/2-1) + t^(-(1+s)/2)) dt,
  which gives zeta(2) = pi^2/6, zeta(3) = 1.2020569032 (Apery), zeta(4) = pi^4/90, zeta(6) = pi^6/945, and, past the pole,
  zeta(-1) = -1/12 and zeta(1/2) = -1.4603545088 (recalled), all to 1e-10.
- T5. Hilbert transform H f(x) = (1/pi) PV int f(y)/(x - y) dy: (a) on 1,024 periodic samples (the FFT's analytic signal)
  cos 5x goes to sin 5x (to 1e-12); (b) 1/(1 + x^2) goes to x/(1 + x^2) at x = 0.5, 1, 2, 5 (principal value by subtracting
  the singularity, to 1e-8); (c) Kramers-Kronig for the oscillator chi = 1/(1 - w^2 - 0.2 i w): Re chi(w) =
  (1/pi) PV int Im chi(w')/(w' - w) dw' at w = 0.5, 1, 1.5 (to 1e-6).
- T6. Each of stop 1's 16 solids (edge 1): its shadow on a plane (area of the hull of the projected corners) equals half
  the sum over faces of |u.n| times face area (to 1e-12), and over 20,000 random directions the mean shadow is the surface
  area over 4 (Cauchy) within 4 standard errors: tetrahedron 0.4330, octahedron 0.8660, cube 1.5000, truncated tetrahedron 3.0311, cuboctahedron 2.3660, icosahedron 2.1651, dodecahedron 5.1614, truncated cube 8.1087, truncated octahedron 6.6962, rhombicuboctahedron 5.3660, icosidodecahedron 7.3265, truncated cuboctahedron 15.4388, truncated dodecahedron 25.2477, truncated icosahedron 18.1518, rhombicosidodecahedron 14.8265, truncated icosidodecahedron 43.5730.

## Borrowed theorems

Radon, the Fourier slice theorem, filtered back-projection (Ram-Lak; Kak and Slaney); Cauchy's mean width and surface area
formulas; Abel; Laplace, Talbot, Abate and Valko; Mellin, Riemann's continuation of zeta, Apery's constant; Hilbert,
Titchmarsh, Kramers and Kronig.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
