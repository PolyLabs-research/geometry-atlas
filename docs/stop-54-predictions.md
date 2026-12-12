# Stop 54: harmonic analysis on Euclidean spaces. Predictions

Written 2026-12-12 before any stop-54 code existed. Expected numbers: data/expected/stop-54.json. From memory and hand
reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in full and
used: stop 7's lattices (determinants, kissing numbers of A2 6 / A2* 6, A3 12 / A3* 8, D4 24 / D4* 24, E6 72 / E6* 54, E7 126 / E7* 56, E8 240 / E8* 240) and E8's
shells (2: 240, 4: 2160, 6: 6720, 8: 17520, 10: 30240, 12: 60480), stop 1's 16 regular polygons (3 to 24 sides).
Fourier transform convention throughout: F(xi) = integral of f(x) exp(-2 pi i x.xi) dx.

## What will be built

1. Theta functions of lattices and their duals (Gram matrices from Cartan matrices; enumeration by Fincke-Pohst).
2. Lattice points in disks (Gauss's circle problem).
3. Fourier transforms of polygons by a closed form (Green's theorem) against quadrature, and their decay.
4. Hermite functions under the Fourier transform; Heisenberg's uncertainty.
5. Quadratic Gauss sums.
6. Stop 1's polygons tending to the disk in Fourier space.

## Predictions

- H1. Poisson summation: theta_L(t) = sum over L of exp(-pi t |x|^2) equals det(L)^(-1/2) t^(-n/2) theta_(L*)(1/t), to 1e-12
  relative, at t = 1 and 1.3, for Z^n (n = 1 to 8) and A2, A3, D4, E6, E7, E8 with their duals (Gram matrix G and G^-1).
  Each Gram determinant and minimal-vector count equals stop 7's (for the lattice and its dual). E8's shells are 240 sigma_3(m)
  at norm 2m (E8's theta is the Eisenstein series E4): {'2': 240, '4': 2160, '6': 6720, '8': 17520, '10': 30240, '12': 60480, '14': 82560, '16': 140400} (stop 7 has norms 2 to 10, equal).
- H2. Gauss's circle problem, N(r) = #{(a, b): a^2 + b^2 <= r^2}: N(10) = 317, N(100) = 31417, N(1000) = 3141549 (recalled).
  The error P(r) = N(r) - pi r^2 has root-mean-square over r in [R, 2R] (1,000 evenly spaced r) growing like r^(1/2): slope
  of log RMS against log R over R = 10^2, 10^3, 10^4, 10^5 is 0.5 +- 0.05.
- H3. For each of stop 1's 16 regular polygons (circumradius 1), the closed form
  F(xi) = (i / (2 pi |xi|^2)) sum over edges (xi.n) L exp(-2 pi i xi.m) sinc(pi xi.(b - a)) (n outward unit normal, L length,
  m midpoint, sinc u = sin u / u) agrees with quadrature (Gauss-Legendre on the triangles from the centre, 40 x 40 points)
  to 1e-10 at 100 random xi with |xi| <= 5, and F(0) = area. Its envelope (largest |F| over |xi| in [s, 1.1 s]) falls
  like |xi|^-1 along an edge normal and like |xi|^-2 halfway between neighbouring normal directions: slopes over
  s = 100, 1000, 10000 within 0.05 of -1 and -2.
- H4. Hermite functions h_n(x) = H_n(sqrt(2 pi) x) exp(-pi x^2), n = 0 to 10: F h_n = (-i)^n h_n at 50 points (to 1e-10
  relative to max |h_n|, trapezoid rule on [-12, 12]), and (Delta x)(Delta xi) = (2n + 1)/(4 pi) (to 1e-10): equality in
  Heisenberg's bound 1/(4 pi) only for the Gaussian (n = 0).
- H5. Gauss sums G(n) = sum_(x mod n) exp(2 pi i x^2 / n), n = 1 to 2000: (1 + i) sqrt n if n = 0 mod 4, sqrt n if
  1 mod 4, 0 if 2 mod 4, i sqrt n if 3 mod 4 (to 1e-9 relative to sqrt n).
- H6. Stop 1's n-gons (circumradius 1) approach the unit disk, whose transform is J_1(2 pi |xi|)/|xi|: the largest
  difference over directions at |xi| = 1 falls like n^-2 (slope of log difference against log n over n = 12, 16, 20, 24
  within 0.2 of -2).

## Borrowed theorems

Poisson summation, Jacobi's theta, Hecke and the Eisenstein series E4; Gauss's circle problem (Hardy, Landau, Cramer on the
mean square); Green's theorem; Hermite, Heisenberg, Weyl; Gauss's sums; Bessel's J_1 for the disk.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated; all else exact.
