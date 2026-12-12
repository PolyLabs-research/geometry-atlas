# Stop 53: approximations and expansions. Predictions

Written 2026-12-12 before any stop-53 code existed. Expected numbers: data/expected/stop-53.json. From memory and hand
reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in full and
used: stop 45's Voronoi cells (A2 = hexagon 2d-0004, A3 = polar of the cuboctahedron 3d-0005, A3* = truncated octahedron
3d-0009, D4 = 24-cell 4d-0007), stop 7's lattice determinants, stop 1's regular polygons (n = 3 to 12, 14, ..., 24).

## What will be built

1. A Remez exchange algorithm (Chebyshev basis).
2. Best uniform approximation of |x| (Bernstein's constant).
3. Fourier partial sums of a square wave (Gibbs) and their Fejer means.
4. Normalized second moments of lattice quantizers: exactly from stop 1's polytopes, and by Monte Carlo with
   nearest-lattice-point decoders.
5. Pade approximants of e^x in exact fractions.
6. Archimedes's and Huygens's polygons on stop 1's regular polygons.

## Predictions

- A1. Remez: the best approximation of x^n on [-1, 1] by polynomials of degree n - 1 has error 2^(1-n) (to 1e-10 relative),
  n = 1 to 12, with its n + 1 extremes at cos(k pi/n) (to 1e-6): Chebyshev's T_n / 2^(n-1) has the least maximum among
  monic polynomials.
- A2. E_n(|x|), the best error of |x| on [-1, 1] by degree n (even n = 2 to 64, through sqrt t on [0, 1] by degree n/2):
  n E_n = 0.25 at n = 2 (x^2 + 1/8; to 1e-10), and 64 E_64 within 0.5% of Bernstein's constant 0.280169499 (recalled).
- A3. The square wave sign(x) on (-pi, pi): the partial sum (4/pi) sum_(k <= 500) sin((2k+1)x)/(2k+1) peaks at
  (2/pi) Si(pi) = 1.178979744 to 1e-4 (an overshoot of 8.9490% of the jump); its Fejer mean (same harmonics, weights
  1 - j/(N+1), N = 1001) never exceeds 1.
- A4. Normalized second moment G = (1/n) int_V |x|^2 / vol(V)^(1+2/n) of the Voronoi cell (the mean squared rounding error,
  per dimension, at unit volume): Z2 (square) 0.0833333, A2 (hexagon) 0.0801875, Z3 (cube) 0.0833333, A3 (rhombic dodecahedron) 0.0787451, A3* (truncated octahedron) 0.0785433, Z4 (tesseract) 0.0833333, D4 (24-cell) 0.0766032, E8 0.0716821
  (Z: 1/12; A2: 5/(36 sqrt 3); A3*: 19/(192 2^(1/3)); D4: 13/(120 sqrt 2); E8: 929/12960; A3 recalled to 7 digits).
  (a) Exactly, from the cells named by stop 45 (stop 1's corners, cones over a triangulated boundary), to 1e-9 against the
  closed forms and 1e-6 for A3. (b) By Monte Carlo, 4 million uniform points rounded by the Conway-Sloane decoders
  (Z^n; D_n; A_n; bcc = Z^3 and its half-shift; E8 = D8 and its half-shift), for all eight, within 4 standard errors.
  (c) Bcc beats fcc in 3 dimensions (0.07854 < 0.07875).
- A5. The [m/n] Pade approximant of e^x, solved in exact fractions for 0 <= m, n <= 6: numerator coefficients
  (m+n-k)! m! / ((m+n)! k! (m-k)!), denominator (-1)^k (m+n-k)! n! / ((m+n)! k! (n-k)!), and e^x Q - P begins with
  (-1)^n m! n! / ((m+n)! (m+n+1)!) x^(m+n+1).
- A6. On stop 1's regular polygons with n >= 6 sides (and n = 48, 96 built by formula), p = half the perimeter at
  circumradius 1 and q = half the perimeter at inradius 1 bracket pi, and Huygens's (2p + q)/3 - pi lies between
  pi^5/(20 n^4) and pi^5/(20 n^4)(1 + 5/n^2) (series: the next term is about 3.5/n^2). At n = 96: 223/71 < p = 3.14103195 < pi
  < q = 3.14271460 < 22/7 (Archimedes).

## Borrowed theorems

Chebyshev, Remez; Bernstein (and Varga and Carpenter); Gibbs, Wilbraham, Fejer; lattice quantizers (Conway and Sloane);
Pade, Hermite; Archimedes, Snell, Huygens.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated; all else exact.
