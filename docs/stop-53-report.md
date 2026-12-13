# Stop 53 report: approximations and expansions

2026-12-12. Predictions: docs/stop-53-predictions.md (commit c0274a4, before any code). No amendment.
Verdicts: data/approx/judge.json. Sources: docs/sources.md rows 1069 to 1084.

## Result

6 of 6 held. Three slips in my code, none in a prediction (imprecision 43): a smoke test of the Remez code on x^3
showed one of A1's twelve values (0.25) before the build; the first build crashed because my starting points for |x|
clustered like t^2 near 0 and made the linear system singular at degree 62 (condition about 1e16; Chebyshev points in
t = x^2 fixed it); the second crashed evaluating the [0/1] Pade approximant at x = 1, where its denominator is 0 (an
unpredicted column, now left empty there). No judged number was written before the run that completed.

| | Prediction | Result |
|---|---|---|
| A1 | Remez: x^n by degree n - 1 has error 2^(1-n) with extremes at cos(k pi/n), n = 1 to 12 | held (12) |
| A2 | 2 E_2(abs x) = 1/4; 64 E_64 within 0.5% of Bernstein's constant | held (32) |
| A3 | Gibbs peak (2/pi) Si(pi); Fejer means never above 1 | held (2) |
| A4 | Lattice quantizers: exact from stop 1's polytopes and by Monte Carlo; bcc beats fcc | held (8) |
| A5 | Pade approximants of e^x and their leading errors, 49 of them, in exact fractions | held (49) |
| A6 | Huygens's polygon rule on stop 1's polygons; Archimedes's bounds at 96 sides | held (15) |

What each check is worth. A1 converges to 5.5e-14 from a start that was deliberately not Chebyshev's points. A2: 64 E_64
= 0.2801266 against 0.2801695, 0.015% below. A3: the peak at K = 500 is 3.3e-7 above the limit. A4's exact values come
from stop 1's corners (cones over the triangulated boundary) and match the closed forms to 1e-15; the Monte Carlo, an
independent route through Conway and Sloane's decoders, agrees for all eight within 2.2 standard errors, including E8,
which has no exact cell here. A5 solves the Pade equations from scratch, not from the formulas. A6's band was set from a
series I worked out by hand; the measured ratios (1.0004 to 1.110) fall inside it.

## What was built (data/approx/)

- chebyshev_remez (12), bernstein (32: even n to 64), gibbs (8 values of K), quantizers (8), pade (49), polygons (15);
  build_log.json holds the Gibbs peak and the Fejer maximum.

## The pieces, in plain terms

- The best a polynomial can do at hugging x^n with one degree less is to miss it by 2^(1-n), and the leftover is
  Chebyshev's polynomial, which wiggles between equal highs and lows.
- |x| has a corner, so polynomials approach it slowly: the best error times the degree settles at Bernstein's constant
  0.2802 (0.28013 at degree 64).
- A Fourier series of a jump overshoots by about 9% of the jump however many terms are kept (Gibbs); averaging the partial
  sums (Fejer) removes the overshoot.
- Rounding points to a lattice: the mean squared error per dimension, at unit cell volume, is 1/12 for whole numbers, and
  smaller for better lattices: hexagonal 0.0802, body-centred cubic 0.0785 (a little better than face-centred, 0.0787),
  D4 0.0766, E8 0.0717. The cells are stop 1's polytopes, as stop 45 found.
- Pade approximants are fractions of polynomials that match e^x as far as possible; the [6/6] one gives e to 4.8e-13.
- Polygons around and inside a circle squeeze pi; Huygens's mix (2 x inscribed + circumscribed)/3 is far closer than
  either, with an error near pi^5/(20 n^4).

## Joins to earlier stops

- Stop 1's polygons and polytopes (hexagon, cube, truncated octahedron, the cuboctahedron's polar, tesseract, 24-cell);
  stop 45's identification of the Voronoi cells; stop 7's lattices.

## Not predicted, read from the data

- n E_n(|x|) rises steadily: 0.25, 0.27048, 0.27557, 0.27752 at n = 2, 4, 6, 8, and 0.2801266 at 64.
- The Gibbs peak's excess over the limit falls about like K^(-2): 2.3e-3 at K = 5, 8.1e-6 at 100, 5.3e-8 at 1,000.
- Diagonal Pade approximants of e at x = 1 gain about two and a half digits per step: errors 1.7, 0.28, 4e-3, 2.8e-5,
  1.1e-7, 2.8e-10, 4.8e-13 for [0/0] to [6/6].

## Limits

1. Remez in double precision, up to degree 32 in t (64 in x).
2. One jump function; one Fejer mean.
3. Exact second moments only for cells with a stop-1 polytope (not E8, whose cell has 19,440 corners).
4. Pade only for e^x and m, n <= 6.
5. Not found in a source (rows 1072, 1077 to 1080, 1082): the best quadratic for |x|, three quantizer constants, the
   decoders, the Pade error coefficient. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop53.build   # about 15 seconds; needs the data of stops 1 and 45
    uv run python -m atlas.stop53.judge
