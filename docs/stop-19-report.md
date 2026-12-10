# Stop 19 report: functions of a complex variable

2026-12-10. Predictions: docs/stop-19-predictions.md (commit 4703a02, before any code; amendment 1 in
commit d210fa5, also before any code). Verdicts: data/complex/judge.json. Sources: docs/sources.md rows 303 to 329.

## Result

4 of 6 held: three of the five original predictions and the amendment. W2 and W3 each failed on one clause
and are recorded as failed.

| | Prediction | Result |
|---|---|---|
| W1 | Maps of the disc onto the regular polygons with 3 to 12 sides: straight sides, corner distance from a Gamma formula, join to stop 1 | held (10) |
| W2 | (a) winding number on the unit circle = zeros inside, for stop 17's 19 polynomials; (b) critical points inside the hull of the zeros; (c) Mahler measures and Lehmer's number | FAILED on (a) for three polynomials; (b) and (c) held |
| W2b | (amendment) (a) for the other 16; for the three, winding 0 at radius 0.99 and the degree at radius 1.01 | held |
| W3 | Zeta: five special values; the functional equation to 1e-9; the first ten zeros; 29 and 649 zeros up to heights 100 and 1,000, by sign changes and by the argument principle | FAILED on the functional equation's tolerance; the rest held |
| W4 | The explicit formula with the 649 zeros against the table of primes, at x = 100 to 100,000 | held |
| W5 | Genus and group of 14 algebraic functions, from the permutations of their roots | held (14) |

The two failures, both mine.

W2 (a). Three of the 19 polynomials are cyclotomic: all their zeros are on the unit circle, the image of
the circle passes through 0, and a winding number does not exist. I saw this while planning the code,
before anything was computed, left W2 as written and registered W2b. For the other 16 the winding number
equals the number of zeros inside; for the three it is 0 just inside the circle and the full degree just
outside.

W3 (a). I predicted that Riemann's functional equation would hold to 1e-9 at 20 random points with real
part between -3 and 4. The worst was 2.1e-7. The cause is my summation, not the equation: when a real
part is below -2 the sum has terms up to 200^3 that cancel down to a small value, and digits are lost.
Over 200 further points the worst error was 8.6e-6 where a real part was below -2, and 4.1e-11 where
both were above -1. The tolerance I wrote did not allow for this. The prediction was not changed.

What each check is worth. W4 was the open one: a formula written from memory, with a constant I derived by
hand, fed with zeros the build had just found, against a table of primes it had no part in. W5 was 14
specific numbers obtained by following roots numerically, a method that could have gone wrong in many
ways. W3 (d) counts the zeros a second, independent way. W1's straight sides and W2 (b) follow from
theorems once the code is right. The self-test before the build (after the predictions were committed)
showed the polygons with 3, 4 and 7 sides, the special values of zeta, the zeros up to height 100 and
four of W5's curves.

## What was built (data/complex/)

- polygon_maps (10 rows). polynomial_zeros (20: stop 17's 19 and Lehmer's polynomial).
- zeta_values (6), zeta_zeros (649 heights), explicit_formula (4).
- riemann_surfaces (14).

## The pieces, in plain terms

Conformal maps. A map is conformal if it keeps angles. Riemann's theorem says every region of the plane
without holes (other than the whole plane) is the disc under such a map; for polygons the map is an
explicit integral. The unit disc goes onto a regular polygon whose corners lie at distance R from the
centre: 1.7666 for the triangle, 1.3110 for the square (half the lemniscate constant), 1.1129 for the
hexagon, 1.0248 for 12 sides, falling towards 1 as the polygon becomes a circle. Each arc of the circle
lands on a straight side to 16 digits. Multiplying the side of the image by stop 1's circumradius gives R
back for all ten.

Zeros of polynomials. Walk once round the unit circle and count how many times the value of the
polynomial circles 0: that is the number of zeros inside (2 for x^5 - x - 1, 3 for x^6 - x - 1). The
zeros of the derivative always lie inside the hull of the zeros. The Mahler measure multiplies the sizes
of the zeros outside the circle; it is 1 for the three cyclotomic polynomials and at least 1.371 for the
other 16. Lehmer's polynomial of degree 10 has the smallest measure known above 1: 1.1762808183.

The zeta function. One summation formula (Euler and Maclaurin's, as Gram used in 1903) computes zeta
anywhere in the plane. On the critical line a real function Z(t) changes sign at each zero: 29 sign
changes up to height 100, 649 up to 1,000. Independently, the argument principle counts all zeros in the
strip, on the line or off it: 29.0 and 648.9999999999999. So up to height 1,000 every zero is on the line
and none is double.

Zeros against primes. From Michael's table of primes (9,592 primes up to 100,000) the build sums
log p over prime powers, integrated once. The explicit formula says this equals x^2/2, minus one wave per
zero of zeta, minus small terms. At x = 100,000: from the primes 5,000,032,290.97; from the formula with
the 649 zeros 5,000,032,171.12; without the zeros 4,999,816,214.28. The zeros account for 216,077 of the
difference and leave 120.

Riemann surfaces. For an equation F(x, y) = 0 the roots y move as x moves, and when x goes round a
branch point they come back permuted. From the permutations: the genus (number of handles) of the surface,
and the group. y^2 = x^3 - x gives 1, y^2 = x^7 - 1 gives 3, x^5 + y^5 = 1 gives 6. For y^5 - y = x the
four branch points each swap two roots, and the swaps generate all 120 permutations: the group stop 17
found for x^5 - x - 1 from its factors modulo primes. For the Chebyshev polynomials T5 and T7 the groups
are the dihedral groups of order 10 and 14.

## Joins to earlier stops

- Stop 1: the ten polygons 2d-0001 to 2d-0010 and their circumradii.
- Stop 7's source: Michael's table of primes, read-only, 9,592 rows.
- Stop 17: the 19 polynomials and their Galois groups; the symmetric group of order 120 again.
- Stops 12 and 13: genus 3 of Klein's quartic. Stop 18: the genus of the Fermat curves (1, 3, 6).

## Not predicted, read from the data

- Klein's quartic, as three sheets over the x-line, has seven branch points that swap two sheets, one that
  cycles all three, and a swap at infinity; the group is all 6 permutations.
- Lehmer's polynomial has one zero inside the unit circle, eight on it and one outside, at 1.17628.
- When every zero is outside the circle the Mahler measure is the constant term: 2 for x^n - 2, 12 for
  x^4 + 8x + 12 and x^5 - 5x + 12.
- The closest pair of zeros below height 1,000 is 0.3104 apart (heights 750.656 and 750.966); the widest
  gap is between the first two (6.887).
- (zeta'/zeta)(-1) = 1.98505372441. The source check found it in closed form: 12 ln A - 1 with A the
  Glaisher-Kinkelin constant (11 digits agree).
- Leaving out the zeros makes the explicit formula 719, 743, 116 and 1,803 times worse at the four x.
- Six of the first eight zeros (the first, and the fourth to the eighth) were compared with the OEIS's
  30-digit values: they agree to 13 decimal places.

## Limits

1. Double precision throughout, no interval arithmetic: the count of zeros is numerical evidence, not a
   proof. Euler and Maclaurin's summation is slow at height; this stops at 1,000.
2. Conformal maps only onto regular polygons, where the integral is known in advance. No general polygons
   (the parameter problem), no other regions, no quasiconformal maps.
3. Riemann surfaces: genus and group of 14 curves. No periods, no uniformisation, no moduli.
4. Nothing on entire functions beyond polynomials and zeta (no value distribution), nothing on univalent
   functions or coefficient problems, no iteration (that belongs to dynamical systems, a later stop).
5. W2 (a) and W3 (a) failed as described above.

## Reproduce

    uv run python -m atlas.stop19.build   # about 5 seconds; needs data/coxeter, data/fields, the primes table
    uv run python -m atlas.stop19.judge
