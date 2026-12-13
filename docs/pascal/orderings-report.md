# A prime looks at the permutohedron: report

2026-12-13. Predictions: docs/pascal/orderings-predictions.md (commit bd9e629, before any code); amendment 1 (commit 1bdb7bd, after M7 failed, before A1-A3's code).
Verdicts: data/pascal/orderings_checks.json. Page: docs/pascal/orderings.html.

## Result

9 of 10 held. M7 FAILED and is kept. Amendment 1's three checks held.

| | Check | Cases | Result |
|---|---|---|---|
| M1 | Mahonian numbers = inversions of every ordering (n <= 9) = stop 50's layers (n = 3-6) = the box count | 13 | held |
| M2 | 2 symmetries fix a corner (stop 50: 48/24, 240/120); w -> w0 w w0 keeps the inversion count | 11 | held |
| M3 | M(n,i) has the parity of the orderings with i inversions fixed by w -> w0 w w0 (n <= 9) | 129 | held |
| M4 | first rows divisible by 2, 3, 5, 7, 11, 13: n = 3, 4, 4, 6, 5, 7; 13^2 divides M(7,5) = 169 | 7 | held |
| M5 | only n = 3 (p = 2) has every inner entry divisible by p (n = 3-40, primes to 97) | 950 | held |
| M6 | [n]_q! = prod Phi_d^floor(n/d); mod p = prod over p-free m of Phi_m^E_m (n <= 40, six primes) | 280 | held |
| M7 | rows 10-40: share divisible by p within 1/(1.5p) .. 1.5/p for 17 <= p <= 97 (less sure); cube 0 for p > 40 | 19 | **FAILED** |
| A1 | amendment 1: row p mod p = prod_{j<p} (1 - q^j) mod p (p <= 37) | 12 | held |
| A2 | amendment 1: for n < p and i < p, M(n,i) = coefficient of (1-q)^(p-n) prod_{j<=n} (1-q^j) mod p (p <= 97) | 31,557 | held |
| A3 | amendment 1: p divides M(p,i), i < p, exactly when i is not pentagonal; else M(p,i) = (-1)^k mod p | 197 | held |

What each check is worth. M1 counts the inversions of every ordering for n up to 9 (409,113 orderings in all) and compares with stop 50's breadth-first layers. M3 uses the same orderings. M4 to M7 and A1 to A3 use exact whole numbers for rows 0 to 40 (n! up to about 8 x 10^47). M6 and A1 to A3 compare polynomial identities coefficient by coefficient, over the whole numbers and mod p. Controls: putting square numbers where A3 has pentagonal numbers gives 71 disagreements; leaving out the factor (1 - q)^(p - n) in A2 gives 296 disagreements in 476 places (rows within 4 below p, five primes). So these checks can fail.

## M7, the failure

I predicted that for every prime from 17 to 97 the share of entries in rows 10 to 40 divisible by p would lie within a factor 1.5 of 1/p, as for random whole numbers. It did not for 29, 31, 37 and 41 (shares 29: 1.66/p, 31: 1.79/p, 37: 2.11/p, 41: 1.99/p). Above 43 the shares sit near 1/p (47: 0.97, 53: 1.03, 59: 0.88, 61: 0.91, 67: 1.07, 71: 0.93, 73: 1.09, 79: 0.88, 83: 0.68, 89: 0.91, 97: 0.90, as multiples of 1/p). The cube part held: no cube layer in these rows is divisible by a prime above 40.

## Amendment 1: Euler's pentagonal numbers

Row 37's entries divisible by 37 skip exactly 0, 1, 2, 5, 7, 12, ...: the pentagonal numbers. Mod p, (1 - q)^p = 1 - q^p, so the counting polynomial prod (1 - q^j) / (1 - q)^n becomes, for n = p, Euler's product (1 - q)(1 - q^2)...(1 - q^(p-1)), and for n below p that product times (1 - q)^(p - n). Euler's product has almost all coefficients zero (non-zero only at the pentagonal numbers). A1 to A3 held on every case: rows near a prime are a few differences of a sparse sequence, so many entries are multiples of that prime. This explains the excess for primes comparable to n; I have not measured how much of the excess far below p it accounts for.

## The pieces, in plain terms

- The permutohedron's layers (orderings by inversions) are the same numbers three ways (M1); as a box, its sides are 1, 2, ..., n, where the cube's are all 2.
- Only 2 of its symmetries fix a corner (M2), against the cube's n! coordinate shuffles. The one non-trivial symmetry (reverse positions and values) explains exactly the parity of every layer (M3), and nothing about odd primes.
- Primes do not need room (M4): 5 first divides a layer in row 4 (cube: row 5), 7 first divides a layer in row 6 (cube: row 7), 11 first divides a layer in row 5 (cube: row 11), 13 first divides a layer in row 7 (cube: row 13); M(7, 5) = 169 = 13^2. Every prime to 97 divides some layer by row 12.
- No row is all multiples of a prime except n = 3 for p = 2 (M5); the cube has such rows at every power of p.
- The layers mod p are governed by cyclotomic factors (M6), not by a group of order p.

## Limits

1. Rows to 40; orderings enumerated to n = 9.
2. The symmetry count is stop 50's, for n = 4 and 5 only.
3. The cyclotomic identities and Euler's pentagonal theorem are from memory; confirmed on this range, not proved here.
4. 'Like random numbers' compares shares only.

## Reproduce

    uv run python scripts/orderings_data.py   # a few seconds, one process
    uv run python scripts/orderings_page.py
