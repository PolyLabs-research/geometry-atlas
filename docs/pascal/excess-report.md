# The remaining excess: report

2026-12-13. Predictions: docs/pascal/excess-predictions.md (commit cdec7a5, before any code); amendment 1 (commit 5fa57f9, after E2 failed, before X1-X2's code).
Verdicts: data/pascal/excess_checks.json. Page: docs/pascal/orderings.html, section 'The remaining excess, measured'.

## Result

5 of 6 held. E2 FAILED and is kept; the amendment's two checks held.

| | Check | Cases | Result |
|---|---|---|---|
| E1 | for n < p: M(n,i) = sum_m F_(i-mp) mod p, F = (1-q)^(p-n) prod_{j<=n}(1-q^j); zero beyond the row | 2,163 | held |
| E2 | middle of the rows: share x p in [0.8, 1.25] in every distance bin | 6 | **FAILED** |
| E3 | ends: share x p above 2 at distances 1-10; within [0.6, 1.5] at 41 and more (less sure) | 4 | held |
| E4 | at distances 1-10, at least 70% of the ends' excess is entries with F_i = 0 as a whole number (less sure) | 2 | held |
| X1 | amendment 1: at distance 1-5, share x p does not rise from band 0 to 4, below 1.5 from band 8 (less sure) | 1 | held |
| X2 | amendment 1: in bands 0-3 at distance 1-5, at least 70% of the excess has the folded G_i = 0 exactly (less sure) | 4 | held |

Scope: Mahonian rows to n = 60 (exact), primes to 199, rows below each prime; E2-E4 and the bands pool primes 17 to 199 and rows 10 to 60. E1 is exact on all 2,163 row-and-prime pairs, including that nothing is left past the row's last degree.

## Share of entries divisible by p, as a multiple of 1/p

| distance p - n | ends | middle |
|---|---|---|
| 1-5 | 11.60 | 3.17 |
| 6-10 | 2.17 | 1.07 |
| 11-20 | 1.09 | 0.98 |
| 21-40 | 0.96 | 0.97 |
| 41-80 | 0.88 | 1.00 |
| 81+ | 0.83 | 0.94 |

E2 failed only at distance 1-5 (middle 3.17); every other middle bin is between 0.94 and 1.07. At distances 1-10, entries whose F_i is zero as a whole number account for all of the ends' excess (ratios 1.07 and 1.49; above 1 means the other entries are slightly less often divisible than 1/p).

## Amendment 1: the fade from the ends inward (distance 1-5)

| band | entries | share x p | share of excess from whole-number zeros |
|---|---|---|---|
| 0 | 4,240 | 11.64 | 0.89 |
| 1 | 4,240 | 8.19 | 0.99 |
| 2 | 4,235 | 4.79 | 1.12 |
| 3 | 4,109 | 3.92 | 1.16 |
| 4 | 3,898 | 2.96 | 1.29 |
| 5 | 3,742 | 2.46 | 1.36 |
| 6 | 3,489 | 1.86 | 1.51 |
| 7 | 3,202 | 1.25 | 2.64 |
| 8 | 2,953 | 1.26 | 2.67 |
| 9 | 2,489 | 0.63 |  |
| 10 | 1,978 | 1.07 | 2.95 |
| 11 | 1,642 | 0.63 |  |
| 12 | 1,298 | 0.91 |  |
| 13 | 952 | 1.14 | 0.00 |
| 14 | 213 | 0.00 |  |

Band b holds the entries b n to (b + 1) n from the nearer end of the row. The excess falls band by band and reaches about 1 by band 7.

## The earlier failure (M7), accounted for

Rows 10 to 40, excess entries divisible by p over the 1/p expected, split by where the row lies: p = 29: within 5 below p 144, at or above p 106, further below -8 (total 242); p = 31: within 5 below p 139, at or above p 125, further below 6 (total 270); p = 37: within 5 below p 194, at or above p 138, further below -14 (total 317); p = 41: within 5 below p 222, at or above p 0, further below 33 (total 255). Rows further below p add almost nothing. Rows at or above p hold the rest; just above p their ends are enriched about 6 times and their middle about 1.5 times (read from data/pascal/excess_above.parquet); I have not studied them further.

## Limits

1. Rows to 60 and primes to 199.
2. The derivations (E1, the amendment) are mine; Euler's pentagonal theorem is from memory.
3. Rows at or above p are only described, not explained.

## Reproduce

    uv run python scripts/excess_data.py   # a few seconds
    uv run python scripts/orderings_page.py
