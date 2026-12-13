# The remaining excess: predictions before any code

2026-12-13. Michael: "Go on both" (1: measure the excess left after Euler's explanation; 2: boxes between the cube and the
permutohedron). This file is 1. Written and committed before scripts/excess_data.py exists. Follows
docs/pascal/orderings-report.md (M7 failed; amendment A1-A3 held).

## Object

Mahonian rows M(n, i) for n up to 60 (orderings of n things by inversions), primes p up to 199, rows below p only (n < p),
grouped by the distance d = p - n. Each row is split into its ends (i <= n, or i >= n(n-1)/2 - n) and its middle (the rest).

Derivation (mine, extending A2). For n < p: mod p, [n]_q! = F(q) / (1 - q^p) with F = (1 - q)^(p-n) prod_{j<=n} (1 - q^j), so
M(n, i) = F_i + F_(i-p) + F_(i-2p) + ... (mod p). In the ends (i <= n < p) only F_i counts, and up to degree n the product is
Euler's, which is zero except at the pentagonal numbers; F_i is then zero as a whole number whenever no pentagonal number lies in
[i - d, i]. In the middle the product is not sparse.

## Checks, with the expected result

E1. The exact rule everywhere. For every n <= 60, every prime p with n < p <= 199 and every entry: M(n, i) = sum over m >= 0 of
F_(i - m p) (mod p).

E2. The middle is random. Pooled over primes 17 to 199 and rows 10 to 60 below them, in each distance bin
(d = 1-5, 6-10, 11-20, 21-40, 41-80, 81 and more), the share of middle entries divisible by p, times p, lies in [0.8, 1.25].

E3. The ends carry the excess, and it fades with distance (less sure about the cut-offs). Same pooling: the ends' share times p
is above 2 in the bins 1-5 and 6-10, and within [0.6, 1.5] in the bins 41-80 and 81 and more.

E4. Euler's zeros are most of it (less sure). In the bins 1-5 and 6-10, at least 70% of the ends' excess (entries divisible by
p, minus the count expected at 1/p) are entries where F_i is zero as a whole number.

Each holds only if every case holds.

## Not predicted, read

The full curve of share times p against distance; rows above p (n >= p); how far the earlier M7 excess is accounted for.

## Amendment 1 (2026-12-13, after E1-E4 ran; written before any code for X1-X2). E2 FAILED and stays failed.

Seen: at distances 1-5 the middle's share times p is 3.17 (allowed up to 1.25); the other bins held (0.94 to 1.07). E1, E3, E4
held. The rows 10-40 excess of M7 is about half in the ends and half in the middle (primes 29, 31, 37, 41).

Derivation (mine). Past degree n the product prod_{j<=n} (1 - q^j) equals Euler's product times sum over partitions into parts
larger than n; for degrees below 2(n + 1) that adds a partial sum of Euler's coefficients (always -1, 0 or 1). So its coefficients
stay small whole numbers well past degree n and grow only gradually, and the folded value G_i = sum_m F_(i - m p), computed in whole
numbers, is often exactly zero there too. Prediction: the excess near p fades gradually from the ends of a row toward its centre.

Bands: for i in the lower half of a row, band = floor(i / n); the upper half mirrors it (rows are palindromes).

X1 (less sure). Pooled over primes 17 to 199 and rows 10 to 60 at distance d = 1-5: share times p does not increase from band 0
through band 4, and is below 1.5 in every band from 8 on that has at least 1,000 entries.

X2 (less sure). In bands 0 to 3 at distance 1-5, at least 70% of the excess is entries where G_i, computed in whole numbers, is
exactly zero.
