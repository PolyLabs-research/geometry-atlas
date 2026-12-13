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
