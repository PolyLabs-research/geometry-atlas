# A prime looks at the cube: predictions before any code

2026-12-13. Michael, after "what does this mean for the shape of numbers": "i do want to push this further".
Written and committed before scripts/pascal_data.py exists.

## The raw object

The n-cube's corners are the strings of n zeros and ones. Layer k is the corners with k ones; it has C(n, k) corners
(row n of Pascal's triangle). Stop 20's spectra give the same numbers as the multiplicities of the cube's vibrations
(checked for n = 3, 5, 8 on 2026-12-13). The question: which primes divide which layers, and what does the cube's
symmetry have to do with it?

Data to be built: exact C(n, k) for 0 <= k <= n <= 600 (whole numbers, no rounding); for each prime p in
{2, 3, 5, 7, 11, 13} the exact power of p dividing each (by repeated division); and, for p in {2, 3, 5, 7}, every corner
of the n-cube for n from p to 20 with its image under a rotation of order p (below). Single process.

## Checks, with the expected result (all from memory; classical; I expect all to hold)

P1. Lucas (1878, from memory). C(n, k) mod p equals the product of C(n_i, k_i) mod p over the base-p digits n_i of n and
k_i of k. For all six primes and every entry of rows 0 to 600.

P2. Kummer (1852, from memory). The power of p dividing C(n, k) is the number of carries when k and n - k are added in
base p. Same range, against the powers found by division.

P3. Row counts. The number of entries of row n not divisible by p is the product of (n_i + 1). Same range.

P4. Extreme rows. Every inner entry of row n (0 < k < n) is divisible by p exactly when n is a power of p; no entry of
row n is divisible by p exactly when n = a p^m - 1 with 1 <= a <= p. For n from 1 to 600.

P5. The gasket's count. Rows 0 to p^m - 1 hold exactly (p (p + 1) / 2)^m entries not divisible by p, for every p^m <= 600.

P6. The cube's own rotation. Write n = p q + r with r < p; cut the first p q coordinates into q blocks of p and rotate
every block one place (a symmetry of the cube of order p). Expected, by enumerating every corner:
(a) the rotation keeps every corner in its layer, and applying it p times returns every corner;
(b) every corner is either fixed or lies in an orbit of exactly p corners;
(c) layer k has exactly C(q, floor(k/p)) x C(r, k mod p) fixed corners (0 if k mod p > r);
(d) so C(n, k) minus that number is a multiple of p: one step of Lucas, seen as a symmetry.
For p = 2, 3, 5, 7 and n from p to 20.

P7. A prime needs room. No entry of rows 0 to p - 1 is divisible by p; in row p every inner entry is divisible by p
exactly once (not by p^2). For the six primes.

P8. Central entries. C(2n, n) is square-free (no prime squared divides it) only for n = 1, 2, 4, among 1 <= n <= 300
(Erdos's conjecture, proved by Granville and Ramare; from memory).

P9. The largest power. The largest power of p dividing any entry of rows 0 to 600 is p^e with e = floor(log_p 600)
(9, 5, 3, 3, 2, 2 for the six primes), and it first appears in row p^e.

Each holds only if it holds for every case named. A check on no cases fails.

## Not predicted

The page's pictures. Any reading of what this says about primes in general.
