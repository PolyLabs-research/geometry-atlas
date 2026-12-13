# A prime looks at the permutohedron: predictions before any code

2026-12-13. Michael: "1 then 2"; this is part 2: the same questions for the shape whose corners are orderings.
Written and committed before scripts/orderings_data.py exists.

## The raw object

The permutohedron of n things has the n! orderings as corners (stop 1's shapes 2d-0004, 3d-0009, 4d-0019, 5d-0045 for
n = 3 to 6). Its layers by distance from one corner are the orderings with i inversions (pairs out of order); stop 50
stored them for n = 3 to 6. Their sizes M(n, i) are the Mahonian numbers, the coefficients of the q-factorial
[n]_q! = [1]_q [2]_q ... [n]_q with [j]_q = 1 + q + ... + q^(j-1).

Two framings, mine. (a) Both shapes are boxes: an ordering is a point (c_1, ..., c_n) with 0 <= c_j < j (its Lehmer code)
and its inversions are c_1 + ... + c_n; the cube is the box with every side 2 and its layers are Pascal's rows. (b) The cube's
divisibility came from symmetries fixing a corner (the Sylow subgroups of its coordinate shuffles, round 2). The
permutohedron has almost none.

Data to build: M(n, i) exactly for n up to 40; every ordering for n up to 9; the shares of entries divisible by primes.

## Checks, with the expected result

M1. The same numbers three ways. For n up to 9, counting inversions of every ordering gives M(n, i); for n = 3 to 6 these equal
stop 50's distance layers; for n up to 40 the box count (coefficients of the product of [j]_q) is what is stored.

M2. Little symmetry. Stop 50's automorphism counts give exactly 2 symmetries fixing a corner (48 / 24 for n = 4, 240 / 120
for n = 5). The non-trivial one is w -> w0 w w0 (reverse the positions and the values), which keeps the inversion count.

M3. Parity from that one symmetry. M(n, i) has the parity of the number of orderings with i inversions fixed by
w -> w0 w w0. Every ordering, n up to 9.

M4. Primes do not need room. Unlike the cube (p divides some C(n, k) only once n >= p), a prime divides a layer of
the permutohedron well before n reaches p. First row with a layer divisible by p (from memory of the Mahonian rows):
p = 2: n = 3; 3: n = 4; 5: n = 4; 7: n = 6; 11: n = 5; 13: n = 7, where 13^2 divides M(7, 5) = 169.

M5. No row of only multiples. Among n = 3 to 40, the only row whose inner entries are all divisible by p is n = 3 for
p = 2 (1, 2, 2, 1). (For odd p, M(n, 1) = n - 1 and M(n, 2) = (n - 2)(n + 1)/2 cannot both be multiples of p; for p = 2
less sure.) The cube had such rows at every power of p.

M6. The polynomial behind it (from memory: the cyclotomic factorisation). Over the whole numbers,
[n]_q! = product over d = 2..n of Phi_d(q)^floor(n/d). Mod p, Phi_(m p^a) = Phi_m^(phi(p^a)) for p not dividing m, so row n
mod p equals the coefficients of the product over m not divisible by p of Phi_m(q)^E_m, E_m = sum over a >= 0 of
phi(p^a) floor(n / (m p^a)) (terms with m p^a >= 2). n up to 40; p = 2, 3, 5, 7, 11, 13; both statements.

M7. Large primes behave as for random whole numbers (less sure). Over rows 10 to 40, for every prime p from 17 to 97, the
share of entries divisible by p lies between 1/(1.5 p) and 1.5/p. For the cube's rows 10 to 40 the share is exactly 0 for
every prime above 40.

Each holds only if every case named holds; a check on no cases fails.

## Not predicted

The first rows for primes above 13; how many entries per row escape p; the pictures.

## Amendment 1 (2026-12-13, after M1-M7 ran; written before any code for A1-A3). M7 FAILED and stays failed.

Seen: for 17 <= p <= 41 the share of entries divisible by p is 1.1 to 2.1 times 1/p, over the 1.5 allowed; above 43 it is
near 1/p. The excess is not only in rows n >= p (41 is enriched although every row checked is below 41). In row 37, the
entries divisible by 37 start at i = 3, 4, 6, 8, 9, 10, 11, 13 ..., skipping 0, 1, 2, 5, 7, 12: the pentagonal numbers.

Derivation (mine). [n]_q! = prod_{j<=n} (1 - q^j) / (1 - q)^n. Mod p, (1 - q)^p = 1 - q^p. So for n < p,
(1 - q)^(-n) = (1 - q)^(p-n) (1 - q)^(-p) = (1 - q)^(p-n) / (1 - q^p), and for n = p, [p]_q! = prod_{j<p} (1 - q^j) mod p.
Euler's product prod (1 - q^j) has coefficient 0 except at the pentagonal numbers k(3k - 1)/2 (k = 0, 1, -1, 2, -2, ...),
where it is (-1)^k (Euler's pentagonal number theorem, from memory). Rows near p are a few differences of this sparse
sequence, so many of their entries are multiples of p.

A1. Row p mod p is the product prod_{j=1..p-1} (1 - q^j) mod p, for every prime p <= 37 (rows to 40).
A2. For every prime p <= 97 and every n < p (n <= 40), and every i < p: M(n, i) is congruent mod p to the coefficient of q^i in
(1 - q)^(p-n) prod_{j=1..n} (1 - q^j).
A3. For every prime p <= 37 and i < p: p divides M(p, i) exactly when i is not a pentagonal number, and M(p, i) = (-1)^k mod p
when i = k(3k - 1)/2.
Each holds only if every case holds.
