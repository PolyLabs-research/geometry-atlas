# Boxes between the cube and the permutohedron: predictions before any code

2026-12-13. Michael: "Go on both"; this file is 2. Written and committed before scripts/boxes_data.py exists.

## Object

A box with sides a_1, ..., a_m: corners are the points (c_1, ..., c_m) with 0 <= c_j < a_j, layer i is the corners with
c_1 + ... + c_m = i, and the layer sizes are the coefficients of [a_1]_q ... [a_m]_q. The cube is the box with every side 2; the
permutohedron of n things is the box with sides 1, 2, ..., n.

Symmetry. Permuting coordinates whose sides are equal keeps the corner 0 and every layer. For a prime p, take the Sylow
p-subgroup of that group (for each side length, the independent chunk turns of round 2 on its coordinates). Its smallest orbit in
layer i has p^c_i corners: the divisibility symmetry forces. The layer size L_i is divisible by p^v_i; the "extra" is v_i - c_i.

Boxes: every multiset of sides from 2 to 7 with at most 6 sides and at most 2^16 corners; orbits by joining each corner to its
images under every turn (round 2's method), for p = 2, 3, 5, 7. And a path from the 9-cube to the permutohedron of 10 things:
step t replaces one side 2 by the side t + 2 (t = 0 to 8; step 8 has sides 2, 3, ..., 10).

## Checks, with the expected result

B1. Symmetry is a lower bound: c_i <= v_i in every layer of every box, every p. (Each orbit has p^c_i corners or a multiple.)

B2. A formula for the forced part (my derivation). For the coordinates of one side length a (m of them) and their own layer j,
the forced exponent is f_a(j) = min over counts (k_0, ..., k_(a-1)) with sum k_t = m and sum t k_t = j of the carries when the
k_t are added in base p, which is (sum of digit sums of the k_t - digit sum of m)/(p - 1) (Kummer for multinomials, from memory).
The box's c_i is the least sum of f_a(j_a) over ways to split i among the side lengths. Equal to the enumerated c_i in every case.

B3. Where the line runs. In the set of boxes, the extra is zero in every layer for every p in {2, 3, 5, 7} exactly for the boxes
whose sides are all 2 (cubes) or that have a single side. Every other box, including those whose sides are all 3, has some layer
with extra divisibility for some p <= 7 (e.g. sides 3, 3, 3, p = 2, layer 2: 6 corners, the smallest orbit has 1).

B4. Along the path (less sure). The share of all divisibility that symmetry forces, sum of c_i over sum of v_i (all layers,
p = 2, 3, 5, 7 pooled), does not increase from step to step, starting at 1 (the 9-cube) and ending at 0 (the permutohedron).

Each holds only if every case holds.

## Not predicted, read

Which primes and layers carry the extra; how the extra grows along the path.
