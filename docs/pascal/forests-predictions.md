# Carries are levels: the cube as each prime sees it. Predictions before any code

2026-12-13. Michael, quoting my reading ("Each carry is a level of blocks at which a layer can't avoid being shuffled.
The base-p digits describe the cube's block structure for that prime"): "Let's go deep on that".
Written and committed before scripts/forests_data.py exists. Follows docs/pascal/carries-report.md (4 of 4 held).

## Making the sentence exact

Forest. For a prime p, write n = sum n_i p^i in base p. The group of independent chunk turns (round 2) cuts the n
coordinates into n_i trees of height i (laid out tallest first, as in round 2): a tree of height i has p^i leaves
(coordinates), and each internal node at height h has p branches of p^(h-1) leaves each. The turn at a node rotates its
branches. Every internal node is one generator.

Shuffled node. A corner marks k leaves (its ones). An internal node is shuffled if its p branches are marked differently
(not alike up to the turns inside them), and alike (not shuffled) otherwise. Mixed node: some leaves under it are ones and
some zeros. Whole subtree: a node whose leaves are all ones (or all zeros); maximal if its parent is not.

## Checks, with the expected result

F1. Block structure. For n up to 600 and p in {2, 3, 5, 7, 11, 13}: the forest has sum n_i (p^i - 1)/(p - 1) internal
nodes, equal to v_p(n!) = (n - digit sum)/(p - 1) (Legendre, from memory). For n up to 20 and p in {2, 3, 5, 7}: the
group's orbits on the n coordinates are the trees: n_i of size p^i.

F2. A corner's orbit has exactly p^(number of shuffled nodes) corners, for every corner of every n-cube, n up to 20,
p in {2, 3, 5, 7} (shuffled nodes counted from canonical forms of the subtrees; orbits from round 2's joining of every
corner to its images). And the number of orbits equals the number of distinct markings up to the turns.

F3. The sentence, literal. Every corner in a smallest orbit of layer k is shuffled exactly once at height j + 1 for each
carry out of digit position j (adding k and n - k in base p), and nowhere else.

F4. The stronger reading is false: not every corner of a layer is shuffled at every carry level. Example: p = 2, the
4-cube, k = 2 (one carry, out of position 1, so height 2), the corner with ones at the first and third coordinates
(binary 0101 read from the first coordinate): its root is alike (each half holds one 1) and it is shuffled twice at
height 1 instead, an orbit of 4 rather than 2. Holds if this corner behaves as stated.

F5. The merge picture (my derivation). A corner is cheapest (in a smallest orbit of its layer) if and only if its ones
are the leaves of maximal whole subtrees with exactly k_i of height i (the digits of k) and its zeros likewise with the
digits of n - k. For such a corner the shuffled nodes are exactly its mixed nodes: the merge nodes, one per carry.
Every corner, both directions, n up to 20, p in {2, 3, 5, 7}.

F6. The stabilizer of a cheapest corner (one per layer, built from the digits) has exactly p^(v_p(k!) + v_p((n-k)!))
elements, and its orbits on the corner's ones have sizes p^i, k_i of each, and on its zeros the digits of n - k:
the ones carry k's forest and the zeros carry (n - k)'s. Group elements listed in full (up to 262,144).

F7. A formula for the whole layer (my derivation, Polya-style counting). With T_0 = 1 + x and
T_h(x, y) = T_(h-1)(x^p, y^p) + y (T_(h-1)(x, y)^p - T_(h-1)(x^p, y^p)) / p,
the coefficient of x^k y^a in the product over trees of T_i^(n_i) is the number of orbits of p^a corners in layer k.
Every layer, n up to 20, p in {2, 3, 5, 7}, against the enumerated orbits. Also T_h(x, p) = (1 + x)^(p^h).

F8. The formula beyond enumeration. For n up to 64 and p in {2, 3, 5, 7, 11, 13}: the lowest power of y at x^k is the
number of carries, and its coefficient is congruent to C(n, k) / p^carries mod p (round 2's G3 and G4).

F9. Every prime at once. For n up to 20 and every k, the product over all primes p <= n of the smallest orbit of that
prime's group on layer k equals C(n, k): the layer's size, factored, is how much each prime is forced to shuffle it.
Primes 2 to 19, orbits enumerated.

Each holds only if every case named holds; a check on no cases fails.

## Not predicted

The share of corners shuffled at every carry level; how many cheapest corners each layer has; the pictures.
