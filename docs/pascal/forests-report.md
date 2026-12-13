# Carries are levels: report

2026-12-13. Predictions: docs/pascal/forests-predictions.md (commit b144f94, before any code). No amendment.
Verdicts: data/pascal/forests_checks.json. Page: docs/pascal/forests.html.

## Result

9 of 9 held. No check failed.

| | Check | Cases | Result |
|---|---|---|---|
| F1 | internal nodes = v_p(n!); the group's orbits on coordinates are the trees (n_i of size p^i) | 3,686 | held |
| F2 | orbit size = p^(shuffled nodes) for every corner; orbits = markings up to the turns | 80 | held |
| F3 | cheapest corners: shuffled exactly once at height j+1 per carry out of position j, nowhere else | 920 | held |
| F4 | the stronger reading is false: 4-cube, k = 2, corner 1010 is alike at the carry level and shuffled twice below | 1 | held |
| F5 | cheapest iff ones = whole subtrees with k's digits and zeros = whole subtrees with (n-k)'s digits; shuffled = mixed nodes | 920 | held |
| F6 | stabilizer of a cheapest corner: p^(v_p(k!)+v_p((n-k)!)) elements; orbits on ones = k's digits, on zeros = (n-k)'s | 920 | held |
| F7 | generating function gives the exact orbit counts by size in every layer; T_h(x,p) = (1+x)^(p^h) | 990 | held |
| F8 | formula, n <= 64, six primes: lowest power of y = carries, coefficient = C(n,k)/p^c mod p, nonzero | 12,864 | held |
| F9 | product over primes p <= n of the smallest orbit on layer k = C(n,k) | 230 | held |

What each check is worth. F2, F3 and F5 look at every corner of every n-cube for n from 1 to 20 and p = 2, 3, 5, 7 (8,388,600 corners): shuffled nodes come from canonical forms of the subtrees (a node's code is the least rotation of its branches' codes), orbits from round 2's joining of every corner to its images under every turn. The two routes share no code. F6 lists every element of each group (up to 262,144) and keeps those fixing the corner. F7 compares a generating function computed with exact integers against the enumerated orbits in every layer, and F8 runs it to n = 64 for six primes. F9 multiplies enumerated orbit sizes over all primes to 19.

Controls (run after the checks): counting branches as different without allowing the turns inside them disagrees with the orbit sizes on 88 of 256 corners of the 8-cube (p = 2), 48 of 512 (p = 3, n = 9) and 1,744 of 4,096 (p = 2, n = 12); the formula without its factor y collapses the 8-cube's middle layer to one size; leaving the prime 3 out of F9's product breaks it in 39 layers (n from 3 to 12). So each kind of check can fail. The page recomputes in the browser and agrees with this build: the formula in all 872 layers compared, the cheapest corner in all 920 layers, and the listed orbit of 400 random corners.

## The exact statement

For a prime p, the n coordinates form a forest: n_i trees of height i, from n's base-p digits (F1). A corner's orbit under the independent turns has p^a corners, a = the number of shuffled nodes (nodes whose p branches are marked differently) (F2). In layer k:
- the least possible a is the number of carries c when k and n - k are added in base p (round 2);
- the corners that reach it are exactly those whose ones fill whole subtrees with the digits of k and whose zeros fill whole subtrees with the digits of n - k (F5). Their shuffled nodes are the mixed nodes, one at height j + 1 for each carry out of digit j (F3): the merges that join p subtrees of height j into a block that is neither all ones nor all zeros;
- the turns that fix such a corner are those of k's forest and (n - k)'s forest: p^(v_p(k!) + v_p((n-k)!)) of them (F6).
So the sentence 'each carry is a level of blocks at which a layer can't avoid being shuffled' holds for the layer's cheapest corners, exactly and once per carry. It does not hold for every corner (F4): a corner can be alike at a carry level and pay with more shuffles elsewhere.

## Not predicted, read from the data

- Corners alike at some carry level occur in 146 of the 372 layers that have a carry: 201,164 of 4,415,802 corners (4.6%). The first are in the 4-cube (p = 2, k = 2) and the 5-cube (k = 2, 3).
- Cheapest corners are rare: 25,856 of 8,388,600 corners over the four primes. The 20-cube's middle layer (p = 2, 2 carries) has 184,756 corners and only 4 cheapest ones, all in one orbit.
- The 12-cube's layer 5, C(12, 5) = 792 = 2^3 x 3^2 x 11: p = 2: 3 carries at heights [1, 2, 3], 24 cheapest corners in 3 orbits; p = 3: 2 carries at heights [1, 2], 36 cheapest corners in 4 orbits; p = 5: 0 carries at heights none, 2 cheapest corners in 2 orbits; p = 7: 0 carries at heights none, 1 cheapest corners in 1 orbit.

## Limits

1. F5, F7 and the reading of dodging corners are my derivations, tested on every corner to dimension 20 (and F7 to 64); I have not looked up where they sit in the literature.
2. The forests are laid out tallest first from the first coordinate for every prime. Counts do not depend on this; the pictures, and which corners are cheapest for several primes at once, do.
3. Legendre's formula, Ostrowski's theorem and the p-adic reading on the page are from memory.
4. As in rounds 1 and 2: primes dividing the counts of one symmetric shape, not where the primes fall.

## Reproduce

    uv run python scripts/forests_data.py   # about 30 seconds, one process
    uv run python scripts/forests_page.py
