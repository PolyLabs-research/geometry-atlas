# How many times a prime divides: report

2026-12-13. Predictions: docs/pascal/carries-predictions.md (commit 5386e40, before any code). No amendment.
Verdicts: data/pascal/carries_checks.json. Page: docs/pascal/pascal-cube.html (section 'How many times').

## Result

4 of 4 held. No check failed.

| | Check | Cases | Result |
|---|---|---|---|
| G1 | v_p(n!) generators; group of exactly p^v_p(n!) elements (a Sylow p-subgroup) | 80 | held |
| G2 | smallest orbit in layer k has exactly p^(carries) corners; all orbit sizes powers of p | 920 | held |
| G3 | number of smallest orbits not divisible by p; equals C(n,k)/p^c mod p | 920 | held |
| G4 | C(n,k)/p^c = (-1)^c prod n_i!/(k_i! r_i!) mod p | 1,085,406 | held |

What each check is worth. G1 builds every element of each group by closure (up to 262,144 permutations for the 20-cube and p = 2) and compares the count with Legendre's formula. G2 and G3 join every corner of every cube from dimension 1 to 20 to its images under every generator, for four primes (8,388,600 corners), and read off the orbits; nothing about binomials is used. G4 compares exact whole numbers for rows 0 to 600 and six primes. Controls: listing every group element and applying each to every corner gave the same smallest orbits for (p, n) = (2, 8), (3, 9), (2, 11), (5, 10); dropping the sign (-1)^c from G4 made it disagree 8,890 times on rows 0 to 119 for p = 3, 5, 7, so the judge can fail.

## The pieces, in plain terms

- Give every block of p coordinates its own turn, and every block of blocks its own turn, and so on. These turns make a group of p^v_p(n!) symmetries of the n-cube: the largest group of coordinate shuffles whose size is a power of p (G1).
- The group splits each layer into orbits of 1, p, p^2, ... corners. The smallest orbit has exactly p^c corners, c = the carries when k and n - k are added in base p (G2). That is Kummer's count, read off as a size.
- The layer's size is the sum of its orbit sizes. Dividing by p^c, the larger orbits still give multiples of p, so what is left over is the number of smallest orbits, which is never a multiple of p (G3). That number, mod p, is fixed by the digits (G4).
- Example: the 12-cube's middle layer has 924 corners, 2 divides it twice (2 carries). Its orbits: [[2, 3], [3, 4], [4, 3], [5, 4], [6, 5], [7, 3]] as [power of 2, how many]: smallest 4 corners, 3 such orbits, an odd number.

## Not predicted, read from the data

- Turning the blocks together (the earlier page's group) instead of independently gives a smaller smallest orbit than p^c in 37 of 920 layers (28 for p = 2, 9 for p = 3, none for 5 and 7 up to dimension 20). It is never larger. First case: the 6-cube's middle layer, 20 corners, 2 carries, but an orbit of 2. So whether needs only the joint turns; how many times needs every block free.

## Limits

1. G2 came from my own reasoning (a recursive argument on blocks). It held on all 920 layers; I have not looked up whether it is a named result.
2. Cubes to dimension 20 and four primes; G4 to row 600 and six primes.
3. G4's attribution (Anton, Stickelberger, Hensel) is from memory, not checked against a source here.
4. As before, this is about primes dividing counts of a symmetric shape, not about where primes fall.

## Reproduce

    uv run python scripts/carries_data.py   # about 15 seconds, one process
    uv run python scripts/pascal_page.py
