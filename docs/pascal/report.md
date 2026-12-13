# A prime looks at the cube: report

2026-12-13. Predictions: docs/pascal/predictions.md (commit affd5c4, before any code); amendment 1 (commit e0ed6bb, before P10's code).
Verdicts: data/pascal/checks.json. Page: docs/pascal/pascal-cube.html.

## Result

10 of 10 held (P1, P2, P3, P4, P5, P6, P7, P8, P9, P10). No check failed. One error of mine is recorded below (the wording that led to amendment 1).

| | Check | Cases | Result |
|---|---|---|---|
| P1 | Lucas: C(n,k) mod p = product of C(n_i,k_i) mod p | 1,085,406 | held |
| P2 | Kummer: power of p in C(n,k) = carries adding k and n-k in base p | 1,085,406 | held |
| P3 | entries of row n not divisible by p = product of (digit + 1) | 3,606 | held |
| P4 | every inner entry divisible iff n is a power of p; none divisible iff n = a p^m - 1 | 3,600 | held |
| P5 | rows below p^m hold (p(p+1)/2)^m entries not divisible by p | 24 | held |
| P6 | block rotation of order p: layers kept, orbits of exactly p or fixed, fixed count = C(q,k div p) C(r,k mod p) | 872 | held |
| P7 | no entry of rows below p divisible by p; inner entries of row p divisible exactly once | 6 | held |
| P8 | C(2n,n) square-free only for n = 1, 2, 4 (1 <= n <= 300) | 300 | held |
| P9 | largest power of p in rows 0..600 is floor(log_p 600), first in row p^e | 6 | held |
| P10 | tower of rotations: each level moves corners in orbits of exactly p; never-moved corners in layer k = product of C(n_i,k_i); p divides C(n,k) iff none is left (amendment 1) | 872 | held |

What each check is worth. P1 to P5, P7 and P9 compare the rules with exact whole numbers: Pascal's rule builds every entry of rows 0 to 600 (180,901 entries), and the power of each prime is found by repeated division, not by a formula. P6 and P10 do not use the entries at all: they enumerate every corner of every cube from dimension p to 20 (8,388,436 corners over the four primes), apply the rotation, and count. P8 tests every prime up to 2n against each middle entry. An independent spot check (20,000 random entries through math.comb) found no mismatch, and a control with the wrong base (base-3 carries against base-2 carries, rows 0 to 79) disagreed 2,477 times, so the judge can fail.

## The error I made

In the first build of the page I wrote that a prime divides a layer of the cube 'exactly when the rotation leaves none of its corners in place'. That is wrong for the single rotation of P6: in the 4-cube with p = 2, layer 2 has 6 corners, 1100 and 0011 stay in place, and 6 is even. P6 as registered was right (size and number left in place agree modulo p); my prose went further than the check. Amendment 1 states the exact rule (turn blocks, then blocks of blocks, and so on) and P10 tests it on every corner: it held in all 872 layers, with up to 4 levels of turning.

## The pieces, in plain terms

- The n-cube's corners are strings of n zeros and ones; layer k (k ones) has C(n, k) corners, row n of Pascal's triangle.
- Turn the coordinates in blocks of p. Every corner either stays put or goes round a group of exactly p. So a layer's size and the number of its corners left in place differ by a multiple of p (P6).
- The corners left in place form a smaller cube (one coordinate per block). Turn that one too, and so on. In the end the corners never moved number the product of C(digit of n, digit of k) in base p: Lucas's rule (P1, P10). The prime divides the layer exactly when none is left.
- How many times the prime divides is the number of carries when k and n - k are added in base p: Kummer's rule (P2).
- A prime needs room: below row p nothing is divisible by p, and in row p every inner entry is divisible exactly once (P7). Rows where every inner entry is divisible are exactly the powers of p; for 5 these are [5, 25, 125] (P4).

## Not predicted, read from the data

- Middle entries C(2n, n), n from 1 to 300: square-free only for n = [1, 2, 4]. Of the other 297, the smallest prime whose square divides is 2 in 291, 3 in 4, 5 in 1 and 7 in 1.
- p = 2: largest power 2^9, first in row 512; rows with no entry divisible: [1, 3, 7, 15, 31, 63, 127, 255, 511].
- p = 3: largest power 3^5, first in row 243; rows with no entry divisible: [1, 2, 5, 8, 17, 26, 53, 80, 161, 242, 485].
- p = 5: largest power 5^3, first in row 125; rows with no entry divisible: [1, 2, 3, 4, 9, 14, 19, 24, 49, 74, 99, 124] ....
- p = 7: largest power 7^3, first in row 343; rows with no entry divisible: [1, 2, 3, 4, 5, 6, 13, 20, 27, 34, 41, 48] ....
- p = 11: largest power 11^2, first in row 121; rows with no entry divisible: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 21, 32] ....
- p = 13: largest power 13^2, first in row 169; rows with no entry divisible: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12] ....
- Share of entries not divisible, rows 0 to 511: p = 2: 15.0%, p = 3: 18.2%, p = 5: 25.9%, p = 7: 24.9%, p = 11: 34.2%, p = 13: 37.9%.

## Source check (local Wikipedia copy, 2026-08)

- Lucas's theorem: 'first appeared in 1878 in papers by Edouard Lucas'; the page has a section 'Combinatorial proof using a group action' counting fixed points. Agrees with P1 and with the rotation reading, which is therefore the textbook's and not mine.
- Kummer's theorem: 'proved it in 1852'; the power 'is equal to the number of carries when m is added to n - m in base p'. Agrees.
- Central binomial coefficient: 'By the Erdos squarefree conjecture, proved in 1996, no central binomial coefficient with n > 4 is squarefree.' Agrees with P8. The provers' names (Granville and Ramare, in my prediction) were not found in the local copy: from memory.
- Pascal's triangle: the count of odd terms in row n is 2 to the number of 1s of n in binary; the odd entries approximate Sierpinski's triangle. Agrees with P3 for p = 2.

## Limits

1. Nothing here is new mathematics; the value is the check on real data and the picture.
2. Rows 0 to 600 and the primes 2, 3, 5, 7, 11, 13; cubes to dimension 20 for 2, 3, 5, 7.
3. The rotations explain whether p divides a layer. The number of times (Kummer) is checked by arithmetic only.
4. This is about primes dividing the counts of one symmetric shape, not about where primes fall on the number line.
5. The page computes its pictures in the browser (Pascal's rule modulo a power of p; exact whole numbers for one entry; every corner of cubes to dimension 12). Its counts were compared with the Python build for all 24 prime and row presets: no mismatch.

## Reproduce

    uv run python scripts/pascal_data.py    # about 2 seconds, one process
    uv run python scripts/pascal_page.py
