# Where the extra shuffles go: predictions before any code

2026-12-13. Michael: "1 then 2" (1 = where a corner that skips a carry level pays instead; 2 = the same questions for the
shape whose corners are orderings). This file is part 1. Written and committed before scripts/trading_data.py exists.
Terms as in docs/pascal/forests-predictions.md: forest, node, shuffled, alike, mixed (some ones and some zeros below).

A corner "skips" carry height h if it is in a layer with a carry at height h and none of its nodes at height h is shuffled.

## Checks, with the expected result (my derivations)

T1. A carry needs a mixed block. In a layer with a carry at height h, every corner has at least one mixed node at height h.
(If every height-h node were all ones or all zeros, the ones below height h would sit in the trees shorter than h, and
k mod p^h plus (n - k) mod p^h would be at most n mod p^h: no carry.)

T2. Where the payment goes. Every corner that skips carry height h has a node at height h that is mixed and alike; inside each
such node the shuffled nodes at every lower height number a multiple of p, and at least p in all. (Its p branches are marked
the same way, and each is mixed, so each holds at least one shuffled node.)

T3. The lowest level cannot be skipped: no corner skips height 1. (A mixed node at height 1 has p single coordinates, some
ones and some zeros, so its branches differ.) Hence, for the cubes checked (n up to 20), no corner skips a level for p = 5 or
7 (their trees are at most 1 high), and skipping happens only for p = 2 and 3.

T4. The price (less sure). In every layer that has corners skipping a carry level, the fewest shuffles among them is
c + p - 1 (c = carries): one shuffle traded for p.

Scope: every corner of every n-cube, n from 1 to 20, p in {2, 3, 5, 7}. Each holds only if every case holds.

## Not predicted, reported as read

How far below the skipped level the extra shuffles sit; how the price is spread over the skipping corners.
