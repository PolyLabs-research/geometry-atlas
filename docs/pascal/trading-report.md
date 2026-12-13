# Where the extra shuffles go: report

2026-12-13. Predictions: docs/pascal/trading-predictions.md (commit 6a1513d, before any code). No amendment.
Verdicts: data/pascal/trading_checks.json. Page: docs/pascal/forests.html, section 'Where the extra shuffles go'.

## Result

4 of 4 held, including T4, which I had marked less sure. No check failed.

| | Check | Cases | Result |
|---|---|---|---|
| T1 | in a layer with a carry at height h, every corner has a mixed node at height h | 553 | held |
| T2 | a corner skipping carry height h has a mixed alike node there; inside it, shuffles per lower height are multiples of p, at least p | 219 | held |
| T3 | height 1 is never skipped; so no skipping for p = 5, 7 in cubes to n = 20 | 258 | held |
| T4 | fewest shuffles among skipping corners = carries + p - 1 (less sure) | 146 | held |

Cases are layer-and-carry-height pairs (T1, T2, T3) and layers with skipping corners (T4), over every corner of every n-cube for n from 1 to 20 and p = 2, 3, 5, 7. Controls: at heights without a carry, corners with no mixed node there exist in all 30 layer-height pairs tested (so T1 is about carries, not about every height); a price of c + 1 instead of c + p - 1 would be wrong in all 51 layers with skipping corners for p = 3.

## In plain terms

- Every carry needs a block at its height that holds both ones and zeros (T1).
- A corner can make that block's p branches look alike. Each branch is then mixed itself, so the corner is shuffled inside every branch: the one shuffle at the carry is replaced by shuffles lower down, a multiple of p at each level, at least p in all (T2).
- The bottom level (blocks of p single coordinates) can never be skipped (T3). In the cubes checked, 5 and 7 have only that level, and no corner skips for them: skipping corners by prime {'2': 184964, '3': 16200, '5': 0, '7': 0}.
- The cheapest way to skip costs exactly p - 1 extra shuffles, in every layer where skipping happens (T4).

## Not predicted, read from the data

- Skipped heights (prime, height: corners): (2, 2): 7,764, (2, 3): 40,532, (2, 4): 153,644, (3, 2): 16,200.
- Where the replacement shuffles sit, as levels below the skipped one (prime, levels below: shuffles): (2, 1): 417,704, (2, 2): 587,072, (2, 3): 723,456, (3, 1): 79,218. For p = 2 the payment lands one, two or three levels down, more often deeper.
- Extra shuffles over the carries among skipping corners (prime, extra: corners): (2, 1): 1,268, (2, 2): 2,544, (2, 3): 5,472, (2, 4): 7,744, (2, 5): 10,496, (2, 6): 22,784, (2, 7): 41,472, (2, 8): 24,576, (2, 9): 44,032, (2, 10): 16,384, (2, 11): 8,192, (3, 2): 4,212, (3, 3): 1,782, (3, 5): 10,206. For p = 3 the extra is 2, 3 or 5, never 1 or 4.

## Limits

1. T1 to T4 are my derivations, checked on every corner to dimension 20; not looked up.
2. For p = 5 and 7 the range only tests the bottom level; skipping at higher levels for them needs cubes of 25 or 49 dimensions, out of reach of full enumeration here.

## Reproduce

    uv run python scripts/trading_data.py   # about 10 seconds, one process
    uv run python scripts/forests_page.py
