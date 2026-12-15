# Type D, stage 21: the swap twist is the exchange of the two tableaux. Report

2026-12-15. Michael: "go on 1 2 3" (item 2). Predictions: docs/symmetry/typeD-21-predictions.md (commit d15dd75, registered together
with stage 20, before any n ≥ 8 run).

**Records:**
- scripts/typeD_stage21.py, with data/symmetry/typeD21.json, typeD21_run.log (n = 8 to 10) and typeD21_n11_run.log (n = 11);
- the look: scripts/typeD_stage21_look.py, with data/symmetry/typeD21_look.json and typeD21_look_run.log (n ≤ 7).

The run was split to leave room for stage 20's n = 11 table under the machine's heat limit. n = 8 to 10 ran first, with arguments
8 11, and was stopped after n = 10. n = 11 then ran by itself with arguments 11 11. The script writes one section per n, so nothing
was recomputed or lost.

## Result: both held

| | Check | Prediction | Result |
|---|---|---|---|
| W1 | L(T*) = ν − L(T) for every copy, 8 ≤ n ≤ 11 | every copy | **held**: 15,953,308 of 15,953,308 |
| W2 | deg(T*) = deg(T) + 2\|L(T)\| − n, same range | every copy | **held**: 15,953,308 of 15,953,308 |

By n:

| n | copies | W1 | W2 | N_j(T*) = ν_j − N_j(T) (read) |
|---|---|---|---|---|
| 8 | 78,911 | 78,911 | 78,911 | 78,911 |
| 9 | 416,224 | 416,224 | 416,224 | 416,224 |
| 10 | 2,308,965 | 2,308,965 | 2,308,965 | 2,308,965 |
| 11 | 13,149,208 | 13,149,208 | 13,149,208 | 13,149,208 |

The look (n ≤ 7) gave 19,286 of 19,286 for both, so the exchange holds for every copy with n ≤ 11: 15,972,594 in all.

## Reads (not predicted)

- **The block counts complement.** N_j(T*) = ν_j − N_j(T) held for every copy and every head.
- **The level sizes.** Under W2, charge(w(T′)w(T″)) − charge(w(T″)w(T′)) + |α| is |L(T)|. Its distribution is symmetric about n/2
  at every n:

  | n | \|L\| ranges over | mean \|L\| | share with \|L\| = 0 | share with \|L\| = n |
  |---|---|---|---|---|
  | 8 | 0 to 8 | 4.000 | 0.343 | 0.343 |
  | 9 | 0 to 9 | 4.500 | 0.339 | 0.339 |
  | 10 | 0 to 10 | 5.000 | 0.336 | 0.336 |
  | 11 | 0 to 11 | 5.500 | 0.333 | 0.333 |

  About a third of all copies survive only the bottom, and another third survive every orbit.

## What it means

**The duality is the exchange.** Take a copy T = (T′; T″) of χ^{(α;β)}. Exchanging the tableaux gives T* = (T″; T′), a copy of
χ^{(β;α)}, at level ν − L(T) and in degree deg T + 2|L(T)| − n.
- With stage 19's rule, exchanging is therefore a bijection between the copies of level ξ and those of level ν − ξ.
- It shifts degree by exactly the amount stage 14's twist (E4; the third note, Section 7(c)) requires. So the twist is this
  bijection, copy by copy.
- Stage 13's involution on labels, for two rows, is its shadow there.

**The block counts complement too.** For the first block this is automatic: the 1s outside T* are the 1s inside T. For later blocks it
is a statement about the reflections: the block-j letters they carry into the outside part of w(T′)w(T″) are complementary to those
they carry into the outside part of w(T″)w(T′).

**The size of the level is a cyclage statistic.** W2 rewrites as

|L(T)| = |α| + charge(w(T′)w(T″)) − charge(w(T″)w(T′)).

The number of boxes in the D-type columns that a copy survives is the change in charge when its outside word is moved behind its
sign word.
- Lascoux and Schützenberger's cyclage moves one letter from the front of a word to the back. For each letter other than 1 it changes
  charge by exactly one.
- So the letters 1 of T′ account for the whole difference between |L(T)| and the number of 1s outside.

**What W1 needs.** W1 is not a formal consequence of the complement read.
- With the complement, W1 becomes an identity between two partitions: the join of the single-part orbits ξ^{(j, N_j)}, and the
  complement of the join of the ξ^{(j, ν_j − N_j)}.
- That identity fails for some vectors of block counts. For ν = (2,1), (N_1, N_2) = (0, 1) breaks it.
- Such vectors never occur, since a copy with no 1 outside cannot reach N_2 = 1. So W1 also records constraints among the block counts
  of actual copies.

## Status

Computed for every copy with n ≤ 11, 15,972,594 copies in all. Not proved. A proof would most likely come from a direct description
of the level that is visibly symmetric under the exchange.
