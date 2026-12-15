# Type D, stage 18: where the frontier's routes die. Report

2026-12-15. Michael: "agree, continue". Predictions: docs/symmetry/typeD-18-predictions.md. The commits are 8994275, then A1 (22465f9)
and A2, both recorded before any run.

**Records:** scripts/typeD_stage18.py, data/symmetry/typeD18.json and typeD18_run.log. The domain is n ≤ 7 and |Y| ≤ 840, without
(1⁶). Everything is computed from the closures, without Kato's theorem.

## Result: the model held; block-by-block accounting failed

| | Check | Prediction | Result |
|---|---|---|---|
| K1 | the general fixed-degree model equals the closures: every ν, orbit, k and e | every case | **held**: 7,163 of 7,163 |
| K2 | [H^ξ : χ] = min(m, R_real): blocks die one at a time and survivors add up | every case | **failed**: 23,072 of 23,605 (97.7%) |

**What K1 establishes.** For every shape tested, the piece of H^ξ with sign set S and y-degree e is x^S Θ_O(M_ξ). Here M_ξ is the span,
over all placements of the columns, of products of each column's local polynomials. These come from the harmonics of a single column
of B or D type, untwisted by Θ. This is stage 16's model, now for every ν.

## Reads (not registered)

**Two kinds of loss.** On the 16 frontier shapes of the domain there are 783 failures of stage 17's min(m, R).
- 250 are explained block by block: a block realises fewer copies than its routes allow (R_real < R).
- The remaining 533 are overlaps. Two or more blocks realise the same copy, so the true count is below min(m, R_real).
- R_real is never exceeded, as it must not be.

**The smallest overlaps.**
- **ν = (2,2,1), orbit ((1,1,1);(1,1))**: a D-type triple and a B-type pair. χ^{((2,1);(1,1))} in degree 8 is realised by two blocks:
  - the pair of type ((1);(1)) with the triple of type ((1,1);(1));
  - the pair of type (∅;(1,1)) with the triple of type ((2,1);∅).

  The two blocks differ by exchanging coordinates between the columns: one sign coordinate moves from the triple to the pair, and one
  outside coordinate moves the other way. Together they give one copy, where m = 2. χ^{((2);(2,1))} in degree 7 behaves the same way.
- **ν = (2,1,1,1), top orbit**: a D-type column of 4 and one free coordinate. χ^{((2,1,1);(1))} in degree 9 is reached through two
  types of the column:
  - (1,1,1), plus the free coordinate in row 1;
  - (2,1), plus the free coordinate in row 3.

  There is one copy, where m = 2.

## What it means

**The losses are relations among placed products.** Products of the columns' local polynomials, placed in all ways, satisfy linear
relations across columns. These are of the same kind as the Garnir relations that cut an induced module down to a Specht module. For
example, products of column Vandermondes placed in all ways span only one Specht module, not the whole induced module.
- **The route count** is the count before these relations.
- **For two rows and (a, 1, 1)** the relations removed only copies the bottom could not hold anyway. That is why min(m, R) was exact
  there.
- **At the frontier** they remove copies the bottom does hold, both inside one block and across blocks.

**What an exact count would need.** It would have to straighten these relations: the derivative closure of a Specht-type module,
column by column. That is essentially what Kato's exotic Kostka polynomials compute through the Lusztig–Shoji algorithm. A simple
closed count like stage 16's is therefore unlikely beyond families where the relations stay harmless.

**What survives.**
- The general fixed-degree model (K1).
- The route count as an upper bound (stage 17, G2).
- The lattice law itself, which held computationally in all 81 shapes of stage 6. The law does not need exact multiplicities: by
  stage 14 it is equivalent to the single inequality Σ_ξ dim G_ξ ≤ |X|.

**Next.** Aim at the law directly rather than at exact counts. The best candidate is an adapted spanning set in the fixed-degree
model, a standard-monomial-type basis whose members each lie in exactly the modules below their level. The alternative is to write
out the Garnir relations of the two smallest overlaps and look for a straightening rule.
