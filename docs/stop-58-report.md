# Stop 58 report: general algebraic systems

2026-12-12. Predictions: docs/stop-58-predictions.md (commit b5a83a0, before any code). No amendment.
Verdicts: data/algebras/judge.json. Sources: docs/sources.md rows 1139 to 1146.

## Result

6 of 6 held, on the first build. One slip (imprecision 48): a smoke test of the coset enumerator showed A2's order, 6,
one of the 25 predicted orders, before the build.

| | Prediction | Result |
|---|---|---|
| G1 | Todd-Coxeter from Coxeter presentations: 25 orders of stop 1's groups (chain of indices), 19 also by the trivial subgroup | held (25) |
| G2 | Latin squares: reduced 1, 1, 1, 4, 56, 9408; all 1, 2, 12, 576, 161280, 812851200 | held (6) |
| G3 | Labelled semigroups 1, 8, 113, 3492 | held (4) |
| G4 | Free distributive lattices 1, 4, 18, 166 = stop 50's Dedekind numbers less 2 | held (4) |
| G5 | Elements by length = product over stop 1's degrees (Poincare polynomials), 19 groups | held (19) |
| G6 | Steiner quasigroups on 7 and 9 points: 30 and 840 = stop 5's; all Latin | held (2) |

What each check is worth. G1 rebuilds every finite Coxeter group of rank 2 to 6 from its presentation alone, up to E6's
51,840 elements (indices 2, 3, 4, 5, 6, 72 along the chain), and for the 19 groups up to 2,000 elements also enumerates
all elements directly (at most 4% more cosets defined than the order). G5 is then read from those tables and matches the
products over stop 1's degrees term by term. G2, G3 and G6 count by exhaustive search; G4 closes truth tables under and and or.

## What was built (data/algebras/)

- todd_coxeter (25), latin_squares (6), semigroups (4), free_distributive (5), steiner_quasigroups (2); build_log.json.

## The pieces, in plain terms

- Todd-Coxeter: given only the rules "each mirror squared is nothing" and "two mirrors at angle pi/m turn in m steps",
  the algorithm lists the cosets and so finds the size of the group: the same 25 orders as stop 1's mirror constructions.
- Counting how many elements of each length a reflection group has gives a polynomial that factors by the group's
  degrees, the numbers stop 1 computed another way.
- Latin squares are the multiplication tables of quasigroups; there are 812,851,200 of size 6.
- 3,492 ways to make an associative product on four labelled things.
- The free distributive lattice on n letters: all the expressions built with "and" and "or" from them, up to equality:
  166 for four letters, 7,579 for five (stop 50's Dedekind numbers count them with the two constants).
- Steiner triple systems are quasigroups too: x x = x, x y = y x, x (x y) = y.

## Joins to earlier stops

- Stop 1's Coxeter matrices, orders and degrees; stop 5's labelled Steiner triple systems; stop 50's Dedekind numbers;
  stops 5 and 6 (length counts as q-factorials for type A, the special case n = 2 to 7 here).

## Not predicted, read from the data

- The free distributive lattice on 5 generators has 7,579 elements (= 7,581 - 2), built in 12 seconds.
- Coset enumeration of the trivial subgroup defined at most 4% more cosets than needed (F4: 1,200 for 1,152).
- Indices along the chain: D6 ends with 32 (= 23040 / 720) and E6 with 72 (= 51840 / 720).

## Limits

1. Coset enumeration of the trivial subgroup only up to 2,000 elements; the larger groups by the chain of parabolic
   subgroups, whose indices are each a coset enumeration.
2. Latin squares to size 6, semigroups to size 4.
3. Not found in a source (rows 1140, 1141): the Coxeter presentation and the Poincare polynomial's product form. Both are
   covered by computation against stop 1.

## Reproduce

    uv run python -m atlas.stop58.build   # about 15 seconds; needs the data of stops 1 and 5
    uv run python -m atlas.stop58.judge
