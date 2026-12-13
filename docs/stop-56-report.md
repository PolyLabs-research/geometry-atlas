# Stop 56 report: mathematical logic and foundations

2026-12-12. Predictions: docs/stop-56-predictions.md (commit 0153cbf, before any code). No amendment.
Verdicts: data/logic/judge.json (first run: data/logic/first_run/). Sources: docs/sources.md rows 1112 to 1124.

## Result

6 of 6 held, L1 after a reported fix of my code (imprecision 46). In the first judge L1 FAILED: my polynomial division
stopped as soon as the running remainder was zero, dropping trailing zeros of the quotient, so a square-free part like
x (x - 4)(x + 2) lost its factor x and the octahedron's polynomial showed 2 distinct real roots instead of 3. Fixed and
rerun: the Sturm counts equal stop 41's on all 18 graphs, and L2 to L6 came out byte for byte the same. The first verdicts
and the faulty table are kept. Two smaller slips: the build first tried at most 6 colours (too few for the 6- to
8-simplices and 7-, 8-cross-polytopes; caught before the judge), and a smoke test showed the 2-state busy beaver values
and the tetrahedron's count before the build.

| | Prediction | Result |
|---|---|---|
| L1 | Sturm counts of exact characteristic polynomials = stop 41's distinct eigenvalues (18 graphs) | held after a reported fix (18) |
| L2 | My DPLL solver: chromatic numbers of 29 polytope graphs; colourings counted for 21 | held (50) |
| L3 | Busy beavers S(2) = 6, Sigma(2) = 4, S(3) = 21, Sigma(3) = 6 | held (2) |
| L4 | Ehrenfeucht-Fraisse on linear orders: Duplicator wins iff m = n or both >= 2^k - 1 | held (108) |
| L5 | Random 3-SAT with 40 variables: half point between 4.0 and 4.6 | held (13) |
| L6 | Zero-one law: failures of the first extension axiom within the union bound | held (3) |

What each check is worth. L1 is arithmetic in exact integers and fractions (polynomials of degree up to 32), and it agrees
with stop 41's floating-point counts, which came from a different route. L2 proves each lower bound by exhausting the
search: K9 with 8 colours takes 40,319 search nodes (8! - 1), the pigeonhole principle in person; the counts reach
362,880 colourings of the 8-simplex, each found and counted. L3 runs every 2- and 3-state machine in tree normal form
(19 and 1,772 halting runs; 130 and 19,485 runs reached 1,000 steps and are taken as non-halting, which the known values
support but this stop does not prove). L4 solves all 108 games exhaustively. L5 and L6 are statistical; L6 at n = 40 came
close to its bound (50 failures in 2,000 against 0.028).

## What was built (data/logic/)

- sturm (18, with the exact polynomials), colourings (32), busy_beavers (2), ef_games (108), random_3sat (13),
  extension_axiom (3); build_log.json; first_run/ (the first judge and the faulty Sturm table).

## The pieces, in plain terms

- Deciding facts about real numbers by arithmetic alone: Sturm's method counts a polynomial's real roots without finding
  them. On each polytope graph it counts exactly the distinct vibration frequencies.
- A SAT solver searches yes/no assignments; colouring a graph is such a search. It finds that the icosahedron needs 4
  colours and the dodecahedron 3, and it proves the impossibilities by exhausting the alternatives.
- Busy beavers: the longest a 3-state, 2-symbol Turing machine can run and still stop is 21 steps, leaving at most 6 ones.
- Ehrenfeucht-Fraisse games: with k rounds of moves, two finite orderings can be told apart only if one has fewer than
  2^k - 1 elements (and they differ); logic with k nested quantifiers cannot count beyond that.
- Random 3-SAT formulas flip from almost always satisfiable to almost never near 4.27 clauses per variable (4.45 at 40
  variables, where the switch is still blurred).
- Almost every large random graph has every "extension" property; the first one already fails for almost none at 60 corners.

## Joins to earlier stops

- Stop 41's (and stop 20's) distinct eigenvalue counts; stop 1's graphs; stop 49's bipartite graphs and colourings of two;
  stop 50's colour refinement (the regular graphs it cannot separate are the ones here that need individualising search).

## Not predicted, read from the data

- The rhombicuboctahedron, the rhombicosidodecahedron and the 24-cell are 3-colourable.
- Distinct positive eigenvalues (Sturm at 0): tetrahedron 1, octahedron 1, cube 2, icosahedron 2, dodecahedron 3.
- DPLL work peaks near the threshold: 32 nodes on average at 4.25 against 16 to 18 at the ends.

## Limits

1. Sturm only for graphs up to 32 corners (exact polynomials grow fast).
2. Busy beaver halting is decided by a 1,000-step cap, not proved.
3. One random 3-SAT size; extension axioms only E_1.
4. Not found in a source (rows 1114, 1115, 1117, 1118, 1124): Tarski's theorem, DPLL, three chromatic facts, my union bound.
   The chromatic facts and the bound are covered by computation.

## Reproduce

    uv run python -m atlas.stop56.build   # about 15 seconds; needs the data of stops 1 and 41
    uv run python -m atlas.stop56.judge
