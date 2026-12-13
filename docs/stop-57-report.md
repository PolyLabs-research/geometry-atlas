# Stop 57 report: order, lattices, ordered algebraic structures

2026-12-12. Predictions: docs/stop-57-predictions.md (commit 9ce8f51, before any code). No amendment.
Verdicts: data/order/judge.json (first run: data/order/first_run/). Sources: docs/sources.md rows 1125 to 1138.

## Result

6 of 6 held, O1 after a reported fix of my code (imprecision 47). In the first judge O1 FAILED: my face-lattice code
tested corners against facet planes that I had rounded to 7 decimals; at coordinates near 7.6 that shifted each plane by
about 4e-7, more than the 1e-7 tolerance, so facets of the truncated icosidodecahedron, the 600-cell and the 120-cell lost
corners and their lattices came out wrong (the 120-cell showed 148 corners). The 22 other lattices were already right
and Eulerian. Fixed and rerun: all 25 have stop 1's f-vectors and every one of their 71,677 intervals has
mu = (-1)^(rank difference); O2 to O6 were unchanged. The first verdicts and table are kept.

| | Prediction | Result |
|---|---|---|
| O1 | Face lattices of 25 polytopes: stop 1's f-vectors; Eulerian | held after a reported fix (25) |
| O2 | Weak order on S_3, S_4, S_5: covers, lattice, Moebius by the parabolic rule | held (3) |
| O3 | Boolean widths C(n, n/2), n = 1 to 7 | held (7) |
| O4 | Young's lattice: p(n) = stop 7; chains = hook lengths; squares sum to n! | held (10) |
| O5 | Tamari lattices: Catalan elements, lattice, Chapoton's interval counts | held (6) |
| O6 | Farey sequences and Ford circles | held (4) |

What each check is worth. O1 builds each lattice from the corners alone and computes the Moebius function on every
interval; it reproduces stop 1's f-vectors, which came from Wythoff's construction. O2 checks joins and meets for all
7,140 pairs of S_5 and finds exactly the 16 predicted non-zero values. O3 is a matching computation, not a formula. O4 and
O5 count by brute force. O6 checks 104,359 neighbour pairs and 3,044 tangencies in exact fractions.

## What was built (data/order/)

- face_lattices (25), weak_order (3), boolean_width (7), young (10), tamari (6); build_log.json (Farey and Ford);
  first_run/ (the first judge and the faulty face-lattice table).

## The pieces, in plain terms

- A polytope's faces, ordered by containment, form a lattice in which every interval behaves like a smaller polytope's:
  its Moebius function is +1 or -1 by the difference in dimension (Eulerian). True for all 25 shapes tested, up to the
  120-cell's 2,642 faces.
- Permutations ordered by their inversions form a lattice whose diagram is the permutohedron of stops 49 and 50.
- Among the subsets of n things, the largest family with none inside another is all the subsets of half size (Sperner).
- Building a Young diagram box by box: the number of ways to reach a shape is given by its hook lengths, and the squares of
  these numbers add up to n!.
- Bracketings ordered by rotation (Tamari) form a lattice with Catalan many elements and 2,530 intervals at size 6.
- Fractions with bounded denominators, in order (Farey), have neighbours whose cross product differs by 1; their Ford
  circles touch.

## Joins to earlier stops

- Stop 1's polytopes (f-vectors; the permutohedra as the weak order's diagram); stop 7's partition counts; stop 49's and
  stop 50's permutohedra and Boolean cube (stop 50's Dedekind numbers count this cube's antichains).

## Not predicted, read from the data

- The 600-cell and the 120-cell have the same number of intervals, 24,963, as they must (their face lattices are each
  other's upside-down); likewise the 16-cell and tesseract (707 each), and the 5-cross-polytope and 5-cube (3,369 each).
- At n = 10 the most-reached Young diagram has 768 saturated chains.

## Limits

1. Face lattices only for 25 shapes; weak order only to S_5; Tamari only to size 6.
2. Not found in a source (rows 1126, 1128): faces as facet intersections, the weak order's Moebius rule. Both are covered by
   computation.

## Reproduce

    uv run python -m atlas.stop57.build   # about 10 seconds; needs the data of stops 1 and 7
    uv run python -m atlas.stop57.judge
