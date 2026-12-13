# Stop 5 report: combinatorics

2026-12-10. Predictions: docs/stop-05-predictions.md (commit 18e5a35, before any code).
Verdicts: data/combinatorics/judge.json. Sources: docs/sources.md rows 81 to 96.

Leg 2 of the route starts here. Combinatorics is entered from the geometry block: from classical
geometry through finite geometries and designs, and from convex geometry through face counts.

## Result

12 of 12 predictions held.

| | Prediction | Result |
|---|---|---|
| D1 | 16 finite planes and 3-spaces are block designs with the predicted parameters | held |
| D2 | Their symmetry groups have the predicted sizes (168 up to 84,913,920) | held, by search |
| D3 | 30 and 840 labelled triple systems on 7 and 9 points; each unique up to relabelling | held |
| D4 | Bruck-Ryser rules out exactly 6, 14, 21, 22, 30 among orders up to 30 | held |
| M1 | Characteristic polynomial of the mirrors = product of (t - exponent); regions = group order | held (29 groups) |
| M2 | Moebius sums per rank = stop 3's fixed-space counts | held (29 groups) |
| M3 | Any two mirrors lie in exactly one rank-2 flat | held |
| M4 | Type A: Stirling and Bell numbers, Cayley's (n+1)^(n-1) bases; type B totals; H3 by rank | held |
| F1 | h-vector symmetric for every simple or simplicial shape | held (206 shapes) |
| F2 | g-theorem conditions | held (206 shapes) |
| F3 | h-vector of the fully ringed polytope = elements counted by descents | held (29 groups; Eulerian numbers for 11) |
| F4 | Elements by length = product over stop 1's degrees; one longest element | held (29 groups) |

## What was built (data/combinatorics/)

- fields: the fields with 2, 3, 4, 5, 7, 8, 9 elements, from scratch.
- geometries, incidences: 16 geometries (projective and affine planes over those fields, projective
  3-space over 2 and 3 elements) with 5,068 point-on-line rows.
- steiner_triple_systems, plane_orders.
- arrangements, flats: for 29 reflection groups, every subspace cut out by the mirrors: 59,313 flats,
  each with its rank, the mirrors through it, and its Moebius number.
- shape_h_vectors: h- and g-vectors for the 206 shapes of stop 1 that are simple (198) or simplicial (30).
- coxeter_statistics: for 29 groups, elements counted by number of descents and by length.

## Joins to earlier stops

- Stop 1's exponents give the characteristic polynomial of every mirror arrangement; its degrees give
  the count of elements by length; its face counts give the descent counts.
- Stop 3's count of elements by fixed-space dimension reappears as the Moebius sums of the flats.

## Not predicted, read from the data

- Number of bases of the mirror matroid outside type A: 68 (B3), 385 (H3), 7,560 (F4), 398,475 (H4),
  695,860 (B6), 846,720 (E6).
- Descent counts outside types A and B, for example E6: 1, 1272, 12183, 24928, 12183, 1272, 1.
- In E6 the rank-2 flats hold 2 or 3 mirrors only (270 and 120); in H4, 2, 3 or 5 (450, 200, 72).

## What went wrong on the way

The first build ran for ten minutes without finishing and I stopped it. The symmetry search was
placing all the points of one line before any point off it, which leaves thousands of dead ends on
planes of order 7 and up. I changed the order (points whose image is forced go first) and counted
the affine planes through their points at infinity. The predicted numbers were not touched; the
search then gave all 16 in a few seconds.

## Limits

1. Only planes over fields are built. The other planes of order 9 are not, and no plane order above 9.
2. The statuses "ruled out by computer search" (order 10) and "open" are labels from sources, not results.
3. Matroids here are those of mirror arrangements only. There is no census of small matroids, and no
   census of designs beyond the triple systems on 7 and 9 points.
4. The flats are found in floating point with wide margins. Bases are counted only where at most
   3 million subsets need testing (not for D7 and A8).
5. h- and g-vectors cover the 206 simple or simplicial shapes of 1,355.
6. Graph theory and enumeration, large parts of area 05, appear only where the above needs them.

## Reproduce

    uv run python -m atlas.stop05.build   # about 20 s, needs data/coxeter and data/harmonic
    uv run python -m atlas.stop05.judge
