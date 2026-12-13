# Boxes between the cube and the permutohedron: report

2026-12-13. Predictions: docs/pascal/boxes-predictions.md (commit cdec7a5, before any code). No amendment.
Verdicts: data/pascal/boxes_checks.json. Page: docs/pascal/boxes.html.

## Result

4 of 4 held, including B4, marked less sure. No check failed.

| | Check | Cases | Result |
|---|---|---|---|
| B1 | symmetry is a lower bound: forced exponent <= actual exponent in every layer | 69,240 | held |
| B2 | forced exponent = least multinomial carries, added over side lengths (formula = enumeration) | 3,696 | held |
| B3 | no extra divisibility (p <= 7) exactly for cubes and one-side boxes | 916 | held |
| B4 | along the path 9-cube -> permutohedron of 10, the forced share never rises, from 1 to 0 (less sure) | 1 | held |

Scope: 916 boxes (every multiset of sides from 2 to 7 with at most 6 sides and at most 65,536 corners), primes 2, 3, 5, 7; every corner joined to its images under every chunk turn of the equal-side groups (round 2's method). The path's forced parts were also checked by enumeration up to step 7 (725,760 corners). The page's formula agrees with the enumeration on all 3,664 box-and-prime pairs.

## What the boxes show

- Boxes by kind and whether some layer has divisibility the symmetry does not force: all different: extra 57, cube: none 6, equal sides: extra 24, mixed: extra 824, one side: none 5.
- Read, not predicted: extra divisibility appears in none of the 7,640 layers made of a single type of corner, and in 20,365 of the 61,600 layers that mix types (33.1%). With sides of length 2 every layer is one type, which is why the cube is exact.
- Path from the 9-cube to the permutohedron of 10 (forced / total factors of 2, 3, 5, 7 over all layers): step 0: 28/28; step 1: 10/14; step 2: 1/11; step 3: 0/14; step 4: 0/40; step 5: 0/63; step 6: 0/38; step 7: 0/60; step 8: 0/74.

## In plain terms

Swapping equal sides forces each layer to be divisible at least as often as its cheapest type of corner. When every coordinate takes only two values, a layer is a single type and that is all the divisibility there is. When coordinates take three or more values, a layer adds up several types; their leftovers can cancel, and the layer is divisible more often than the symmetry forces. Sides without a partner make it worse: they can take any part of a layer's total, so the cheapest way to make up the layer often uses no symmetry at all, and the forced part vanishes (by step 3 of the path).

## Limits

1. Only the equal-side swaps are used as symmetry; from memory that is all of the box grid's corner-fixing symmetry.
2. Kummer's rule for multinomials is from memory; it is confirmed here only through the formula's agreement with enumeration.
3. Sides up to 7 and up to 6 sides in the enumerated set.

## Reproduce

    uv run python scripts/boxes_data.py   # a few seconds
    uv run python scripts/boxes_page.py
