# Stop 50 report: computer science

2026-12-12. Predictions: docs/stop-50-predictions.md (commit cbf9717, before any code). No amendment.
Verdicts: data/compsci/judge.json. Sources: docs/sources.md rows 1009 to 1030.

## Result

6 of 6 held, on the first build. One slip, recorded as imprecision 40: a smoke test of the sorting tools, run
before the build, already computed the worst cases for n = 1 to 7 (all as predicted), so 7 of the 27 judged sorting
numbers were seen before the judged run. The smoke test also built the 8-input networks (19 and 24 comparators).

| | Prediction | Result |
|---|---|---|
| C1 | My own hull gives stop 1's f-vectors and face sizes; random hulls grow like (8/3) ln n, 2 ln n, n^(1/3) | held (28) |
| C2 | Distance layers on stop 1's permutohedra = stop 6's q-factorials; worst-case comparisons of three sorts | held (31) |
| C3 | Gray codes walk stop 1's d-cubes; Hamiltonian cycles 3, 16, 6, 1280, 30, 1344 | held (13) |
| C4 | Graph automorphisms = stop 1's group orders for 22 polytopes; colour refinement one class | held (22) |
| C5 | Batcher's and bitonic networks: sizes, depths, sort every 0-1 corner of the cube | held (8) |
| C6 | Dedekind numbers to n = 6; Huang's bound met with 2 for n = 2, 3, 4 | held (10) |

What each check is worth. C1 (a) is an independent hull (not Qhull) on all 16 solids, matched face size by face size.
C1 (b) is statistical: square 2.626 against 8/3 (1.5% low), triangle 2.015 against 2, disk 0.334 against 1/3, each
within its tolerance with room, from 4,800 random point sets. C2 runs every input order for n up to 9 (362,880) and
counts every comparison; Ford and Johnson's method meets the information bound at every n. C3 (b) counts all cycles
exhaustively; the six recalled numbers were all right. C4 counts automorphisms by full search, up to 14,400 (the
600-cell and 120-cell). C5 pushes all 65,536 0-1 inputs through the 16-input networks and all 40,320 orders through
the 8-input ones. C6 (a) doubles exactly; brute force over all Boolean functions agrees up to n = 4 (65,536 of them).

## What was built (data/compsci/)

- hulls (16), random_hulls (12: 3 regions x 4 sizes), permutohedron_layers (4), sorting (27), gray_codes (7),
  hamiltonian_counts (10), automorphisms (22), automorphisms_4d_sweep (25), sorting_networks (8), dedekind (7),
  sensitivity (3); build_log.json holds the fitted slopes.

## The pieces, in plain terms

- Convex hull: the smallest convex shape around a set of points. Wrapping stop 1's solids by brute force (every plane
  through three corners with all the others on one side) gives back exactly their corners, edges and faces. For
  random points in a square, the hull's corners grow only like the logarithm of the number of points; in a disk, like
  its cube root.
- Sorting and the permutohedron: the corners of a permutohedron are the orderings of n things, and an edge swaps two
  neighbours. Bubble sort walks such edges, so the number of swaps a list needs is its distance from the sorted corner.
  Counting corners by distance gives the same numbers as stop 6's q-factorials. Ford and Johnson's merge insertion sorts
  every order of up to 9 things in the fewest comparisons any method could guarantee.
- Gray codes: a way to count in binary changing one bit at a time is a walk through every corner of a cube along its
  edges. The 4-cube has 1,344 such closed walks.
- Graph symmetries: the corner-and-edge network of each polytope has exactly as many symmetries as the polytope
  (14,400 for the 600-cell). The simple colour-refinement test is blind here: every corner looks the same to it.
- Sorting networks: fixed wiring of compare-and-swap boxes. Batcher's 63-box network sorts 16 numbers; checking it on
  the 65,536 corners of the 16-cube is enough to know it sorts anything.
- Boolean functions on the cube: switching functions that never turn off when an input turns on number 7,828,354 for
  6 inputs (Dedekind's numbers). And any set of more than half the corners of a cube contains a corner with at least
  sqrt(n) neighbours in the set (Huang's 2019 theorem); for n up to 4 the best one can do is 2.

## Joins to earlier stops

- Stop 1: the solids' f-vectors and face types, the d-cubes' corners, the permutohedra, the group orders. Stop 6: the
  q-factorials (and through them stop 5's length counts). Stop 49: the permutohedra and Hamiltonian cycles (the cube's
  Gray codes; the counts here include the 4-cube's 1,344).

## Not predicted, read from the data

- Five 4-dimensional shapes have twice the graph symmetry of stop 1's largest constructing group: A4 with rings
  1001, 0110, 1111 (240 against 120) and F4 with rings 1001, 0110 (2,304 against 1,152). These are the constructions
  whose ring pattern reads the same backwards on a diagram that can be flipped; stop 1's README calls its order a
  lower bound, and these are where it is not the whole symmetry. The other 20 swept 4-dimensional shapes agree.
- Disk hulls: mean corners over n^(1/3) are 3.37, 3.38, 3.39, 3.39 at n = 10^3 to 10^6, close to 3.3832 =
  2 pi Gamma(5/3) (2/(3 pi))^(1/3), a constant I recalled after the build (not registered, not found in a source).
- The variance of the hull size grows like ln n for the polygons (about 1.0 to 1.2 ln n for the square, 0.8 to 1.0
  ln n for the triangle) and roughly like n^(1/3) for the disk.
- Average comparisons at n = 9: binary insertion 18.81, merge sort 19.17, Ford-Johnson 18.58 (log2 9! = 18.47).
- More Hamiltonian cycle counts: truncated tetrahedron 3, cuboctahedron 100, 16-cell 744, 5-cell 12.

## Limits

1. Brute-force hull only in 3 dimensions; random hulls from one seed, four sizes.
2. Sorting checked over all inputs only to n = 9; beyond that the information bound and Ford-Johnson part (n = 12), not tested.
3. Automorphisms by plain backtracking; the 4-dimensional sweep only up to 600 corners.
4. Dedekind numbers only to n = 6 (n = 7 has 2.4 x 10^12 functions); Huang's minimum only to n = 4.
5. Not found in a source (rows 1011, 1013, 1016, 1020, 1022, 1030): the disk constant, the mean of inversions, two worst-
   case formulas, the octahedron's 16 cycles, automorphisms = symmetries, and the sensitivity constructions. All but the
   disk constant are covered by exhaustive computation.

## Reproduce

    uv run python -m atlas.stop50.build   # about 4 minutes; needs the data of stops 1 and 6
    uv run python -m atlas.stop50.judge
