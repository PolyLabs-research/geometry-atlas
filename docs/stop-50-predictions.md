# Stop 50: computer science. Predictions

Written 2026-12-12 before any stop-50 code existed. Expected numbers: data/expected/stop-50.json. From memory and hand
reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in full and
used: stop 1's shapes and constructions (f-vectors, facet types, largest constructing group orders, the d-cubes and
permutohedra), stop 6's q-factorials (which equal stop 5's length counts), stop 49's identification of the permutohedra.

## What will be built

1. A convex hull of my own (every plane through three corners that has all corners on one side) for stop 1's solids;
   hull sizes of random points by Qhull.
2. Sorting: graph distances on stop 1's permutohedra; worst-case comparisons of three sorting methods over all inputs.
3. Gray codes on stop 1's d-cubes; all Hamiltonian cycles of six polytope graphs, counted by exhaustive search.
4. Graph automorphisms of polytope graphs, counted by backtracking.
5. Batcher's sorting networks on the 0-1 corners of the cube.
6. Monotone Boolean functions (Dedekind numbers) and Huang's sensitivity bound on the cube's corners.

## Predictions

- C1. (a) My hull of each of the 16 solids' corners gives stop 1's f-vector (corners, edges, faces) and stop 1's face
  sizes: tetrahedron [4, 6, 4] {'3': 4}; octahedron [6, 12, 8] {'3': 8}; cube [8, 12, 6] {'4': 6}; truncated tetrahedron [12, 18, 8] {'3': 4, '6': 4}; cuboctahedron [12, 24, 14] {'3': 8, '4': 6}; icosahedron [12, 30, 20] {'3': 20}; dodecahedron [20, 30, 12] {'5': 12}; truncated cube [24, 36, 14] {'3': 8, '8': 6}; truncated octahedron [24, 36, 14] {'4': 6, '6': 8}; rhombicuboctahedron [24, 48, 26] {'3': 8, '4': 18}; icosidodecahedron [30, 60, 32] {'3': 20, '5': 12}; truncated cuboctahedron [48, 72, 26] {'4': 12, '6': 8, '8': 6}; truncated dodecahedron [60, 90, 32] {'3': 20, '10': 12}; truncated icosahedron [60, 90, 32] {'5': 12, '6': 20}; rhombicosidodecahedron [60, 120, 62] {'3': 20, '4': 30, '5': 12}; truncated icosidodecahedron [120, 180, 62] {'4': 30, '6': 20, '10': 12}.
  (b) Hull corners of n uniform random points (n = 10^3, 10^4, 10^5, 10^6, 400 sets each): in a square the mean grows
  like (8/3) ln n, in a triangle like 2 ln n (Renyi and Sulanke, (2r/3) ln n for an r-gon; slopes against ln n to 5%),
  and in a disk like n^(1/3) (slope of log mean against log n, 1/3 to 0.02).
  Slopes from the least-squares line through the four means.
- C2. (a) On stop 1's permutohedra (n = 3, 4, 5, 6 objects: ['2d-0004', '3d-0009', '4d-0019', '5d-0045']) the number of corners at each graph distance
  from a corner equals stop 6's q-factorial coefficients (permutations by inversions; a bubble sort's swaps):
  [1, 2, 2, 1], [1, 3, 5, 6, 5, 3, 1], [1, 4, 9, 15, 20, 22, 20, 15, 9, 4, 1], [1, 5, 14, 29, 49, 71, 90, 101, 101, 90, 71, 49, 29, 14, 5, 1]. (b) Worst case over all n! orders, n = 1 to 9 (comparisons counted):
  binary insertion [0, 1, 3, 5, 8, 11, 14, 17, 21]; top-down merge sort [0, 1, 3, 5, 8, 11, 14, 17, 21] (the same numbers);
  Ford and Johnson's merge insertion [0, 1, 3, 5, 7, 10, 13, 16, 19] = the information bound ceil(log2 n!) [0, 1, 3, 5, 7, 10, 13, 16, 19].
- C3. (a) The binary reflected Gray code i xor (i >> 1), bit 1 read as coordinate +1, lists every corner of stop 1's
  d-cube once, consecutive words (and the last and first) joined by edges, d = 2 to 8. (b) Exhaustive counts of
  undirected Hamiltonian cycles (recalled): {'tetrahedron': 3, 'octahedron': 16, 'cube': 6, 'icosahedron': 1280, 'dodecahedron': 30, 'tesseract': 1344}.
- C4. The automorphism group of the edge graph has exactly stop 1's largest constructing group order for the 16 solids
  and the 6 regular 4-polytopes: tetrahedron 24, octahedron 48, cube 48, truncated tetrahedron 24, cuboctahedron 48, icosahedron 120, dodecahedron 120, truncated cube 48, truncated octahedron 48, rhombicuboctahedron 48, icosidodecahedron 120, truncated cuboctahedron 48, truncated dodecahedron 120, truncated icosahedron 120, rhombicosidodecahedron 120, truncated icosidodecahedron 120, 5-cell 120, 16-cell 384, tesseract 384, 24-cell 1152, 600-cell 14400, 120-cell 14400. (Colour refinement alone
  gives one colour on every one of these regular graphs, so the count needs individualisation and backtracking.)
- C5. Batcher's odd-even merge sort networks for n = 2, 4, 8, 16 have [1, 5, 19, 63] comparators
  ((p^2 - p + 4) 2^(p-2) - 1) and depth [1, 3, 6, 10]; bitonic sorters [1, 6, 24, 80]
  comparators, the same depths. Both sort all 2^n 0-1 inputs (the corners of the n-cube) and so, by the 0-1 principle,
  every input; checked also on all n! orders for n <= 8.
- C6. (a) Monotone Boolean functions of n variables (up-sets of the n-cube's corners), counted by doubling (a function
  of n variables is a pair f0 <= f1 of n-1): Dedekind's numbers [2, 3, 6, 20, 168, 7581, 7828354] for n = 0 to 6 (recalled). (b) Among all
  sets of 2^(n-1) + 1 corners of the n-cube, the smallest largest degree of the induced graph is 2 for n = 2, 3, 4
  (Huang: at least sqrt n; at most that by known constructions), by exhaustive search.

## Borrowed theorems

Convex hulls, Euler; Renyi and Sulanke; inversions and the permutohedron, q-factorials; insertion, merge and
Ford-Johnson sorting, the information bound; Gray; graph automorphisms, Mani (3-connected planar graphs), colour
refinement; Batcher, Knuth's 0-1 principle; Dedekind; Huang's sensitivity theorem.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated; all else exact.
