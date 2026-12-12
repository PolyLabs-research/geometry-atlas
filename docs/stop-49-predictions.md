# Stop 49: operations research, mathematical programming. Predictions

Written 2026-12-12 before any stop-49 code existed. Expected numbers: data/expected/stop-49.json. From memory and
hand reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in
full and used: stop 1's shapes (f-vectors with facets, circumradii, which shapes have stored corners: those with at
most 5,000), stop 44's walks (diameters of the 23 regular graphs: {'tetrahedron': 1, 'octahedron': 2, 'cube': 3, 'icosahedron': 3, 'dodecahedron': 5, '5-cell': 1, '16-cell': 2, 'tesseract': 4, '24-cell': 3, '600-cell': 5, '120-cell': 15, '5-simplex': 1, '5-orthoplex': 2, '5-cube': 5, '6-simplex': 1, '6-orthoplex': 2, '6-cube': 6, '7-simplex': 1, '7-orthoplex': 2, '7-cube': 7, '8-simplex': 1, '8-orthoplex': 2, '8-cube': 8}).

## What will be built

1. My own exact simplex method (fractions) on the Klee-Minty cubes.
2. Diameters of the edge graphs of stop 1's shapes against the Hirsch bound.
3. The assignment problem as a linear program, against brute force and the Hungarian method.
4. Maximum flow and minimum cut on the edge graphs.
5. Shortest tours of the corners (travelling salesman), exactly for small shapes.
6. Vertex cover: the linear relaxation against the integer optimum.

Conventions. Edges are the pairs of corners at the shortest distance and must number stop 1's f1. Sweeps use the
shapes of dimension 3 to 8 whose corners stop 1 stores (373 shapes), cut by size where stated.

## Predictions

- O1. Klee-Minty (Chvatal's form, recalled): maximise sum 10^(d-j) x_j subject to 2 sum_(j<i) 10^(i-j) x_j + x_i <= 100^(i-1),
  x >= 0. From the origin, Dantzig's rule (largest reduced cost, ties to the lower index) makes 2^d - 1 pivots and visits
  all 2^d corners of this squashed cube (stop 1's d-cube has 2^d corners), ending at x = (0, ..., 0, 100^(d-1)) with value
  100^(d-1); d = 2 to 8: pivots [3, 7, 15, 31, 63, 127, 255]. Exact.
- O2. (a) For all 373 shapes the diameter of the edge graph is at most facets - d (the Hirsch bound; disproved in
  general by Santos, recalled, but I expect it here); (b) with equality for simplices (1) and cubes (d); (c) the 23
  regular graphs have stop 44's diameters; (d) the permutohedra (omnitruncated simplices) of stop 1 in dimensions 2 to 5
  have diameter d(d+1)/2 = [3, 6, 10, 15] (the longest permutation's inversions). Shapes: ['2d-0004', '3d-0009', '4d-0019', '5d-0045'].
  (Identified by n! corners, 2^n - 2 facets and circumradius sqrt(n(n^2-1)/24), n = d+1, for edge 1; the
  truncated octahedron is the 3-dimensional one: circumradius sqrt(10)/2 = 1.5811 for edge 1;
  stop 1's 24-corner shapes have 3d-0008 1.7788, 3d-0009 1.5811, 3d-0010 1.3990.)
- O3. Assignment, n = 3 to 8, 100 random cost matrices each (integers 0 to 99): the linear program over doubly stochastic
  matrices (dual simplex) ends at a permutation matrix (entries within 1e-9 of 0 or 1; Birkhoff and von Neumann), its value
  equals the least of the n! permutations by brute force and the Hungarian method's, and equals the dual's value (to 1e-9).
- O4. Unit capacities on the edges of the 286 swept shapes with at most 2,000 corners: from corner 0 to a farthest
  corner the maximum flow equals the degree (edge connectivity of a vertex-transitive graph, Mader), and the number of
  corner-disjoint paths is at least d (Balinski).
- O5. Shortest closed tour through all corners (straight legs, edge 1): (a) exactly (Held and Karp) for the 25
  stored shapes of dimension 2 to 8 with at most 12 corners, the tour is V long (to 1e-9); (b) for the 16 solids, the 23
  regular polytopes and the permutohedra above (37 shapes) a cycle through all corners along edges exists (found by
  search), so the shortest tour is V, the lower bound V times the shortest distance.
- O6. Vertex cover of the edge graph. (a) The linear relaxation's optimum is V/2 (to 1e-9) for the 223 swept shapes with at
  most 1,000 corners (every corner 1/2; a d-regular graph needs at least E/degree = V/2). (b) The integer optimum, for the
  63 swept shapes with at most 64 corners, is exactly V/2 when the graph is bipartite and more otherwise (an
  independent set of a regular graph has at most V/2 corners, with equality only if bipartite); for the Platonic solids
  3, 4, 4, 9, 12 (independence numbers 1, 2, 4, 3, 8).

## Borrowed theorems

Dantzig's simplex method, Klee and Minty, Bland; Hirsch, Santos; Birkhoff and von Neumann, Kuhn's Hungarian method,
LP duality; Ford and Fulkerson, Menger, Mader, Balinski; Held and Karp; Konig, Nemhauser and Trotter.

## What would count as a failure

Any entry of the JSON not reproduced, any edge count different from stop 1's f1. A check on no rows fails.
