# Stop 49 report: operations research, mathematical programming

2026-12-12. Predictions: docs/stop-49-predictions.md (commit 61a7197, before any code). Amendment 1:
docs/stop-49-amendment-1.md (commit 71b781b, after the first judge, before the amended run).
Verdicts: data/oprog/judge.json. Sources: docs/sources.md rows 990 to 1008.

## Result

5 of 7 held. O5 and its amendment O5b FAILED and are kept. Both are failures of my search, not of the shapes:
- O5 predicted that a search finds a cycle through all corners along edges for 37 shapes (the 16 solids, the 23
  regular polytopes, the permutohedra). Plain depth-first search found 33; it gave up on the truncated
  icosidodecahedron, the 600-cell, the 120-cell and the 720-corner permutohedron.
- O5b, a search with three standard prunings, found 35, including three of those four (the permutohedron only in
  its sixth attempt). It failed twice: my rule (3) is wrong at the starting corner (a neighbour of the start with
  only two usable neighbours may be the last corner, not the next), which rejected the hexagon at once; and the
  120-cell used its whole budget of 20 million steps. A published source says the 120-cell has such a cycle; I did
  not find one. The hexagon's shortest tour, 6, was confirmed exactly in O5 (a).
- So 36 of the 37 shapes are shown to have a shortest tour of V edges (the lower bound), all but the 120-cell.
- A further slip: I stopped the first amended build early, thinking the 120-cell would take hours; it had already
  finished. The build was rerun in full and unchanged (imprecision 39).

| | Prediction | Result |
|---|---|---|
| O1 | Klee-Minty: Dantzig's rule takes 2^d - 1 pivots through all 2^d corners, d = 2 to 8 | held (7) |
| O2 | Diameters of 373 shapes within the Hirsch bound; tight for simplices and cubes; stop 44's diameters; permutohedra | held (377) |
| O3 | Assignment: the linear program lands on a permutation matrix; = brute force, Hungarian, dual | held (600) |
| O4 | Maximum flow between far corners = degree (Mader); corner-disjoint paths >= d (Balinski) | held (286) |
| O5 | Shortest tours: exact for 25 small shapes; cycles along edges for 37 shapes | FAILED (62) |
| O6 | Vertex cover: linear relaxation V/2; integer optimum V/2 exactly when bipartite; Platonic 3, 4, 4, 9, 12 | held (223) |
| O5b | Amendment 1: the pruned search on the same 37 shapes | FAILED (37) |

What each check is worth. O1 is exact arithmetic (fractions), all 255 pivots at d = 8. O2 covers every shape of
stop 1 whose corners are stored and checks each edge count against stop 1's f1; the bound holds with room except
on simplices and cubes. O3: 600 linear programs, every one landing exactly on a permutation matrix, against 8!
permutations by brute force. O4: 286 pairs of farthest corners. O5 (a): Held and Karp's exact algorithm on 25 shapes
up to 12 corners, all tours V. O6: 223 linear programs and 63 integer programs, every one solved to optimality.

Self-test before the build: the exact simplex was run on the Klee-Minty cubes for d = 2 to 4 to see it worked.

## What was built (data/oprog/)

- klee_minty (14: Dantzig and Bland, d = 2 to 8), diameters (374), assignment (600), flows (286), tours (62),
  tours_pruned (37, with the cycles found), hamiltonian_sweep (223, plain search), hamiltonian_sweep_pruned (223),
  vertex_cover (223); build_log.json.

## The pieces, in plain terms

- The simplex method walks from corner to corner of a polytope, always uphill. Klee and Minty squashed a cube so
  that the classic rule (go where the slope is steepest) walks through every one of the 2^d corners before reaching
  the top: 255 steps in 8 dimensions.
- The Hirsch bound says any two corners are joined by at most (number of facets - dimension) edges. It is false in
  general (Santos found a counterexample in 43 dimensions), but every one of stop 1's 373 shapes obeys it, and only
  the simplices and cubes meet it exactly.
- The assignment problem (n workers, n jobs, a cost for each pair) solved as a linear program over all "fractional
  assignments" always lands on a real assignment, because the corners of that region are exactly the permutations.
- Pushing water through the edges of a polytope from one corner to the farthest one, one unit per edge, gets as
  much through as the corner has edges, and as many routes as that never share a corner.
- A salesman visiting every corner can do it in V edge-length legs, which nobody can beat; whether such a route
  along edges exists is the hard part, and my searches found it for all but the 120-cell.
- Guarding every edge with as few corners as possible: half the corners suffice exactly when the graph is two-
  coloured (bipartite); otherwise more are needed. The fractional version always needs exactly half.

## Joins to earlier stops

- Stop 1: every shape, its f-vector (edges, facets) and circumradius; the Klee-Minty cube's 2^d corners equal the
  d-cube's. Stop 44: the 23 regular graphs' diameters. Stop 33: Fibonacci numbers in Bland's rule (below).

## Not predicted, read from the data

- Bland's rule on the same Klee-Minty cubes takes 3, 5, 9, 15, 25, 41, 67 pivots for d = 2 to 8, which is
  2 F(d+1) - 1 with Fibonacci numbers (each count is the two before plus 1). A Fibonacci lower bound for Bland's rule
  is known on a different polytope (Avis and Chvatal; arXiv 2308.08171); I did not find this exact count.
- Hirsch: the smallest positive slack, 1, is met by the hexagon and by 4d-0008, 6d-0016, 8d-0022 (diameters 5, 7, 9).
  The largest diameter swept is 30 (4d-0038, 3,600 corners).
- Corner-disjoint paths equal the degree on all 286 shapes, more than Balinski's d wherever the degree exceeds d.
- Integer vertex covers of the 15 solids up to 60 corners: tetrahedron 3, octahedron 4, cube 4, truncated
  tetrahedron 8, cuboctahedron 8, icosahedron 9, dodecahedron 12, truncated cube 16, truncated octahedron 12,
  rhombicuboctahedron 16, icosidodecahedron 20, truncated cuboctahedron 24, truncated dodecahedron 40, truncated
  icosahedron 36, rhombicosidodecahedron 40. The largest ratio to V/2 is 52/28 = 1.86 on 7d-0007 (56 corners,
  degree 27): its largest independent set has only 4 corners.
- 13 of the 223 swept graphs are bipartite: the six cubes, the permutohedra of dimensions 3 to 5, the truncated
  cuboctahedron and truncated icosidodecahedron, and 4d-0022 and 4d-0028.
- The pruned search found cycles through all corners for 191 of the 223 swept shapes (the plain search 99); all
  32 it missed have 160 corners or more.

## Limits

1. Only shapes whose corners stop 1 stores (at most 5,000); flows up to 2,000, vertex-cover programs up to 1,000 and
   64 corners.
2. One Klee-Minty form and two pivot rules; random assignment costs from one seed.
3. "Not found" by a search says nothing about the graph; the 120-cell is Hamiltonian by the literature, not by me.
4. Not found in a source (rows 993, 998, 1007, 1008): Hirsch tightness, strong duality, my independent-set argument,
   the icosahedron's and dodecahedron's independence numbers. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop49.build   # about 15 minutes, mostly the cycle searches; needs the data of stops 1 and 44
    uv run python -m atlas.stop49.judge
