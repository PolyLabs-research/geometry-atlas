# Stop 56: mathematical logic and foundations. Predictions

Written 2026-12-12 before any stop-56 code existed. Expected numbers: data/expected/stop-56.json. From memory and hand
reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in full and
used: stop 41's distinct eigenvalue counts of the regular graphs (tetrahedron 2, octahedron 3, cube 4, icosahedron 4, dodecahedron 6, 5-cell 2, 16-cell 3, tesseract 5, 24-cell 5, 5-simplex 2, 5-orthoplex 3, 5-cube 6, 6-simplex 2, 6-orthoplex 3, 7-simplex 2, 7-orthoplex 3, 8-simplex 2, 8-orthoplex 3),
stop 49's bipartite graphs, stop 1's corners for every graph.

## What will be built

1. Characteristic polynomials in exact integers (Faddeev-LeVerrier) and Sturm sequences: deciding questions about real
   roots by arithmetic alone (Tarski's decidability of the reals, in its smallest case).
2. A DPLL satisfiability solver of my own (unit propagation, backtracking), colouring stop 1's graphs and counting models.
3. Busy beavers: every 2- and 3-state, 2-symbol Turing machine (tree normal form), run to 1,000 steps.
4. Ehrenfeucht-Fraisse games on finite linear orders, solved by exhaustive game search.
5. Random 3-SAT near its threshold.
6. The zero-one law: random graphs and the first extension axiom.

## Predictions

- L1. For the 18 regular graphs of stop 41 with at most 32 corners, the Sturm sequence of the square-free part of
  the adjacency matrix's characteristic polynomial (exact integers) counts exactly stop 41's number of distinct eigenvalues
  on the whole real line.
- L2. My DPLL solver finds a proper colouring with chi colours and proves none with chi - 1, for: tetrahedron 4, octahedron 3, cube 2, icosahedron 4, dodecahedron 3, truncated tetrahedron 3, cuboctahedron 3, truncated cube 3, truncated octahedron 2, icosidodecahedron 3, truncated cuboctahedron 2, truncated dodecahedron 3, truncated icosahedron 3, truncated icosidodecahedron 2, 5-cell 5, 16-cell 4, tesseract 2, 5-simplex 6, 5-orthoplex 5, 5-cube 2, 6-simplex 7, 6-orthoplex 6, 6-cube 2, 7-simplex 8, 7-orthoplex 7, 7-cube 2, 8-simplex 9, 8-orthoplex 8, 8-cube 2
  (planar solids at most 4; bipartite ones 2 (stop 49); the cuboctahedron and icosidodecahedron are line graphs of the cube
  and dodecahedron, whose edges take 3 colours; cubic non-bipartite ones 3 by Brooks; the icosahedron's corner sees an
  odd wheel, so 4). Counting all models gives the number of colourings with chi colours: tetrahedron 24, octahedron 6, cube 2, truncated octahedron 2, truncated cuboctahedron 2, truncated icosidodecahedron 2, 5-cell 120, 16-cell 24, tesseract 2, 5-simplex 720, 5-orthoplex 120, 5-cube 2, 6-simplex 5040, 6-orthoplex 720, 6-cube 2, 7-simplex 40320, 7-orthoplex 5040, 7-cube 2, 8-simplex 362880, 8-orthoplex 40320, 8-cube 2.
- L3. Busy beavers (2 symbols, the halting transition counted as a step, Rado): among machines that halt within 1,000
  steps, the longest run is S(2) = 6 and S(3) = 21 steps, and the most ones left are Sigma(2) = 4 and Sigma(3) = 6.
- L4. In the k-round Ehrenfeucht-Fraisse game on linear orders of sizes m and n (1 to 8), Duplicator wins exactly when
  m = n or both are at least 2^k - 1: {1: 1, 2: 3, 3: 7} for k = 1, 2, 3.
- L5. Random 3-SAT with 40 variables (100 formulas per clause ratio, ratios 3.0 to 6.0 in steps of 0.25): the share
  satisfiable falls through one half between ratios 4.0 and 4.6 (the large-n threshold is about 4.267, recalled).
- L6. In 2,000 random graphs G(n, 1/2) for n = 30, 40, 60, the share failing the first extension axiom (for all u != v some
  w is joined to u and not to v) is at most the union bound n(n-1)(3/4)^(n-2) (30: 2.76e-01, 40: 2.79e-02, 60: 2.01e-04)
  plus 4 standard errors, and at n = 60 at most 2 graphs fail.

## Borrowed theorems

Sturm, Tarski; Davis, Putnam, Logemann and Loveland; Brooks, the four colour theorem, Konig (line graphs of class-1 graphs);
Rado's busy beaver (Lin and Rado for 3 states); Ehrenfeucht and Fraisse; random 3-SAT (Mitchell, Selman, Levesque); the
zero-one law (Glebskii et al., Fagin).

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. All exact except L5 and L6.
