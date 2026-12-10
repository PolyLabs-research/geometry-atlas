# Stop 10 report: algebraic topology

2026-12-10. Predictions: docs/stop-10-predictions.md (commit 86fb1bd, before any code; amendment 1 in
commit 78bdd53, before the build). Verdicts: data/topology/judge.json. Sources: docs/sources.md rows 152 to 175.

## Result

9 of 9 held: the 7 original predictions and the 2 of the amendment.

| | Prediction | Result |
|---|---|---|
| T1 | The 120 quaternions are closed under multiplication; hull = stop 1's 600-cell (120, 720, 1200, 600) | held; same mutual angles as stop 1's vertex table |
| T2 | 12 kinds of subgroup, orders 1, 2, 3, 4, 5, 6, 8, 10, 12, 20, 24, 120 | held (76 subgroups in all) |
| T3 | Quotients of the 3-sphere: H0 = Z, H2 = 0, H3 = Z, H1 = the subgroup made abelian | held for all 12 |
| T4 | Icosahedron with opposite points identified: 6, 15, 10 cells; Z, Z2, 0 | held |
| T4b | (amendment) Simplicial centrally symmetric shapes give the homology of real projective space | held (19 shapes, dimensions 2 to 8) |
| T5 | Surfaces mod 2: 1, 0, ..., 0, 1; antipodal quotients mod 2: all ones | held (217 surfaces, 134 quotients) |
| T6 | Lie groups: total 2^rank, symmetric, top = dimension, b1 = b2 = 0, b3 = 1; A1 = the computed 3-sphere | held (31 types) |
| T7 | Flag manifolds and Grassmannians: symmetric, totals = group order and binomial | held (31 and 91) |
| T8 | (amendment) Three joins on numbers computed mod p | held |

What each check is worth differs. T1 to T4b and T8 are computations whose outcome was open. T5 is fixed by
a theorem (the surface of a convex shape is a sphere), so it tests stop 1's face data and the code, not
topology. T6 and T7 turn numbers of stops 2, 5 and 6 into Betti numbers by borrowed theorems; the checks
are on the arithmetic and on the joins. T1 to T3 had been seen in a self-test before the amendment was
written; T8(a) was not blind and says so in the amendment.

## What was built (data/topology/)

- binary_icosahedral (120 rows): the quaternions, their orders and the multiplication table.
- spherical_spaces (12 rows): one subgroup of each kind and the quotient of the 3-sphere by it: cells,
  whole-number homology, the subgroup made abelian, Betti numbers mod 2, 3 and 5.
- spherical_boundaries (21,218 rows): the boundary matrices of those 12 chain complexes, entry by entry.
- polytope_surfaces (217 rows): for stop 1's shapes of dimension 2 to 8 with at most 20,000 faces:
  faces by dimension (recomputed from the vertices), mod-2 Betti numbers of the surface and of the
  antipodal quotient, and whole-number homology of the quotient where every face is a simplex.
- lie_group_betti (31 rows), flag_manifolds (31 rows), grassmannians (91 rows).

## How the quotient spaces are computed

The 600-cell's surface is a 3-sphere cut into 600 tetrahedra. Multiplying by a quaternion of the group
moves the tetrahedra around and fixes none of them, so the orbits of vertices, edges, triangles and
tetrahedra under a subgroup are the cells of the quotient space. The boundary of a cell is read from one
representative, with a sign for the reordering that the group element causes. Homology is the Smith normal
form of those matrices (stop 8's routine, after removing the entries equal to 1 or -1).

| subgroup order | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 20 | 24 | 120 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| tetrahedra | 600 | 300 | 200 | 150 | 120 | 100 | 75 | 60 | 50 | 30 | 25 | 5 |
| H1 | 0 | Z2 | Z3 | Z4 | Z5 | Z6 | Z2 + Z2 | Z10 | Z4 | Z4 | Z3 | 0 |

The last column is Poincare's homology sphere, built from 5 tetrahedra: its homology is that of the
3-sphere, yet its fundamental group has 120 elements. Homology cannot tell the two apart.

## Joins to earlier stops

- Stop 1: the 600-cell (face counts and vertex table); face counts of all 217 shapes reproduced from vertices.
- Stop 2: degrees give the Betti numbers of the 31 Lie types; for A1 they are the computed homology of the
  3-sphere, and H1 of the quotient by the subgroup of order 2 is stop 2's fundamental group of the rotation group.
- Stop 5: elements of a Weyl group by length = Betti numbers of the flag manifold (24 types against the
  direct count; 7 larger types from the degrees only). The computed quotient by the quaternion group has
  mod-2 Betti numbers 1, 2, 2, 1, the count for A2: it is the space of flags in real 3-space.
- Stop 6: Gaussian binomials = Betti numbers of Grassmannians; the row (n, 1) equals the computed mod-2
  homology of the orthoplex quotient in n dimensions, n = 3 to 8.
- Stop 8: the Smith normal form routine.

## Not predicted, read from the data

- The whole group has 76 subgroups; elements have orders 1, 2, 3, 4, 5, 6, 10 (1, 1, 20, 30, 24, 20, 24 of them).
- The 600-cell divided by plus/minus 1 was computed twice (as a subgroup quotient and as an antipodal
  quotient, with independent face lists) and agrees: 60, 360, 600, 300 cells; Z, Z2, 0, Z.
- Among the 217 shapes, 134 are centrally symmetric; 19 of those have only simplices as faces (11 polygons,
  octahedron, icosahedron, 16-cell, 600-cell, orthoplexes in 5 to 8 dimensions).
- The largest Betti number of a Lie group in the table: 8 for A8 and E8, 10 for D8.
- All 31 lists of sphere dimensions equal the list on Wikipedia's Betti number page (docs/sources.md row 168).

## Limits

1. Only homology groups. No products (the cohomology ring), no homotopy groups beyond what H1 says, no
   fundamental groups computed from the cells (the group is known from the construction).
2. The Lie group, flag manifold and Grassmannian tables rest on borrowed theorems (Hopf; Schubert cells).
   Nothing in those tables is computed from a cell structure, except the cases joined above.
3. Spaces only from one group (the binary icosahedral group). The binary octahedral group and most lens
   spaces L(p, q) with q other than 1 are absent; so are surfaces of higher genus, knots and their complements.
4. Polytope surfaces up to 20,000 faces (217 of the 390 shapes with a vertex table).
5. The names of the spaces (lens space, prism space, Poincare sphere) are labels, not computed.

## Reproduce

    uv run python -m atlas.stop10.build   # about a minute; needs data/coxeter, data/lie, data/combinatorics, data/special
    uv run python -m atlas.stop10.judge
