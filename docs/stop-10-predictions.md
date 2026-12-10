# Stop 10: algebraic topology. Predictions

Written 2026-12-10 before any stop-10 code existed. Expected numbers: data/expected/stop-10.json. From memory.

Algebraic topology attaches groups to a shape that do not change when the shape is bent: its homology.
Everything here is computed on shapes from earlier stops, cut into simplices or cells.

## What will be built

1. Spaces from the 600-cell. Its 120 vertices, written as quaternions, form a group (the binary icosahedral
   group). Every subgroup moves the 600-cell's surface, a 3-sphere, without fixed points, and the quotient
   is a closed 3-dimensional space. For one subgroup of each kind: the quotient's cells and its homology
   with whole-number coefficients.
2. Polytope surfaces. For stop 1's smaller shapes: homology mod 2 of the surface, and of the surface with
   opposite points identified where the shape is centrally symmetric.
3. Lie groups and their relatives. Betti numbers of the 31 compact groups from stop 2's degrees; of the
   flag manifolds from stop 5's counts by length; of the Grassmannians from stop 6's box partitions.

## Predictions

- T1. The 120 quaternions are closed under multiplication. Their convex hull has the face counts of
  stop 1's 600-cell: 120, 720, 1200, 600.
- T2. The group has 12 kinds of subgroup (up to conjugacy), of orders 1, 2, 3, 4, 5, 6, 8, 10, 12, 20, 24, 120.
- T3. For each, the quotient has H0 = Z, H2 = 0, H3 = Z, and H1 equal to the subgroup made abelian (computed
  separately from the multiplication table): nothing, Z2, Z3, Z4, Z5, Z6, Z2 x Z2, Z10, Z4, Z4, Z3, nothing,
  in order of size. So the quotient by the whole group has the homology of the 3-sphere without being one
  (Poincare's homology sphere).
- T4. The icosahedron with opposite points identified is the projective plane: 6 vertices, 15 edges,
  10 triangles; H0 = Z, H1 = Z2, H2 = 0.
- T5. Every polytope surface tested has mod-2 Betti numbers 1, 0, ..., 0, 1. Every antipodal quotient
  tested has all mod-2 Betti numbers equal to 1 (a real projective space).
- T6. Lie groups: the Betti numbers from stop 2's degrees add up to 2^rank, are symmetric, end in degree
  = dimension, and have b1 = b2 = 0, b3 = 1, for all 31 types. For A1 they equal the computed homology of
  the 3-sphere; and H1 of the quotient by the subgroup of order 2 equals stop 2's fundamental group of SO(3).
- T7. Flag manifolds and Grassmannians: the Betti numbers read from stops 5 and 6 are symmetric, vanish in
  odd degrees, and add up to the group order and to the binomial coefficient.

## Borrowed theorems

Homology of a quotient by a free action from the chain complex of orbits; H1 is the fundamental group made
abelian; Hopf's theorem for Lie groups; Schubert cells (flag manifolds, Grassmannians) and Poincare duality.
The identifications of T7 and of the names (lens space, projective space, Poincare sphere) are labels.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails.
