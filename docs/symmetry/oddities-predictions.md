# Two structural oddities of the ladder: predictions

2026-12-14. Michael chose four directions in order; this is the third, "the two structural oddities". Written before any code for
this step was run.

## The two oddities (from stage 5, docs/symmetry/ladder5-report.md)

1. **6d-0079, E6 ringed at 1, 2 and 5 (E6:110010).** An 81-dimensional representation occurs five times on the corners, at layers
   6, 7, 8, 8 and 9. One of its five vibrations is an eigenvector of every edge-kind Laplacian L₁, L₂, L₅ at once, and has no energy
   in layer 9.
2. **4d-0027, F4 ringed at 1 and 3 (F4:1010).** Two eigenspaces of dimensions 16 and 30 stay degenerate under every weighting of
   the two edge kinds.

Neither is forced by W ⋊ H_R. A representation occurring once makes each L_i a scalar on it, but two different representations
sharing both scalars, or one copy among five being a joint eigenvector, needs a reason.

## The hypothesis

**Hidden symmetry.** The edge-coloured graph (edges labelled by kind) has automorphisms beyond W ⋊ H_R. These are combinatorial,
not isometries of the polytope. They commute with every L_i.
- In F4:1010 they merge the 16- and 30-dimensional pieces into one irreducible representation of the larger group.
- In E6:110010 they split the 81-dimensional representation's five copies, leaving one copy alone; that copy is then a joint
  eigenvector.

## What will be computed

- **The automorphism group of each edge-coloured graph.** By colour refinement and backtracking, written for this step: the order
  of the stabilizer of one corner, and so |Aut| = corners × |stabilizer|, the graphs being vertex-transitive.
- **Controls.** The same for shapes whose groups are known: the 24-cell (1,152), the 600-cell (14,400), the truncated
  icosahedron (120) and the omnitruncated 24-cell (1,152 with its edges coloured).
- **If extra automorphisms exist:**
  - in F4:1010, the 46-dimensional space spanned by the two eigenspaces, and whether it is irreducible under the group generated
    by W and the extra automorphisms. Tested by whether its commutant restricted to the space is one-dimensional;
  - in E6:110010, the joint eigenvector, and whether the extra automorphisms fix its line.

## Predictions

**Q0 (control).** The automorphism groups of the four control graphs have orders 1,152, 14,400, 120 and 1,152.

**Q1 (F4:1010).** The edge-coloured graph has more than 1,152 automorphisms. The degenerate 46-dimensional space is invariant
under them and is irreducible for the group they generate with W.

**Q2 (E6:110010).** The edge-coloured graph has more than 51,840 automorphisms. The joint eigenvector spans a line invariant under
the whole automorphism group.

If Q1 or Q2 fails because there are no extra automorphisms, the oddity is open. The report will say what algebraic coincidence
(in the Hecke algebra of W on the corners) it comes down to, without claiming an explanation.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
