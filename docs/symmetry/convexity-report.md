# Why the slowest symmetric drawing stays convex without mirrors: report

2026-12-13. Predictions: docs/symmetry/convexity-predictions.md (commit 61c057e, before any code; amendment 1 commit 0f40dd3 and
amendment 2 commit 59de68e, each before its code).
- Data: data/symmetry/convexity_checks.json (rerun after the K4 fix), convexity_checks_firstrun.json (first run, kept),
  convexity_groups.parquet, convexity_amendment.json, convexity_amendment2.json, convexity_logmap.parquet.
- Scripts: scripts/convexity_data.py, convexity_amendment.py, convexity_amendment2.py.

## Result

| | Check | Cases | Result |
|---|---|---|---|
| K1 | lemma: projecting a fundamental weight onto the span of others gives nonnegative coefficients (all 23 groups, rank 3-8, every subset) | 23 groups | held (worst -4e-15) |
| K2 | omnisnub algebra: the slowest symmetric drawing lies strictly inside the chamber | 50,600 weightings | FAILED: 8 on the wall |
| K3 | omnisnub orbits (ranks 3-5): drawing inside the chamber and exactly the shape's network; reflected seed differs | 53 weightings | held |
| K4 | 2-dimensional field spaces: drawings stay on the single-kind arc, and the arc is convex | 2 shapes | first run FAILED (bug), rerun held |
| K5 | Catalans: every edge acute, and per-kind scalars positive | 11 | FAILED as worded |
| K6 | random T_h orbit: convex copy at every weighting | 200 | held |
| KA1 | grand antiprism leaves the convex range at its arc end | 4 | FAILED (premised on the K4 bug) |
| KA3 | Catalans: edges between different corner kinds are acute | 11 | held (at most 70.5 degrees) |
| KB1 | grand antiprism: the convex range is exactly the arc between its two directional kinds | 102 directions | held |
| KB2 | log-scale weight map (ratios to 1 : 10^6): every drawing a convex copy, by exact hulls | 2,401 | held |

The failures, as they are:
- K2: all 8 failures are among the 200 trials per group where some pair weights were 1e-6 (trials 2035-2175). There the drawing
  sits on a wall of the chamber (margin 5e-16 to 9e-13), not inside. All 46,000 ordinary trials were strictly inside, and all
  50,600 were in the closed chamber. The theorem promises the closed chamber; strict interior needs every pair weighted. Control:
  the fastest symmetric drawing was outside the chamber in all 50,600 trials.
- K4, first run: it reported the grand antiprism's arc as 70.6 degrees wide, wider than its 45-degree convex range. The cause was a
  bug in the check. One edge kind (the zigzag edges inside the rings) acts on the plane of fields as exactly 0.763932 x the
  identity (3 - sqrt5), so it has no direction. The code took the eigensolver's arbitrary 90 degrees for it. Fixed (a kind whose
  block is a multiple of the identity contributes no direction) and rerun: arc 45.00 degrees = the convex range. Both runs are
  kept.
- KA1 was built on that bug and failed: the drawing never moves toward the phantom end.
- K5: my condition was too strong. Two Catalan solids have edges of 109.5 and 90.0 degrees, but these lie within one kind of corner
  and only touch the diagonal. Edges between kinds are all acute (KA3), and per-kind scalars were positive in all 5,500 weightings.

## The answer, in plain terms

The slowest symmetric drawing is always a mixture, with positive amounts, of extreme drawings that sit on the boundary of the
shape's type. A positive mixture of boundary drawings lies inside, so the drawing never leaves the type. Mirrors are one way to get
the positive mixture, not the only one. Three mechanisms showed it:

1. Orbits of rotation groups (omnisnubs; all the mirror-free orbits we tested in 3D-5D).
   - Each kind of edge turns the plane of two mirror normals. On symmetric movements the network becomes "constant minus a
     positive sum of projections onto the chamber's faces", so the slowest drawing is the top eigenvector of that sum.
   - Each projection keeps the chamber inside itself (K1). This is the regression lemma: read the mirrors' Gram matrix as the
     precision matrix of a Gaussian; its off-diagonal entries are never positive, so regression coefficients are never negative.
   - Perron-Frobenius for cones then keeps the drawing in the chamber for any positive weights (K2), and a drawing in the chamber
     has the shape's network (K3).
   - In 3D the faces are single rays and the lemma just says that the chamber's corner directions meet at acute angles.
2. Two-dimensional field spaces (grand antiprism, snub 24-cell). Any weighting's drawing is a positive mix of the single-kind
   drawings (in doubled angles), and the single-kind drawings sit exactly at the two ends of the convex range (KB1):
   - With only the pentagon edges, the grand antiprism's drawing collapses every pentagon to a point (20 distinct points).
   - With only the edges joining the rings, it gains symmetry (800 instead of 400).
   - The zigzag edges act the same in every direction and cannot steer the drawing at all.

   So every positive weighting gives a convex copy (KB2: 2,401 of 2,401, ratios to 1 : 1,000,000).
3. Corners not all alike (Catalan solids). Each kind of corner moves along its own axis, and kinds pull on each other through the
   cosines of the edges between them. Those edges are all acute (KA3), so Perron-Frobenius keeps every kind's factor positive at
   every weighting (5,500 of 5,500).

The T_h orbits (mirrors and rotations mixed) were convex at all 200 weightings, but I have no argument for them.

What this leaves from open-report: the slowest symmetric drawing is convex at every positive weighting for every shape here. So
"convex drawing implies P" is false (the grand antiprism's ring-against-ring pattern still wins when its joining edges are
starved). "P implies a convex drawing" never met a non-convex drawing to test it against.

## Fact and assumption

- Facts, computed here: everything in the table.
- Imported from memory, not checked against a source today:
  - the regression lemma's justification: "attractive" Gaussians, i.e. multivariate total positivity, whose regression
    coefficients are nonnegative, a property that survives taking marginals (Karlin and Rinott);
  - the Krein-Rutman theorem.

  K1 checks the lemma directly on every subset of every group, so the conclusion does not rest on the citation.
- Not proved: that every point of the open chamber gives an omnisnub with the same network (K3 checks it at 53 weightings, ranks 3
  to 5). That the single-kind drawings always sit at the ends of the convex range is seen in two shapes, not argued.

## Limits

1. The omnisnub theorem covers orbits of rotation subgroups of Coxeter groups with a generic seed. The snub cube and snub
   dodecahedron are among them, the grand antiprism and snub 24-cell are not (they use mechanism 2), and the T_h orbits use none.
2. Ranks 6-8 were tested only as linear algebra (K2), not as hulls.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/convexity_data.py        # about 1.5 minutes
    OMP_NUM_THREADS=1 uv run python scripts/convexity_amendment.py   # under a minute
    OMP_NUM_THREADS=1 uv run python scripts/convexity_amendment2.py  # about 4 minutes
