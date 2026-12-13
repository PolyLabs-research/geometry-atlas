# Why the slowest symmetric drawing stays convex without mirrors: predictions before any code

2026-12-13. Michael: "2 and 3 first" (2 = chase why the slowest symmetric drawing is always convex, even without mirrors). Written
and committed before scripts/convexity_data.py exists.

## Where we are

- With mirrors, Perron-Frobenius proves the slowest symmetric drawing is a convex copy for any positive edge weights
  (beyond-report).
- Without mirrors it was a convex copy in every case computed: all 56 mirror-free shapes at plain weights, and 771 of 771 weighted
  checks (open-report). I had no reason for this.

Looked at before writing (structure only):
- A random T_h orbit's corner has 4 neighbours, reached by 2 reflections and by a 120-degree rotation and its inverse.
- A random orbit of the rotation group of A5 has 14 neighbours: 8 by 120-degree turns and 6 by half-turns, the turns s_i s_j of all
  10 pairs of mirrors. This matches ranks 3 and 4 (beyond-report: degrees 5 and 9).

## My derivation: a Perron-Frobenius without mirrors

Omnisnub = the convex hull of the orbit of a point x0 in the open chamber C of a finite irreducible Coxeter group W, under its
rotation subgroup. Notation:
- n_i are the mirror normals bounding C, and omega_i the fundamental weights, so C is the cone of the omega_i.
- Each edge joins x0 to s_i s_j x0, a turn by 2pi/m_ij in the plane of n_i and n_j.

1. The stabilizer is trivial, so symmetric fields are given by any seed value b. The weighted network acts on b as
   T = sum over pairs of c_ij P_ij, where
   - c_ij = w_ij x (neighbours of that kind) x (1 - cos(2pi/m_ij)) > 0;
   - P_ij is the projection onto the plane of n_i and n_j.
2. P_ij = I - Q_ij, where Q_ij is the projection onto the span of the other fundamental weights, a face of C. So the slowest
   symmetric drawing is the top eigenvector of N = sum of c_ij Q_ij.
3. Lemma: the projection onto the span of any set K of fundamental weights maps each omega_i into the cone of those weights
   (nonnegative coefficients). Why:
   - The mirrors' Gram matrix has no positive off-diagonal entries. Read it as the precision matrix of a Gaussian; the weights'
     Gram matrix is then its covariance.
   - The coefficients are the regression coefficients of variable i on the set K.
   - In such an "attractive" (totally positive) Gaussian those coefficients are never negative, and this survives taking marginals.
4. So N maps C into itself, and by Perron-Frobenius for cones (Krein-Rutman) its top eigenvector lies in C. With positive
   coefficients it lies inside C. The slowest drawing is then an omnisnub from the same chamber, for any positive weights: a
   convex copy, provided the network is the same throughout the open chamber.

In 3D the faces are single rays, and step 3 just says that the fundamental weights meet at acute angles.

## Two other mirror-free mechanisms (my derivations)

- Two-dimensional field spaces (grand antiprism, snub 24-cell). Each kind of edge acts on the plane of fields as a 2 x 2 matrix,
  and a positive combination of them has its slowest direction between the slowest directions of the single kinds (measured in
  doubled angles). So every weighting's drawing lies on the arc between the single-kind drawings. It is convex for all weightings
  when that arc stays inside the range of convex copies.
- Corners whose fixed space is their own axis (11 Catalan solids). The table that moves each kind of corner radially has
  off-diagonal entries equal to minus (weight x cosine of the angle an edge subtends at the centre). If every edge subtends less
  than 90 degrees, Perron-Frobenius makes every kind's scalar positive, whatever the weights.

## Checks, with the expected result (each holds only if every case holds)

- K1 (the lemma; a finite check). Groups: every finite irreducible Coxeter group of rank 3 to 8 in data/coxeter/groups.parquet
  (A3-A8, B3-B8, D4-D8, E6-E8, F4, H3, H4). For every subset K of nodes and every node i outside it, the coefficients of the
  projection of omega_i onto the span of {omega_k : k in K} are >= -1e-12.
  - Control: the same computation on random positive-definite matrices with some positive off-diagonal entries finds negative
    coefficients.
- K2 (the theorem's consequence; linear algebra). For each of those groups, 2,000 random weightings (c_ij log-uniform from 1e-3 to
  1e3) and 200 with random pairs set to 1e-6. The top eigenvector of N, signed to a positive sum, has every <b, n_i> > 0.
  - Control: the fastest symmetric drawing (top eigenvector of T) leaves C in some samples.
- K3 (from the chamber to the network). Omnisnub orbits of A3, B3, H3, A4, D4 and A5, with 10 random weightings each (3 for A5).
  The drawing has exactly the shape's network (exact hull edges).
  - Control: reflecting the drawing's seed across one wall of C gives a different network.
- K4 (the arc rule). Grand antiprism (3 edge kinds) and snub 24-cell (2 kinds), 2,000 random weightings each:
  - every drawing's direction lies in the arc between the single-kind drawings (sure: 2 x 2 algebra);
  - that arc lies inside the range of convex copies, found by exact hulls at 360 directions (less sure).
- K5 (acute edges). For the 11 Catalan solids whose corners have 1-dimensional fixed spaces:
  - every edge subtends less than 90 degrees at the centre (less sure);
  - for 500 random weightings each, every kind's scalar is positive.
- K6 (no argument; less sure). Random T_h orbits: the drawing is a convex copy at 200 random weightings.

## Read, not predicted

- Whether the coefficients in K1 are strictly positive.
- How close the drawings come to the walls of C (the smallest <b, n_i>/|b|).
- The arcs' positions.
- Why T_h behaves as it does.

## Amendment 1 (written after the first run, before its code)

First run: K1, K3 and K6 held. Three checks failed:
- K2 failed in 8 of 50,600 trials, all among the 200 per group with some weights at 1e-6. There the drawing sits on a wall of C
  (margin about 1e-15), not inside. All 46,000 ordinary trials were strictly inside. The theorem gives the closed chamber; strict
  interior needs every pair weighted.
- K4 failed for the grand antiprism. The drawings of all positive weightings fill the arc from 20.4 to 91.1 degrees, but convex
  copies occupy only about 20.5 to 65 degrees. (For the snub 24-cell the arc is exactly the convex range, 30 degrees.)
- K5 failed as worded. Two Catalan solids have edges at 90 degrees or more (triakis tetrahedron 109.5, triakis octahedron 90.0),
  yet no weighting gave a sign change. My condition was too strong: only edges between different kinds of corner enter the
  off-diagonal entries; edges within one kind touch only the diagonal.

New checks:
- KA1 (sure, from the arc algebra and the first run's range). Grand antiprism: find the single kind whose drawing sits at the
  91.1-degree end. Along w = e_k + eps (1,1,1), eps = 1e-1, 1e-2, 1e-3, 1e-4, the drawing's angle moves toward 91.1 degrees. Once
  past the convex range it is not a convex copy (exact hulls), so "the slowest symmetric drawing is always convex" is false here.
- KA2 (read, not predicted). At those weightings, does the symmetric pattern still give lambda_2 (P), with a non-convex drawing?
  This tests "P implies a convex drawing", which open-report never met.
- KA3 (sure-ish). For all 11 Catalan solids of K5, every edge between two different kinds of corner subtends less than 90 degrees
  at the centre. This is the condition the Perron-Frobenius argument actually needs.

## Amendment 2 (written after amendment 1's run, before its code)

Amendment 1's run:
- KA3 held: edges between different corner kinds are acute in all 11 Catalan solids (at most 70.5 degrees). The obtuse edges lie
  within a kind.
- KA1 failed. With weight on kind 0, the drawing stayed at 25.84 degrees at every eps instead of moving to 91.1. The cause is a bug
  in K4, not geometry. Kind 0's 2 x 2 block is exactly 0.763932 x the identity (3 - sqrt5), so it has no preferred direction.
  K4's code still took the eigensolver's arbitrary direction for it (90 degrees), which widened the arc. Without kind 0, the arc
  runs between the other two kinds' drawings, 20.43 and 65.43 degrees. That is essentially the convex range found at 0.25-degree
  steps (20.50 to 65.25).

So K4 is rerun with that bug fixed (a kind whose block is a multiple of the identity contributes no direction), and both first-run
results are kept in the report. New checks:
- KB1 (sure-ish). The grand antiprism's convex range is the arc between its two directional kinds' drawings. Exact hulls every
  0.02 degrees within 0.5 degrees of each end: directions inside the arc are convex copies, directions outside are not
  (allowing the one step that holds the end itself).
- KB2 (sure-ish). On amendment 1's log-scale weight map (2,401 weightings, ratios up to 1 : 1,000,000), exact hulls find every
  drawing a convex copy. So the 886 "non-convex" there were range-classification artefacts at the 0.25-degree ends, and P never
  holds with a non-convex drawing on that map.
- KB3 (read). What the single-kind drawings are, the arc's two ends: number of distinct points and symmetries.
