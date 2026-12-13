# Izmestiev's matrix in dimensions 5 to 8: predictions before any code

2026-12-13. Michael: "2 and 3 first" (3 = extend the Izmestiev checks to 5D and up). Written and committed before
scripts/izmestiev_high.py exists.

## What is tested

beyond-report checked the argument's last step in 3D and 4D only, on 56 shapes:
- Izmestiev's matrix has one positive eigenvalue and corank d (B3);
- for the slowest symmetric drawing R* it is lambda_2 I - L up to scale (B4a);
- for the uniform shape it is so exactly when the one-orbit rule holds (B4b).

Here the same is tested on all 317 catalogue shapes of dimension 5 to 8 (58, 104, 90, 65).

## Method (local, by symmetry)

Every shape is vertex-transitive, so the matrix is determined at one corner v:
- The facets through v are the facets of the cone spanned by v's edge directions.
- The facets through an edge vu are those cone facets that contain the direction of u.
- The polar face of the edge is the convex hull of the points (facet normal) / (facet offset) over those facets. Its
  (d-2)-volume, divided by |x_v| |x_u| sin(angle), is the edge weight.
- The diagonal comes from balance: the sum of w_vu x_u plus M_vv x_v must vanish.

The other rows follow by symmetry. So M = M_vv I + (weighted adjacency), and its eigenvalues are M_vv plus those of the weighted
adjacency. The top d + 3 of those come from a sparse solver.

## Checks, with the expected result (each holds only if every case holds)

- I1 (control). The local method reproduces the global, all-facets method of beyond_data.py on the 56 shapes of dimension 3 and 4,
  for the uniform shape and for R*: every edge weight to relative 1e-9.
- I2 (Izmestiev's theorem in high dimensions). For all 317 shapes, uniform and R*:
  - the balance residual is below 1e-9;
  - the weighted adjacency's top eigenvalue is above -M_vv;
  - the next d eigenvalues equal -M_vv (relative 1e-8), and the (d+2)-th is below it.

  That is one positive eigenvalue and corank exactly d.
- I3 (the derivation's step 3). For all 317, R*'s edge weights are all equal (relative spread below 1e-8) and
  M_vv / w = lambda_2 - degree (relative 1e-8). So Izmestiev's matrix of R* is lambda_2 I - L up to scale.
- I4 (one-orbit rule). For all 317, the uniform shape's edge weights are all equal exactly when the one-orbit rule holds
  (data/symmetry/spectral_rule.parquet).

## Read, not predicted

- Running time and the sizes involved: facets through a corner, points per polar face.
- How unequal the uniform shapes' weights are, by dimension.

## Amendment 1 (written after the first run, before the rerun)

First run: I1, I3 and I4 held (I3: all 317 drawings have equal weights and the right diagonal). I2 failed on 247 of 634 cases.
Every failure was in counting the d-fold zero eigenvalue; balance, within-kind spread and the positive top eigenvalue were right
in all 634. Two implementation errors caused it:
- for the simplices (d + 1 corners) the code computed one eigenvalue too few;
- for large matrices the sparse solver returned fewer copies of the repeated eigenvalue than exist.

I2 is rerun with a test that has no repeated eigenvalue to count:
- M times the constant vector is (M_vv + weighted degree) times it, and that number is positive;
- M kills the d coordinate functions (the balance residual already measured);
- the largest eigenvalue of M on the space orthogonal to the constant vector and the coordinate functions is strictly negative
  (below -1e-8 of the scale).

Together these give one positive eigenvalue and corank exactly d. Both runs are kept.
