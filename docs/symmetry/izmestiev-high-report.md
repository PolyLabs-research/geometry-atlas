# Izmestiev's matrix in dimensions 5 to 8: report

2026-12-13. Predictions: docs/symmetry/izmestiev-high-predictions.md (commit 2d940ab, before any code; amendment 1 commit 4af4416,
before the rerun). Data: data/symmetry/izmestiev_high.parquet and izmestiev_high_checks.json (rerun);
izmestiev_high_firstrun.parquet and _checks_firstrun.json (first run, kept). Script: scripts/izmestiev_high.py.

## Result

4 of 4 held after amendment 1. The first run's I2 failed on 247 of 634 cases because of how it counted eigenvalues (below).

| | Check | Cases | Result |
|---|---|---|---|
| I1 | the local method (one corner, by symmetry) reproduces the all-facets method on the 56 shapes of dimension 3 and 4 | 112 | held (worst 3.3e-13) |
| I2 | dimensions 5-8, uniform shape and slowest drawing: balance, one positive eigenvalue, corank exactly d | 634 | first run FAILED (counting), rerun held |
| I3 | dimensions 5-8: the slowest drawing's Izmestiev matrix is lambda_2 I - L (all edge weights equal, diagonal/weight = lambda_2 - degree) | 317 | held (1.5e-12, 2.6e-14) |
| I4 | dimensions 5-8: the uniform shape's weights are all equal exactly when the one-orbit rule holds | 317 | held |

The first run's I2: every failure was in counting the d-fold zero eigenvalue. Balance, within-kind spread and the positive top
eigenvalue were right in all 634. For the simplices the code computed one eigenvalue too few, and for large matrices the sparse
solver returned fewer copies of the repeated eigenvalue than exist. The rerun (registered first) avoids counting:
- the constant vector gives the one positive eigenvalue;
- the d coordinate functions are killed (residual at most 1.6e-14 over every corner);
- the largest eigenvalue on everything orthogonal to those is at most -0.010 of the scale in every case.

## What it means

The derivation's last step now holds in every dimension of the catalogue, 3 to 8: 373 shapes. Izmestiev's matrix of the slowest
symmetric drawing is exactly the plain network's matrix (lambda_2 I - L, up to scale). Izmestiev's theorem (one positive eigenvalue,
corank d) is confirmed on all of them, for the uniform shapes and for the drawings. So in every catalogue shape, every vibration
other than the symmetric one is faster, and lambda_2 holds exactly one copy of the shape's pattern, by the three-step argument and
not only by direct computation.

For the uniform shapes themselves, the weights are equal only for the 70 one-orbit-rule shapes. Elsewhere they are far from equal:
the median ratio of the largest to the smallest edge weight is 2.3 in 5D, 2.5 in 6D, 2.9 in 7D and 3.2 in 8D, and the largest is
12.5.

## Read, not predicted

- Sizes. Up to 702 facets meet at one corner, and an edge's polar face has up to 99 corners (a 6-dimensional polytope for the 8D
  shapes). The largest shape has 4,480 corners, the highest degree is 64.
- The run takes 39 seconds, because everything is done at one corner and spread by symmetry.

## Fact and assumption

- Facts, computed here: everything above.
- The local method relies on two things:
  - the shapes are vertex-transitive, so one corner determines every row (true for every catalogue shape);
  - the facets through a corner are those of the cone of its edge directions (true for convex polytopes).

  I1 confirms it against the all-facets method where both can be run.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/izmestiev_high.py   # about 40 seconds
