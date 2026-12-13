# Do less symmetric shapes share fewer numbers across fields? Report

2026-12-13. Predictions: docs/symmetry/sharing-predictions.md (commit 8bf3e7f, before any code). No amendment.
Data: data/symmetry/sharing_shapes.parquet, sharing_checks.json.

## Result

0 of 2 held. Both checks FAILED and are kept.

- C1 FAILED: mean lift -0.0028 for the 23 regular shapes against +0.0086 for the 166 non-regular ones; difference -0.0114, one-sided permutation p = 0.57.
- C2 FAILED: Spearman correlation between the symmetries fixing a corner and the lift -0.045, p = 0.93.

In the fair comparison, regular shapes do not share more numbers across fields than less symmetric shapes of similar size.

## By dimension (within = share of stop pairs sharing a value; baseline = the same with size-matched other shapes)

| dim | regular: shapes, within, baseline, lift | non-regular: shapes, within, baseline, lift |
|---|---|---|
| 3 | 5, 0.181, 0.196, -0.016 | 11, 0.126, 0.137, -0.011 |
| 4 | 6, 0.057, 0.045, +0.012 | 32, 0.031, 0.012, +0.019 |
| 5 | 3, 0.167, 0.106, +0.061 | 45, 0.022, 0.037, -0.015 |
| 6 | 3, 0.111, 0.125, -0.014 | 35, 0.057, 0.028, +0.030 |
| 7 | 3, 0.111, 0.153, -0.042 | 25, 0.040, 0.052, -0.012 |
| 8 | 3, 0.111, 0.136, -0.025 | 18, 0.056, 0.007, +0.048 |

Regular shapes share values more often in raw terms in most dimensions, but their size-matched baselines are as high: their values are small whole numbers, which match by chance. Once that is subtracted, neither kind shares more than chance.

## What was compared

The coverage scan before the predictions found 16 tables measuring both kinds; after the registered exclusions 14 remained (the two tour tables held only tour lengths). Stops 20, 21, 23, 48, 49, 50, 55, 56, 57: compsci/automorphisms (stop 50: 11 regular, 11 non-regular); compsci/hamiltonian_counts (stop 50: 8 regular, 2 non-regular); compsci/hulls (stop 50: 5 regular, 11 non-regular); diffgeo/hopf_polytopes (stop 21: 4 regular, 1 non-regular); elasticity/frames (stop 48: 23 regular, 131 non-regular); globalanalysis/angle_defects (stop 20: 5 regular, 11 non-regular); globalanalysis/morse_polytopes (stop 20: 14 regular, 69 non-regular); logic/colourings (stop 56: 21 regular, 11 non-regular); oprog/diameters (stop 49: 23 regular, 350 non-regular); oprog/flows (stop 49: 23 regular, 263 non-regular); oprog/vertex_cover (stop 49: 23 regular, 200 non-regular); order/face_lattices (stop 57: 14 regular, 11 non-regular); relativity/regge (stop 23: 6 regular, 32 non-regular); transforms/shadows (stop 55: 5 regular, 11 non-regular). Their columns are mostly whole-number graph and polytope counts (diameters, flows, rigidity, colourings, automorphisms).

## Read, not predicted

- Every table, not only the shared ones (an unfair comparison): regular shapes were measured by 17.9 stops on average and share a value in 27% of their stop pairs (lift +0.106); non-regular shapes by 2.9 stops, 4.5% (lift -0.002). The hub pattern is real in the atlas as built, but it comes from which questions were asked of which shapes: most questions were asked of the regular shapes only.
- Non-whole values only: no coincidence at all in either kind in the shared tables, so there is nothing to compare (the correlation is undefined; the script's p-value for it is an artefact and is not a result).
- Stop pairs that share values (shape counts): 48-49 non-regular: 11, 20-50 non-regular: 8, 49-56 regular: 8, 20-50 regular: 5, 49-56 non-regular: 5, 21-49 regular: 4, 50-56 non-regular: 4, 20-49 non-regular: 3, 21-56 regular: 3, 48-50 regular: 3.

## What it cannot show

1. The shared tables ask generic counting questions. The cross-field coincidences found among the hub shapes (the same smallest vibration in control, mechanics and elasticity) come from spectral questions that were asked of the regular shapes only, so this test cannot see that kind of sharing.
2. Non-regular shapes were measured by 2.7 stops on average in the shared tables (regular: 5.3), so each lift rests on few pairs.
3. Matching values at 6 significant figures cannot tell a real identity from a coincidence; the size-matched baseline handles chance only on average.

## Reproduce

    uv run python scripts/sharing_data.py   # a few seconds
