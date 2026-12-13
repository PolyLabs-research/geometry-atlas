# Which shapes make three fields agree? Report

2026-12-13. Predictions: docs/symmetry/spectral-predictions.md (commit d21a02e, before any code); amendment 1 (commit 3212e27, after D1 and D3 failed, before A1-A2's code).
Data: data/symmetry/spectral_shapes.parquet, spectral_checks.json, spectral_amendment.json, spectral_rule.parquet.

## Result

3 of 5 held. D1 and D3 FAILED and are kept; D2 and the amendment's A1 and A2 held.

| | Check | Cases | Result |
|---|---|---|---|
| D1 | coordinates are Laplace eigenvectors for every single-ring shape and for no multi-ring shape | 373 | **FAILED (18)** |
| D2 | for single-ring shapes the coordinates' eigenvalue d a^2/(2R^2) is lambda_2 | 74 | held |
| D3 | control and elasticity agree (breathing = lambda_2) for every single-ring shape and no multi-ring shape | 373 | **FAILED (18)** |
| A1 | control = elasticity and eigen-coordinates exactly when the ringed nodes form one orbit under the ring-preserving diagram symmetries | 373 | held |
| A2 | large simple non-simplex shapes: smallest eigenvalue of R R^T = lambda_2 (less sure) | 31 | held |

Scope: all 373 shapes of dimension 3 to 8 in stop 1's catalogue with stored coordinates; every one has equal edges, equal corners and equal radii. lambda_2 by a sparse solver, checked against dense diagonalisation for every shape up to 400 corners (largest gap 1e-13).

## What failed and why

I predicted that control and elasticity agree for exactly the 74 single-ring shapes. All 74 do (23 regular, 51 not), but 18 more do as well: every one a two-ring shape whose rings sit symmetrically on the diagram (A_n rings at i and n + 1 - i; F4:1001, F4:0110; E6:100010, E6:010100). A diagram symmetry that swaps the two rings is a symmetry of the shape that fixes the corner, so the corner is again fixed in its own direction only. One ring was sufficient, not necessary.

## The rules that held

- Control and elasticity (and Laplace-eigenvector coordinates): exactly the shapes whose ringed nodes form one orbit under the ring-preserving diagram symmetries (A1, all 373, both directions). Counts: one orbit | not regular | several rings: 18, one orbit | not regular | single ring: 51, one orbit | regular | single ring: 23, several orbits | not regular | several rings: 281.
- Mechanics: among the 169 shapes computed densely, its smallest nonzero frequency equals lambda_2 for 46 shapes, all simple (as many edges at each corner as dimensions), never for a shape that is not simple, and not for the 6 simplices (value 1). Predicted for the 31 larger simple shapes, it held for every one (A2).
- All three fields agree for 12 shapes: cube (B3:100), dodecahedron (H3:100), tesseract (B4:1000), 4d-0008 (A4:0110), 4d-0026 (F4:0110), 120-cell (H4:1000), 5-cube (B5:10000), 6-cube (B6:100000), 6d-0016 (A6:001100), 7-cube (B7:1000000), 8-cube (B8:10000000), 8d-0022 (A8:00011000).

## What it says

The agreement between fields is not a property of regular shapes. It follows a symmetry condition (each corner fixed in its own direction only) for control and elasticity, and a combinatorial one (simple, not a simplex) for mechanics. 69 of the 92 shapes where control and elasticity agree are not regular.

## Limits

1. Shapes with stored coordinates only (up to 4,480 corners); dimensions 3 to 8.
2. The orbit rule's derivation and the mechanics pattern are mine; Winter's theorem (edge-transitive polytopes are drawn by their second eigenvalue) is from memory.
3. Mechanics for the 19 large non-simple shapes where control and elasticity agree was not computed; by the pattern it would not agree, but that is not tested.

## Reproduce

    uv run python scripts/spectral_data.py        # about a minute
    uv run python scripts/spectral_amendment.py   # under a minute
