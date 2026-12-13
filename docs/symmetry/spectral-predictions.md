# Which shapes make three fields agree? Predictions before any code

2026-12-13. Michael: "Go for it", after the failed sharing test (docs/symmetry/sharing-report.md), on my proposal: compute the
three spectral quantities for the non-regular shapes too; I predicted the line falls at single-ring against multi-ring shapes,
not at regular against non-regular. Written and committed before scripts/spectral_data.py exists.

## The three quantities, as the stops defined them

- Control (stop 41): the consensus decay rate on the corner graph = lambda_2, the smallest nonzero eigenvalue of its Laplace matrix.
- Elasticity (stop 48): the breathing frequency squared = the Rayleigh quotient of the stiffness matrix K of unit springs on the
  edges (K = R^T R, R the rigidity matrix) for the displacement that moves every corner outward by the same amount.
- Mechanics (stop 28): the smallest nonzero eigenvalue of the same K.

Shapes: the 373 shapes of dimension 3 to 8 in stop 1's catalogue with stored coordinates. Single-ring: some construction in stop
1's table rings exactly one node (74 shapes, 23 of them regular); multi-ring: the other 299.

Derivation (mine). For these shapes every corner has the same number d of edges of the same length a and lies at the same
distance R from the centre. The breathing quotient is then d a^2 / (2 R^2), and so is the Laplace Rayleigh quotient of the
coordinate functions; the latter is at least lambda_2, with equality exactly when the coordinates lie in the lambda_2 eigenspace.
A corner of a single-ring shape is fixed by the n - 1 mirrors of its unringed nodes, which fix only the line through it, so its
neighbours sum along it and the coordinates are eigenvectors (as in docs/shapes, amendment 1, now for every single-ring shape).

## Checks, with the expected result

D1. Coordinates are eigenvectors of the Laplace matrix (relative residual below 1e-9) for every single-ring shape, and for none of
the multi-ring shapes (the second half less sure).

D2. For every single-ring shape the coordinates' eigenvalue d a^2/(2 R^2) is lambda_2 (relative 1e-6). From memory, Winter:
edge-transitive polytopes are drawn by their second eigenvalue; less sure.

D3. The main one. Control and elasticity agree (breathing quotient = lambda_2, relative 1e-6) for every single-ring shape and for
no multi-ring shape. So among the non-regular shapes exactly the 51 single-ring ones agree: the line is single-ring, not regular.

Each holds only if every case holds.

## Not predicted, read

Mechanics (smallest nonzero frequency of K, computed where 8 x corners <= 3,000 or dimension x corners <= 3,000) against lambda_2, by
kind; how far the breathing quotient sits above lambda_2 for multi-ring shapes; a dense cross-check of lambda_2 for small shapes.
