# data/symmetry: shared numbers and symmetry

Made by scripts/sharing_data.py. Predictions: docs/symmetry/sharing-predictions.md. Report: docs/symmetry/sharing-report.md.

- sharing_shapes.parquet: per shape (dimension 3 to 8, measured by at least 2 stops in the tables that measured both regular and
  non-regular shapes): dimension, regular flag, corners, symmetries fixing a corner, stops, stop pairs, share of pairs sharing a value
  (within), size-matched baseline, lift.
- sharing_checks.json: C1 and C2 (both failed); read: the tables used, the non-whole-only version, the raw comparison over every table,
  and which stop pairs share values.

## Which shapes make three fields agree (scripts/spectral_data.py, scripts/spectral_amendment.py)

Predictions and amendment: docs/symmetry/spectral-predictions.md. Report: docs/symmetry/spectral-report.md.
- spectral_shapes.parquet: per shape (373, dimension 3 to 8): corners, edges, degree, regular, single ring, lambda_2 (control), the coordinates'
  eigenvalue and residual, breathing quotient and residual (elasticity), smallest nonzero frequency of the spring network (mechanics, where computed).
- spectral_checks.json: D1-D3 (D1 and D3 failed, kept; D2 held). spectral_amendment.json: A1 (one-orbit rule) and A2 (mechanics on large simple shapes),
  both held. spectral_rule.parquet: the one-orbit rule per shape.

## Why simple shapes vibrate at lambda_2 (scripts/vibrations_data.py; docs/symmetry/vibrations-predictions.md; vibrations-report.md)

- vibrations_shapes.parquet: per shape (373): number of rings, dimension of the symmetric movement fields, residual of K - L x I on them,
  their eigenvalues and those eigenvalues' multiplicities in L, lambda_2; for simple shapes the corner floor gamma_min and the slowest vibration mu.
- vibrations_checks.json: V1-V3, all held.
