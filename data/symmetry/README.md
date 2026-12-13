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

## The slowest vibration outside the catalogue (scripts/beyond_data.py; docs/symmetry/beyond-predictions.md; beyond-report.md)

- beyond_catalogue.parquet: per catalogue shape (373): rings, edge kinds, lambda_2, smallest symmetric eigenvalue and its gap, the slowest
  symmetric drawing's ring weights (positive flag, max/min ratio), uniqueness count u, one-orbit rule, two-parts result; for 3D and 4D shapes
  Izmestiev's matrix of the uniform shape (X) and of the drawing (R): balance residual, inertia [positive, zero, negative], proportionality
  error against lambda_2 I - L.
- beyond_shapes.parquet: per shape outside it (247 rows; families A no mirrors needed, B products, C Catalan solids, D corners of regular
  shapes linked at one distance, disconnected classes listed without spectra): group order found and expected, edges, corner kinds, fixed
  dimensions, symmetric dimension, split (commutant dimension), edge kinds, lambda_2 and multiplicity, symmetric eigenvalues, P, u, the
  drawing's status (same network / different network / flat / tie) and scalars, Izmestiev results, two-parts counts; for D the link angle,
  links per corner, obtuse rule and the coordinates' eigenvalue.
- beyond_checks.json: B1-B10, C1-C4 (C3 failed, kept), the prism and antiprism Izmestiev ratios at three heights, the twisted control and the
  generic-code control per 3D shape.
