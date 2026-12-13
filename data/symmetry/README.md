# data/symmetry: shared numbers and symmetry

Made by scripts/sharing_data.py. Predictions: docs/symmetry/sharing-predictions.md. Report: docs/symmetry/sharing-report.md.

- sharing_shapes.parquet: per shape (dimension 3 to 8, measured by at least 2 stops in the tables that measured both regular and
  non-regular shapes): dimension, regular flag, corners, symmetries fixing a corner, stops, stop pairs, share of pairs sharing a value
  (within), size-matched baseline, lift.
- sharing_checks.json: C1 and C2 (both failed); read: the tables used, the non-whole-only version, the raw comparison over every table,
  and which stop pairs share values.
