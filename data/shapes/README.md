# data/shapes: the hub shapes

Made by scripts/shapes_data.py (and the page by scripts/shapes_page.py) from files already in the repository.
Predictions and amendment 1: docs/shapes/predictions.md. Page: docs/shapes/hub-shapes.html.

The 27 shapes: the 23 regular polytopes of dimensions 3 to 8 in stop 1's catalogue, E8's 240-corner shape
(8d-0011, Gosset 4_21), and the permutohedra of 4, 5, 6 things (3d-0009, 4d-0019, 5d-0045).

- passport.parquet: every numeric value any stop stored for one of the 27 (shape, via, stop, area, table, row, context,
  quantity, kind, value). `via` says how the row was matched: by stop 1's shape id, by the shape's name, or (for 8d-0011)
  by the name E8 in a lattice, group, algebra or singularity column. Run times and row numbers are left out.
- shapes.parquet: one row per shape: group and construction used for the picture, symmetries, flags (regular only),
  corner graph (degree, diameter, distinct Laplace eigenvalues, smallest nonzero eigenvalue and its multiplicity),
  lambda = d a^2/(2R^2) and how far the coordinates miss L X = lambda X; stops, tables and values in the passport.
- recurring.parquet: values (6 significant figures) that two or more stops stored for the same shape (three or more for
  whole numbers), from tables with one row for the shape, with copy, bound and check columns left out by name.
  Read from the data, not predicted.
- checks.json: S1 to S4 with every row. All four held.
- pictures.json: corner coordinates (scaled to radius 1), edges, and an orthonormal basis whose first columns are the
  eigenplanes of the group's Coxeter element (the first two = the Coxeter plane).

Reproduce: `uv run python scripts/shapes_data.py && uv run python scripts/shapes_page.py` (a few seconds, one process).

## Relations (scripts/relations_data.py; predictions docs/shapes/relations-predictions.md; report docs/shapes/relations-report.md)

- relations.json: 31 shapes (the 27 plus the 3-, 4-, 5-, 6-gon) with coordinates and Coxeter-plane bases; every link
  (facet from stop 1, dual by the reversed symbol, corners inside by search) with the corner indices for drawing one
  shape inside the other; and every corners-inside search with its outcome and steps.
- relations_checks.json: D1, F1, C1-C5. 5 of 7 held; C2 and C3 failed (kept).
- Page: docs/shapes/shape-explorer.html (scripts/explorer_page.py, scripts/explorer_template.html).

Reproduce: `uv run python scripts/relations_data.py && uv run python scripts/explorer_page.py` (about 75 seconds, one process).
