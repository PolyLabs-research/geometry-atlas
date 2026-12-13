# The slowest drawing page: report

2026-12-13. Predictions: docs/symmetry/drawings-predictions.md (commit b7875be, before any code). Page: docs/symmetry/slowest-drawing.html
(also on the tailnet preview). Data: data/symmetry/drawings.json. Scripts: scripts/drawings_data.py, drawings_page.py, drawings_template.html.

## Result

3 of 3 held.

| | Check | Cases | Result |
|---|---|---|---|
| G1 | star networks (icosahedron at the 2nd distance, dodecahedron at the 4th, {5/2}, {7/2}, {7/3}): lambda_2 draws the convex twin, edges exactly the star's links, all equal | 5 | held (edge spread below 1e-15) |
| G2 | the page's lambda_2, P and drawing status agree with the earlier data | 32 | held |
| G3 | every catalogue shape's drawing has ring weights of one sign | 16 | held |

A first run reported "not convex" for the three star polygons and "folds faces" for nine catalogue shapes. The cause was two edge lists
compared row by row in different orders (one sorted by the linear program, one in construction order). The sets were equal. Sorting
both the same way fixed it before the run reported here; the earlier reports' comparisons were not affected, because there both lists
came from the same routine.

## What the page shows

- 34 shapes, each next to its slowest drawing (rotatable, with a blend slider between them):
  - the 16 catalogue 3D shapes: convex copies with other edge lengths;
  - six without mirrors: convex copies, some more symmetric than the shape (a random tetrahedral orbit is drawn as a regular
    icosahedron);
  - three products: the drawing is flat;
  - four Catalan solids: corners pushed in or out, faces creased, except the pentakis dodecahedron;
  - five stars: drawn as their convex twins.
- The grand antiprism's weight triangle from open-report, with the convex redrawings' Izmestiev curve, the plain point, the threshold
  and the starvation table.
- The three steps of the argument, the literature status, all checks behind the page, and a table of every shape.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/drawings_data.py   # a few seconds
    uv run python scripts/drawings_page.py
