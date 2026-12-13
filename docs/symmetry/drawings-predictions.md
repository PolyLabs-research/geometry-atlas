# The slowest drawing page: predictions before any code

2026-12-13. Michael: "c first then a then b"; this is (b), a page showing each shape next to its slowest-vibration drawing. Most
of what the page shows was computed before (beyond-report, open-report). One claim is new: what the slowest vibration draws for a
star. Written and committed before scripts/drawings_data.py exists.

## New claim

- G1. Star networks shown on the page:
  - the icosahedron's corners linked at the 2nd distance (the network of the small stellated dodecahedron and the great
    icosahedron);
  - the dodecahedron's corners linked at the 4th distance (the great stellated dodecahedron);
  - the star polygons {5/2}, {7/2} and {7/3}.

  For each, lambda_2's eigenspace has exactly d dimensions (3, or 2 for polygons). The drawing it gives is a convex regular shape
  whose hull edges are exactly the star's links: a regular icosahedron, dodecahedron, pentagon and heptagon, all edges equal
  (relative spread below 1e-9).

  Reason: these networks are the Galois twins of the convex ones (the same network, relabelled). So lambda_2 draws the convex
  twin, with the coordinates of the conjugate representation.

## Controls

- G2. The page's numbers for every shape shown agree with the earlier data, where those shapes were computed: lambda_2,
  multiplicity, P and the drawing's status, from data/symmetry/beyond_shapes.parquet, beyond_catalogue.parquet and
  spectral_shapes.parquet.
- G3. The drawing of every catalogue shape has all ring weights positive (B1 again, as a page-level check).

Each holds only if every case holds.
