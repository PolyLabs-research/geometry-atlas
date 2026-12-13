# Relations between the hub shapes: predictions before any code

2026-12-13. Michael: "can you give me a interactive html visual file that allows me to explore these shapes and
relationships". Written and committed before scripts/relations_data.py exists.

Shapes: the 27 of docs/shapes/predictions.md plus the regular 3-, 4-, 5-gon and the 6-gon (the permutohedron of
3 things), 31 in all.

Four kinds of relation:
- Facet of: read from stop 1's construction table (facet types with shape ids). Data, not predicted.
- Same group: the reflection groups that build each shape, from stop 1. Data, not predicted.
- Dual of: the regular shape with the reversed Schlafli symbol; drawn by ringing the other end node of the same group.
- Corners inside: A's corners are some of B's corners, after scaling A to B's radius, both centred at the origin
  (A may have fewer dimensions than B). Computed here by matching inner products (Gram matrices) from a fixed corner
  of B, then checking every corner of A lands on a corner of B. Copies counted where the search finishes within its
  budget: copies = (copies through one corner of B) x (B's corners) / (A's corners), as both shapes are vertex-transitive.

## Checks, with the expected result (from memory unless said)

D1. For each of the 23 regular shapes, the shape with the reversed Schlafli symbol is in the catalogue, its faces by
dimension are the reverse, and ringing the other end node of the same group gives it. Self-dual: the simplices and the
24-cell. Holds if all 23 hold.

F1. Each regular shape's facet (stop 1) is the regular shape whose symbol drops the last entry. Holds if all 23 hold.

C1. Three dimensions: 2 tetrahedra in the cube; 5 cubes and 10 tetrahedra in the dodecahedron; 3 squares in the
octahedron; no 3D shape inside the tetrahedron, octahedron or icosahedron.

C2. Four dimensions: 2 16-cells in the tesseract; 3 16-cells and 3 tesseracts in the 24-cell; 25 24-cells, 75 16-cells
and 75 tesseracts in the 600-cell; no 5-cell in the 600-cell. The 120-cell holds 120 5-cells (less sure) and at least
one 24-cell and one 600-cell (count not predicted; less sure about the 600-cell).

C3. Hadamard's rule: the n-cube holds an n-orthoplex only for n = 4, 8 and an n-simplex only for n = 3, 7 (n from 3 to 8);
no cube is inside a higher-dimensional cube; the (n-1)-orthoplex is inside the n-orthoplex, n copies (n = 4 to 8).

C4. E8's 240-corner shape holds the 24-cell, the 16-cell, the tesseract, the 8-orthoplex, the triangle, square and
6-gon; it holds no 600-cell, no simplex of 3 or more dimensions, no cube of 5 or more dimensions.

C5. No permutohedron's corners are inside the next permutohedron (they are its facets instead).

Each of C1 to C5 holds if every listed statement holds; counts must be exact where a count is given and the search
finished. A search that runs out of budget is reported as undecided, and a statement resting on it does not hold.
Relations found that are not listed above are reported as found, not as predicted.
