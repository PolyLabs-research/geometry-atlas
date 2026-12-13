# The hub shapes: predictions before any code

2026-12-13. Written and committed before scripts/shapes_data.py exists. Michael: "Let's dive deeper into those shapes"
(after the hub page, docs/hubs/hub-structure.html).

## Which shapes

The hub page's shape rows point at one set: the regular convex polytopes of dimensions 3 to 8 in stop 1's catalogue
(the 23 that stop 20 called "the 23 regular polytopes"), plus the hub shapes that are not regular: E8's 240-corner
shape (8d-0011, Gosset's 4_21) and the permutohedra of stop 50 (3d-0009, 4d-0019, 5d-0045). 27 shapes in all.

What will be built: a passport per shape (every value any stop stored for it, keyed by stop), a picture of each in its
Coxeter plane from stop 1's own coordinates, and the three checks below. Single process, light reads only.

## Checks, with the expected result

S1. Flags equal symmetries. For each of the 23 regular shapes, count the flags (a corner inside an edge inside a
2-face ... inside a facet) from the Schlafli symbol and the facet counts in stop 1's catalogue: flags of a polygon
{p} are 2p; flags of {p1, ..., pk} are its number of facets times the flags of its facet {p1, ..., p(k-1)}.
Expected: equal to stop 1's largest constructing group order for all 23 (a regular polytope's symmetry group acts
on its flags with one orbit and no fixed points; from memory, Coxeter's Regular Polytopes).
Holds if all 23 are equal exactly.

S2. Distinct eigenvalues against the diameter. On each of the 23 corner graphs, the number of distinct eigenvalues
is at least the diameter plus 1 for any connected graph, and equal for a distance-regular graph (from memory).
Stop 44 found the graphs of the 24-cell, 600-cell and 120-cell are not distance-regular.
Expected: equality for exactly the other 20; for those three, more eigenvalues than diameter plus 1
(the 24-cell 5 against 4; the 600-cell 9 against 6; the 120-cell 27 against 16, taking its diameter as 15
from memory). Eigenvalues from stop 20's table, diameters by breadth-first search on corners joined at edge length 2.
Holds if the 20/3 split is exactly as stated and the three counts are as stated (the 120-cell's diameter may differ
from my memory; then S2 holds only if the split still holds, and the diameter is reported).

S3. Whole-number spectra. Expected: among the 23, the Laplace eigenvalues (stop 20) are all whole numbers except
for exactly the four shapes with five-fold symmetry: icosahedron, dodecahedron (group H3), 600-cell and 120-cell
(group H4). The 24-cell (group F4) is whole. Tolerance 1e-9 for "whole".
Holds if exactly those four have a non-whole eigenvalue.

## Not predicted

The passport counts (how many stops and values per shape) and the pictures are description, not tests.
Any comparison of the regular shapes with the other catalogue shapes ("are they special or only my picks?") is not
run here; it would get its own predictions.
