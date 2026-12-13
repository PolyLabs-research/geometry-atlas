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

## Amendment 1 (2026-12-13, written after S1-S3 ran and before any code for S4)

Seen in the passport while building it (not predicted): for the icosahedron, dodecahedron, 600-cell and 120-cell,
the same non-whole number is stop 41's consensus decay rate (lambda_2), stop 48's breathing frequency squared and,
for three of them, stop 28's slowest vibration: 2.76393, 0.763932, 2.2918, 0.145898.

Derivation (mine, a few lines): if a shape's corners v_i all have length R, edges have length a, every corner has d
neighbours, and the sum of a corner's neighbours points along the corner itself (true when the symmetries fixing a
corner fix no other direction), then that sum is d (1 - a^2/(2R^2)) v_i, so each coordinate function is an eigenvector
of the graph Laplace matrix with eigenvalue lambda = d a^2 / (2 R^2). The breathing mode of unit springs has the same
frequency squared. So the three fields meet because the shape's coordinates are its graph's eigenvectors.

S4. Expected:
(a) for all 23 regular shapes and for E8's 240-corner shape, L X = lambda X for every coordinate column, with
    lambda = d a^2/(2R^2), to 1e-9 relative;
(b) for those 24, lambda is the smallest nonzero Laplace eigenvalue and its multiplicity is the dimension
    (8 for E8's shape). Part (b) is not implied by the derivation; I expect it from stop 20's spectra of the 23
    and, for E8's shape, from memory (lambda 28, multiplicity 8);
(c) for the three permutohedra of 4, 5, 6 things (3d-0009, 4d-0019, 5d-0045), the coordinates are NOT eigenvectors:
    the neighbour sum of a corner is not along the corner (worked by hand for 4 things: it is e_pos(1) - e_pos(4)).
Holds if (a), (b) and (c) all hold for every shape named.
