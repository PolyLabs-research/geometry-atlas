# Stop 49, amendment 1 (2026-12-12): a stronger search for cycles through all corners

Written after the first judge and before any amended comparison. O5 stays FAILED as committed.

## What was seen

O5 (b) predicted that a search finds a cycle through all corners along edges for 37 shapes. My depth-first search
(next corner by fewest onward choices, ties at random, 20 attempts of 200,000 steps) found 33. It gave up on the
truncated icosidodecahedron (120 corners), the 600-cell (120), the 120-cell (600) and the 4-dimensional permutohedron
5d-0045 (720), each after 4,000,000 steps. The unjudged sweep with a smaller budget found cycles for 56 of 59 shapes
with at most 60 corners, 23 of 54 with 61 to 200, and 20 of 110 above. The failures grow with size, which points at
the search, not at the graphs: I recall that all four are known to have such cycles (Archimedean solids, the
600-cell and 120-cell, and permutohedra through the Steinhaus-Johnson-Trotter order of adjacent swaps). Held and Karp's
exact tours (O5 a) all held.

## O5b (amended search, same 37 shapes)

The same depth-first search with three standard prunings: after each step, (1) every corner not yet on the path must
keep at least two usable neighbours (not on the path, or the path's two ends); (2) the corners not on the path, with
the two ends, must stay connected; (3) a neighbour of the path's end left with exactly two usable neighbours must be
taken next (two such neighbours: go back). Up to 10 attempts of 2,000,000 steps each. Predicted: it finds a cycle
for all 37 shapes, each tour V long (to 1e-9), which is the lower bound, so these are the shortest tours.

Also reported, not judged: the same search over the 223-shape sweep.
