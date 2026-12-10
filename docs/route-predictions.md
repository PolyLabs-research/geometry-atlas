# Route through the MSC2020 areas: predictions

Written 2026-12-10 before parsing the file (only its first 15 lines had been seen).

The route is built from the cross-references inside the official MSC2020 file
("See also 20F55", "For ..., see 14-XX"). Two areas are linked with weight =
the number of classes in one that point at the other, both directions added.
Starting at 51 (Geometry), each step adds the unvisited area with the strongest
single link to an area already visited (a maximum spanning tree, grown from 51).

- P1. The file has exactly 63 top-level areas (codes of the form NN-XX).
- P2. The first three stops after 51 are all among 52, 53, 14, 20, 05.
- P3. The link graph is connected, except for at most two of 00, 01, 97.
- P4. Of the last 16 stops, at least 10 have codes of 60 or above.
- P5. Logic (03) is entered from one of 06, 08, 18, 68, and not from a geometry area (14, 51, 52, 53).
