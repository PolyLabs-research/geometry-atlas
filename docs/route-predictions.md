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

## Results (2026-12-10, scripts/msc_route.py, out/msc_route.json)

- P1 HELD. 63 areas, 6,603 rows, 567 linked pairs, no reference to an unknown area.
- P2 FAILED. The first three stops in strength order are 20, 22, 05. 22 (Lie groups) was not on my list.
- P3 HELD. The graph is connected with no exceptions; 00, 01 and 97 attach with links of 2 to 3.
- P4 FAILED. Only 6 of the last 16 stops have codes of 60 or above. The applied areas attach mid-route
  through 35 (partial differential equations) and 49; the tail is thinly cross-referenced classical
  analysis (33, 39, 40, 41, 42, 44) and the general areas.
- P5 HELD. Logic (03) is entered from 68 (computer science), link 22.

Not predicted:
- Differential geometry (53) is 6 steps from 51 in the tree; its strongest link is 58 (14), against 7 to 51.
- 51 has 54 cross-references in total; 14 (algebraic geometry) has 212, the most of any area.
- The tree is the same whichever area it is grown from. Growing it from the block 51+52+53 only cuts
  the links 51-05 and 05-52 and turns the trunk round: mean depth 4.63 against 7.11, logic 6 steps away against 10.
- Dividing each link by the square root of the two area sizes keeps 49 of the 62 links.
- 16 of the 62 links have weight 5 or less.

The walking order in docs/route.md (depth-first, short branches first) was chosen after seeing the tree.
The predictions above were judged on the strength order they were written for.
