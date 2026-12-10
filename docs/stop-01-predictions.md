# Stop 1: reflection groups and the shapes they make. Predictions

Written 2026-12-10 before any stop-1 code existed. Expected numbers are in
data/expected/stop-01.json; a judge script will read that file and nothing else.
Everything below is from memory of the literature. Nothing here was looked up.

Start block: 51 + 52 + 53 (Michael's "Go" after I recommended it). Stop 1 is the
same either way: group theory, entered through the reflection groups.

## What will be built

1. Every connected Coxeter diagram of rank 1 to 9 with labels 2 to 7 is tested, growing
   one node at a time from the finite ones, and sorted by the sign of a determinant:
   finite (spherical), flat (affine), compact hyperbolic (Lannér).
2. For each finite group: order by three routes, degrees, number of reflections.
3. For each finite group of rank up to 8 and each non-empty set of ringed nodes: the
   Wythoff polytope, its face counts from a coset rule, and a fingerprint to find repeats.
4. Checks by geometry (coordinates, nearest neighbours, convex hulls) on the smaller ones.

Node order: A_n a path. B_n a path with the 4 between nodes 1 and 2. D_n a path
1..n-1 with node n joined to node n-2. E_n a path 1..n-1 with node n joined to node 3.
F4 path 3,4,3. H3 path 5,3. H4 path 5,3,3. Ring strings read node 1 first.

## Predictions

Classification
- G1. Finite groups per rank 1..9: 1, 5 (p = 3..7), 3, 5, 3, 4, 4, 4, 3, with exactly the names in the JSON.
  No diagram with a cycle, and none with a label of 6 or 7 at rank 3 or more, is finite.
- G2. Flat-space groups per rank 3..9: 3, 3, 5, 4, 5, 5, 5. None at rank 2 in this label range.
- G3. Compact hyperbolic groups: 44 at rank 3 (within labels up to 7), 9 at rank 4, 5 at rank 5, none at rank 6 to 9.

Groups
- G4. The three routes to the order agree with each other and with the formulas in the JSON.
- G5. Degrees and reflection counts as in the JSON; reflections = sum of (degree - 1).

Shapes
- W1. 1,969 constructions for rank 3 to 8.
- W2. Distinct shapes per group as in the JSON.
- W3. Distinct shapes per dimension 3..8: 16, 45, 58, 153, 357, 709. I am sure of 16 and 45, less sure of the rest.
- W4. Repeats across groups: A3 and B3 share 3; B4 and F4 share 3; every D4 shape is a B4 shape;
  for n >= 5, D_n shares exactly 2^(n-1) - 1 shapes with B_n; no other repeats.
- W5. Regular shapes per dimension 3..8: 5, 6, 3, 3, 3, 3.
- W6. The f-vectors in the JSON, and 696,729,600 vertices for E8 with every node ringed.
- W7. Euler's relation (alternating sum of face counts = 1 - (-1)^n) holds for every construction.
- W8. Wherever geometry is checked (vertex count, edges as nearest neighbours, facets from the
  convex hull, full face count on the small ones), it agrees with the coset rule.

## What would count as a failure

Any number in the JSON not reproduced. A failure is reported as a failure, then looked into;
the JSON is not edited after this commit.
